pub mod adapter_content;
pub mod basic_stats;
mod chart;
pub mod duplication;
mod fasthash;
pub mod kmer_content;
pub mod long_read_quality;
pub mod n_content;
pub mod overrepresented;
pub mod per_base_content;
pub mod per_base_quality;
pub mod per_sequence_gc;
pub mod per_sequence_quality;
pub mod per_tile_quality;
pub mod sequence_length;

use crate::config::FastQCConfig;
use crate::io::Sequence;
use serde_json::Value as JsonValue;
use std::any::Any;

/// QC result status
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum QCResult {
    Pass,
    Warn,
    Fail,
    NotRun,
}

impl QCResult {
    pub fn icon(&self) -> &'static str {
        match self {
            QCResult::Pass => "pass",
            QCResult::Warn => "warn",
            QCResult::Fail => "fail",
            QCResult::NotRun => "na",
        }
    }

    pub fn label(&self) -> &'static str {
        match self {
            QCResult::Pass => "PASS",
            QCResult::Warn => "WARN",
            QCResult::Fail => "FAIL",
            QCResult::NotRun => "N/A",
        }
    }
}

/// Trait for all QC modules
pub trait QCModule: Send {
    /// Module name for display
    fn name(&self) -> &str;

    /// Process one sequence
    fn process_sequence(&mut self, seq: &Sequence);

    /// Whether this module must still see filter-failed reads (via
    /// `process_sequence`) even when the run is excluding them from
    /// analysis. Only `BasicStats` needs this — it reports how many reads
    /// were filtered out (`Sequences flagged as poor quality`), which
    /// requires seeing every read; every other module gets skipped for a
    /// filter-failed read unless `--nofilter` is set. See `--nofilter`.
    fn wants_filtered_reads(&self) -> bool {
        false
    }

    /// Whether this module's result depends on seeing the file's *entire*
    /// read stream in one instance, rather than being reconstructible by
    /// merging per-worker partial states.
    ///
    /// True for the modules that keep a capped observation table
    /// (`DuplicationLevel`, `OverrepresentedSeqs`). Merging their partial
    /// states is exact only while the cap is unreached; once a worker freezes
    /// its table, occurrences of a sequence it never admitted are lost, and
    /// each worker freezes on a different subset. That made a headline QC
    /// number depend on `-t`: one real NextSeq run reported 75.2% duplicate
    /// at `-t 1` (matching FastQC) but 82.7% at `-t 4`.
    ///
    /// The parallel pipeline runs these on a single instance fed every block
    /// in file order, so their results match a sequential run exactly and
    /// their memory no longer scales with the worker count.
    fn wants_all_reads(&self) -> bool {
        false
    }

    /// Calculate final results after all sequences processed
    fn calculate_results(&mut self, config: &FastQCConfig);

    /// Get pass/warn/fail status
    fn result(&self) -> QCResult;

    /// Generate tab-separated text data for this module
    fn text_data(&self) -> String;

    /// Generate the SVG chart, or an empty string when there is nothing to
    /// draw. Table-only modules (`has_chart() == false`) keep this default.
    fn svg_chart(&self) -> String {
        String::new()
    }

    /// Whether the report shows this module as a chart. Table-only modules
    /// return `false` and are rendered from `text_data()` instead.
    fn has_chart(&self) -> bool {
        true
    }

    /// For downcasting in merge operations.
    fn as_any_mut(&mut self) -> &mut dyn Any;

    /// Merge another module instance's accumulated state into this one.
    /// Called during intra-file parallel processing to combine chunk results.
    /// Default: no-op. A module relying on this default silently drops
    /// `_other`'s accumulated data rather than falling back to sequential
    /// processing — see `supports_merge`, which `merge_module_sets` uses to
    /// catch this at merge time.
    fn merge_from(&mut self, _other: &mut dyn QCModule) {}

    /// Whether this module implements a real `merge_from`. Every module
    /// enabled in the parallel path must override this to `true`;
    /// `merge_module_sets` asserts on it so a future module that forgets to
    /// implement `merge_from` fails loudly instead of silently losing every
    /// worker thread's data but its own.
    fn supports_merge(&self) -> bool {
        false
    }

    /// Export module data as a JSON value for MultiQC native format.
    /// Default implementation parses text_data() into a structured JSON object.
    fn json_data(&self) -> JsonValue {
        text_data_to_json(&self.text_data(), self.name(), self.result())
    }
}

/// Merge two module sets. Each module in `target` merges from the corresponding
/// module in `source`. Both sets must have the same modules in the same order
/// (as produced by ModuleFactory::create_modules).
pub fn merge_module_sets(target: &mut [Box<dyn QCModule>], source: &mut [Box<dyn QCModule>]) {
    assert_eq!(target.len(), source.len());
    for (t, s) in target.iter_mut().zip(source.iter_mut()) {
        // A plain assert (not debug_assert): this crate's release profile
        // doesn't set debug-assertions, so debug_assert! here would compile
        // out entirely in the binary users actually run — silently losing
        // every worker thread's data but one is worse than a hard failure.
        assert!(
            t.supports_merge(),
            "{} does not implement merge_from; parallel chunk results would be silently dropped",
            t.name()
        );
        t.merge_from(s.as_mut());
    }
}

/// Whether `process_sequence` should be called on `module` for `seq`, given
/// this run's `--nofilter` setting. Shared by the sequential (`main.rs`) and
/// parallel-worker (`parallel.rs`) processing loops so the filtering policy
/// can't drift between the two.
pub fn should_process(seq: &Sequence, nofilter: bool, module: &dyn QCModule) -> bool {
    !seq.filtered || nofilter || module.wants_filtered_reads()
}

/// The `Total Sequences` value from the `BasicStats` module, if present.
///
/// This is the post-filter count (excludes filter-failed reads unless
/// `--nofilter`), matching what `fastqc_data.txt` reports. Callers building
/// a `FileSummary`/TSV row should use this instead of a raw per-read counter
/// — otherwise the console progress line and TSV summary report a different
/// "total sequences" than each file's own report whenever any reads are
/// filtered under default settings.
pub fn basic_stats_total_sequences(modules: &mut [Box<dyn QCModule>]) -> Option<u64> {
    modules
        .iter_mut()
        .find_map(|m| m.as_any_mut().downcast_mut::<basic_stats::BasicStats>())
        .map(|b| b.total_sequences())
}

/// Parse tab-separated text_data into a JSON object with headers and rows.
fn text_data_to_json(text: &str, module_name: &str, result: QCResult) -> JsonValue {
    let mut headers: Vec<String> = Vec::new();
    let mut rows: Vec<JsonValue> = Vec::new();

    for line in text.lines() {
        if line.starts_with(">>END_MODULE") {
            break;
        }
        if line.starts_with(">>") {
            continue;
        }
        if line.starts_with('#') {
            headers = line
                .trim_start_matches('#')
                .split('\t')
                .map(|s| s.trim().to_string())
                .collect();
            continue;
        }
        if headers.is_empty() {
            continue;
        }
        let values: Vec<&str> = line.split('\t').collect();
        let mut row = serde_json::Map::new();
        for (i, val) in values.iter().enumerate() {
            let key = headers
                .get(i)
                .cloned()
                .unwrap_or_else(|| format!("col_{}", i));
            // Try to parse as number
            if let Ok(n) = val.parse::<f64>() {
                row.insert(key, serde_json::json!(n));
            } else {
                row.insert(key, serde_json::json!(val));
            }
        }
        rows.push(JsonValue::Object(row));
    }

    serde_json::json!({
        "module_name": module_name,
        "status": result.label(),
        "data": rows
    })
}

/// Base group for aggregating positions
#[derive(Debug, Clone)]
pub struct BaseGroup {
    pub start: usize,
    pub end: usize,
}

impl BaseGroup {
    pub fn label(&self) -> String {
        if self.start == self.end {
            format!("{}", self.start + 1)
        } else {
            format!("{}-{}", self.start + 1, self.end + 1)
        }
    }

    /// Create base groups for a given max length, matching FastQC's binning:
    /// 1-9: individual positions
    /// 10-49: every 5 bp (10-14, 15-19, etc.)
    /// 50-74: every 5 bp (50-54, 55-59, etc.)
    /// 75-99: every 5 bp (75-79, 80-84, etc.)
    /// 100+: every 5 bp until long read threshold, then larger bins
    pub fn make_groups(max_length: usize) -> Vec<BaseGroup> {
        if max_length == 0 {
            return vec![];
        }

        let mut groups = Vec::new();

        // 1-9 individually
        let individual = 9.min(max_length);
        for i in 0..individual {
            groups.push(BaseGroup { start: i, end: i });
        }

        let mut pos = individual;
        while pos < max_length {
            let group_size = if pos < 50 {
                // 10-49: 5bp
                5
            } else if pos < 100 {
                // 50-99: 5bp
                5
            } else if pos < 500 {
                // 100-499: 5bp or 10bp depending on total len
                if max_length > 200 {
                    10
                } else {
                    5
                }
            } else {
                // 500+: 50bp
                50
            };

            let end = (pos + group_size - 1).min(max_length - 1);
            groups.push(BaseGroup { start: pos, end });
            pos = end + 1;
        }

        groups
    }
}

/// Phred encoding detection
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PhredEncoding {
    Sanger,      // Phred+33
    Illumina1_3, // Phred+64
    Illumina1_5, // Phred+64
}

impl PhredEncoding {
    pub fn detect(lowest_char: u8) -> Self {
        if lowest_char < 64 {
            PhredEncoding::Sanger
        } else if lowest_char == 65 {
            PhredEncoding::Illumina1_3
        } else {
            PhredEncoding::Illumina1_5
        }
    }

    pub fn offset(&self) -> u8 {
        match self {
            PhredEncoding::Sanger => 33,
            PhredEncoding::Illumina1_3 | PhredEncoding::Illumina1_5 => 64,
        }
    }

    pub fn name(&self) -> &str {
        match self {
            PhredEncoding::Sanger => "Sanger / Illumina 1.9",
            PhredEncoding::Illumina1_3 => "Illumina 1.3",
            PhredEncoding::Illumina1_5 => "Illumina 1.5",
        }
    }
}

/// Format a numeric count for axis tick labels (e.g. 1500000 → "1.5M").
pub fn format_count_label(n: f64) -> String {
    if n >= 1_000_000.0 {
        format!("{:.1}M", n / 1_000_000.0)
    } else if n >= 1_000.0 {
        format!("{:.1}K", n / 1_000.0)
    } else if n == n.floor() {
        format!("{}", n as u64)
    } else {
        format!("{:.1}", n)
    }
}

/// Format a percentage value for axis tick labels.
pub fn format_pct_label(n: f64) -> String {
    if n == n.floor() {
        format!("{}%", n as u64)
    } else {
        format!("{:.1}%", n)
    }
}

/// Factory to create all modules
pub struct ModuleFactory;

impl ModuleFactory {
    pub fn create_modules(config: &FastQCConfig) -> Vec<Box<dyn QCModule>> {
        let mut modules: Vec<Box<dyn QCModule>> = Vec::new();

        modules.push(Box::new(basic_stats::BasicStats::new(config.nofilter)));

        if !config.is_ignored("quality_base") {
            modules.push(Box::new(per_base_quality::PerBaseQuality::new()));
        }
        if !config.is_ignored("tile") {
            modules.push(Box::new(per_tile_quality::PerTileQuality::new()));
        }
        if !config.is_ignored("quality_sequence") {
            modules.push(Box::new(per_sequence_quality::PerSequenceQuality::new()));
        }
        if !config.is_ignored("sequence") {
            modules.push(Box::new(per_base_content::PerBaseContent::new()));
        }
        if !config.is_ignored("gc_sequence") {
            modules.push(Box::new(per_sequence_gc::PerSequenceGC::new()));
        }
        if !config.is_ignored("n_content") {
            modules.push(Box::new(n_content::NContent::new()));
        }
        if !config.is_ignored("sequence_length") {
            modules.push(Box::new(sequence_length::SequenceLengthDist::new()));
        }
        if !config.is_ignored("duplication") {
            modules.push(Box::new(duplication::DuplicationLevel::new(
                config.dup_length,
                config.observation_cutoff,
            )));
        }
        if !config.is_ignored("overrepresented") {
            modules.push(Box::new(overrepresented::OverrepresentedSeqs::new(
                config.dup_length,
                config.observation_cutoff,
            )));
        }
        if !config.is_ignored("adapter") {
            modules.push(Box::new(adapter_content::AdapterContent::new(config)));
        }
        if !config.is_ignored("kmer") {
            modules.push(Box::new(kmer_content::KmerContent::new(config.kmer_size)));
        }

        // Long-read QC metrics
        if !config.is_ignored("read_length_n50") {
            modules.push(Box::new(long_read_quality::ReadLengthN50::new()));
        }
        if !config.is_ignored("quality_stratified_length") {
            modules.push(Box::new(long_read_quality::QualityStratifiedLength::new()));
        }
        if !config.is_ignored("homopolymer") {
            modules.push(Box::new(long_read_quality::HomopolymerErrors::new()));
        }

        modules
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_base_group_single_position() {
        let groups = BaseGroup::make_groups(5);
        assert_eq!(groups.len(), 5);
        assert_eq!(groups[0].label(), "1");
        assert_eq!(groups[4].label(), "5");
    }

    #[test]
    fn test_base_group_short_reads() {
        let groups = BaseGroup::make_groups(50);
        // 9 individual (pos 0-8) + 5-bp bins for 9-49 = 9 + ceil(41/5) = 9 + 9 = 18
        assert_eq!(groups.len(), 18);
        assert_eq!(groups[0].label(), "1"); // first individual
        assert_eq!(groups[8].label(), "9"); // last individual
        assert_eq!(groups[9].label(), "10-14"); // first 5-bp bin
        assert_eq!(groups.last().unwrap().end, 49);
    }

    #[test]
    fn test_base_group_long_reads() {
        let groups = BaseGroup::make_groups(150);
        assert!(groups.len() < 150); // should bin
        assert_eq!(groups[0].start, 0);
        assert_eq!(groups[0].end, 0); // first 9 individual
        assert_eq!(groups.last().unwrap().end, 149);
    }

    #[test]
    fn test_base_group_empty() {
        let groups = BaseGroup::make_groups(0);
        assert!(groups.is_empty());
    }

    #[test]
    fn test_phred_sanger() {
        assert_eq!(PhredEncoding::detect(33), PhredEncoding::Sanger);
        assert_eq!(PhredEncoding::detect(50), PhredEncoding::Sanger);
        assert_eq!(PhredEncoding::Sanger.offset(), 33);
    }

    #[test]
    fn test_phred_illumina() {
        assert_eq!(PhredEncoding::detect(65), PhredEncoding::Illumina1_3);
        assert_eq!(PhredEncoding::detect(66), PhredEncoding::Illumina1_5);
        assert_eq!(PhredEncoding::Illumina1_3.offset(), 64);
    }

    #[test]
    fn test_qc_result_labels() {
        assert_eq!(QCResult::Pass.label(), "PASS");
        assert_eq!(QCResult::Warn.label(), "WARN");
        assert_eq!(QCResult::Fail.label(), "FAIL");
    }
}
