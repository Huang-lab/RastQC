use super::chart::{polyline, Plot};
use super::fasthash::FxBuildHasher;
use super::{format_count_label, QCModule, QCResult};
use crate::config::FastQCConfig;
use crate::io::Sequence;
use std::any::Any;
use std::collections::HashMap;

pub struct SequenceLengthDist {
    // Keyed by read length, which is unbounded — ONT reads reach megabases,
    // so this stays a map rather than an array indexed by length. FxHash
    // removes the SipHash cost of the once-per-read probe without giving
    // the table a size that tracks the longest read in the file.
    length_counts: HashMap<usize, u64, FxBuildHasher>,
    min_length: usize,
    max_length: usize,
    has_zero_length: bool,
    // Results
    labels: Vec<String>,
    counts: Vec<f64>,
    multiple_lengths: bool,
    qc_result: QCResult,
}

impl SequenceLengthDist {
    pub fn new() -> Self {
        SequenceLengthDist {
            length_counts: HashMap::default(),
            min_length: usize::MAX,
            max_length: 0,
            has_zero_length: false,
            labels: Vec::new(),
            counts: Vec::new(),
            multiple_lengths: false,
            qc_result: QCResult::NotRun,
        }
    }

    /// Find a nice bin interval to get ~50 categories
    fn find_interval(min: usize, max: usize) -> usize {
        if min == max {
            return 1;
        }
        let range = max - min;
        let divisors = [1, 2, 5];
        let mut power = 1usize;
        loop {
            for &d in &divisors {
                let interval = d * power;
                if range / interval <= 50 {
                    return interval;
                }
            }
            power *= 10;
            if power > 1_000_000 {
                return power;
            }
        }
    }
}

impl QCModule for SequenceLengthDist {
    fn name(&self) -> &str {
        "Sequence Length Distribution"
    }

    fn process_sequence(&mut self, seq: &Sequence) {
        let len = seq.len();
        *self.length_counts.entry(len).or_insert(0) += 1;

        if len == 0 {
            self.has_zero_length = true;
        }
        if len < self.min_length {
            self.min_length = len;
        }
        if len > self.max_length {
            self.max_length = len;
        }
    }

    fn calculate_results(&mut self, config: &FastQCConfig) {
        if self.length_counts.is_empty() {
            return;
        }

        let min = if self.min_length == usize::MAX {
            0
        } else {
            self.min_length
        };
        let max = self.max_length;

        self.multiple_lengths = self.length_counts.len() > 1;

        let interval = Self::find_interval(min, max);

        // Build binned distribution
        let bin_start = (min / interval) * interval;
        let mut pos = bin_start;
        while pos <= max {
            let bin_end = (pos + interval - 1).min(max);
            let mut count = 0u64;
            for len in pos..=bin_end {
                count += self.length_counts.get(&len).copied().unwrap_or(0);
            }

            let label = if interval == 1 || pos == bin_end {
                format!("{}", pos)
            } else {
                format!("{}-{}", pos, bin_end)
            };

            self.labels.push(label);
            self.counts.push(count as f64);
            pos += interval;
        }

        let warn_on = config
            .get_limit("sequence_length")
            .map(|l| l.warn != 0.0)
            .unwrap_or(true);
        let error_on = config
            .get_limit("sequence_length")
            .map(|l| l.error != 0.0)
            .unwrap_or(true);

        self.qc_result = if self.has_zero_length && error_on {
            QCResult::Fail
        } else if self.multiple_lengths && warn_on {
            QCResult::Warn
        } else {
            QCResult::Pass
        };
    }

    fn result(&self) -> QCResult {
        self.qc_result
    }

    fn text_data(&self) -> String {
        let mut out = format!(
            ">>Sequence Length Distribution\t{}\n\
             #Length\tCount\n",
            self.result().label()
        );

        for (i, label) in self.labels.iter().enumerate() {
            out.push_str(&format!("{}\t{:.1}\n", label, self.counts[i]));
        }
        out.push_str(">>END_MODULE\n");
        out
    }

    fn svg_chart(&self) -> String {
        if self.labels.is_empty() {
            return String::new();
        }

        let plot = Plot::new(60.0, 80.0);
        let n = self.labels.len();

        let max_count = self.counts.iter().copied().fold(0.0_f64, f64::max).max(1.0);

        let mut svg = plot.open();
        polyline(
            &mut svg,
            self.counts
                .iter()
                .enumerate()
                .map(|(i, &count)| (plot.slot_x(i, n), plot.y(count / max_count))),
            r##"stroke="#ff0000" stroke-width="1.5""##,
        );
        plot.axes(&mut svg);
        plot.y_ticks(&mut svg, max_count, format_count_label);
        plot.slot_labels(&mut svg, n, 15, |i| self.labels[i].clone());
        plot.finish(
            svg,
            "Distribution of sequence lengths over all sequences",
            "Count",
            "Sequence Length (bp)",
        )
    }

    fn as_any_mut(&mut self) -> &mut dyn Any {
        self
    }

    fn merge_from(&mut self, other: &mut dyn QCModule) {
        if let Some(other) = other.as_any_mut().downcast_mut::<Self>() {
            for (&len, &count) in &other.length_counts {
                *self.length_counts.entry(len).or_insert(0) += count;
            }
            if other.min_length < self.min_length {
                self.min_length = other.min_length;
            }
            if other.max_length > self.max_length {
                self.max_length = other.max_length;
            }
            if other.has_zero_length {
                self.has_zero_length = true;
            }
        }
    }

    fn supports_merge(&self) -> bool {
        true
    }
}
