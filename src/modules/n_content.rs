use super::chart::{polyline, Plot};
use super::{format_pct_label, BaseGroup, QCModule, QCResult};
use crate::config::FastQCConfig;
use crate::io::Sequence;
use std::any::Any;

pub struct NContent {
    n_counts: Vec<u64>,
    total_counts: Vec<u64>,
    // Results
    groups: Vec<BaseGroup>,
    percentages: Vec<f64>,
    qc_result: QCResult,
}

impl NContent {
    pub fn new() -> Self {
        NContent {
            n_counts: Vec::new(),
            total_counts: Vec::new(),
            groups: Vec::new(),
            percentages: Vec::new(),
            qc_result: QCResult::NotRun,
        }
    }

    const MAX_TRACKED_POSITIONS: usize = 1000;

    fn ensure_length(&mut self, len: usize) {
        let target = len.min(Self::MAX_TRACKED_POSITIONS);
        while self.n_counts.len() < target {
            self.n_counts.push(0);
            self.total_counts.push(0);
        }
    }
}

impl QCModule for NContent {
    fn name(&self) -> &str {
        "Per base N content"
    }

    fn process_sequence(&mut self, seq: &Sequence) {
        let len = seq.len().min(Self::MAX_TRACKED_POSITIONS);
        self.ensure_length(len);
        for (i, &b) in seq.sequence[..len].iter().enumerate() {
            self.total_counts[i] += 1;
            if b == b'N' || b == b'n' {
                self.n_counts[i] += 1;
            }
        }
    }

    fn calculate_results(&mut self, config: &FastQCConfig) {
        if self.n_counts.is_empty() {
            return;
        }

        self.groups = BaseGroup::make_groups(self.n_counts.len());

        let warn = config.get_limit("n_content").map(|l| l.warn).unwrap_or(5.0);
        let error = config
            .get_limit("n_content")
            .map(|l| l.error)
            .unwrap_or(20.0);

        self.qc_result = QCResult::Pass;

        for group in &self.groups {
            let mut n_sum = 0u64;
            let mut total_sum = 0u64;
            for pos in group.start..=group.end {
                if pos < self.n_counts.len() {
                    n_sum += self.n_counts[pos];
                    total_sum += self.total_counts[pos];
                }
            }
            let pct = if total_sum > 0 {
                n_sum as f64 / total_sum as f64 * 100.0
            } else {
                0.0
            };
            self.percentages.push(pct);

            if pct > error {
                self.qc_result = QCResult::Fail;
            } else if pct > warn && self.qc_result != QCResult::Fail {
                self.qc_result = QCResult::Warn;
            }
        }
    }

    fn result(&self) -> QCResult {
        self.qc_result
    }

    fn text_data(&self) -> String {
        let mut out = format!(
            ">>Per base N content\t{}\n\
             #Base\tN-Count\n",
            self.result().label()
        );

        for (i, group) in self.groups.iter().enumerate() {
            out.push_str(&format!(
                "{}\t{:.6}\n",
                group.label(),
                self.percentages.get(i).unwrap_or(&0.0)
            ));
        }
        out.push_str(">>END_MODULE\n");
        out
    }

    fn svg_chart(&self) -> String {
        if self.groups.is_empty() {
            return String::new();
        }

        let plot = Plot::new(60.0, 80.0);
        let n = self.groups.len();

        let max_pct = self
            .percentages
            .iter()
            .copied()
            .fold(0.0_f64, f64::max)
            .max(1.0);

        let mut svg = plot.open();
        polyline(
            &mut svg,
            self.percentages
                .iter()
                .enumerate()
                .map(|(i, &pct)| (plot.slot_x(i, n), plot.y(pct / max_pct))),
            r##"stroke="#ff0000" stroke-width="1.5""##,
        );
        plot.axes(&mut svg);
        plot.y_ticks(&mut svg, max_pct, format_pct_label);
        plot.slot_labels(&mut svg, n, 15, |i| self.groups[i].label());
        plot.finish(
            svg,
            "N content across all bases",
            "% N",
            "Position in read (bp)",
        )
    }

    fn as_any_mut(&mut self) -> &mut dyn Any {
        self
    }

    fn merge_from(&mut self, other: &mut dyn QCModule) {
        if let Some(other) = other.as_any_mut().downcast_mut::<Self>() {
            self.ensure_length(other.n_counts.len());
            for i in 0..other.n_counts.len() {
                self.n_counts[i] += other.n_counts[i];
                self.total_counts[i] += other.total_counts[i];
            }
        }
    }

    fn supports_merge(&self) -> bool {
        true
    }
}
