use super::chart::{polyline, Plot};
use super::{BaseGroup, PhredEncoding, QCModule, QCResult};
use crate::config::FastQCConfig;
use crate::io::Sequence;
use std::any::Any;

/// Tracks quality value frequencies at each position
struct QualityCount {
    counts: [u64; 128],
    total: u64,
}

impl QualityCount {
    fn new() -> Self {
        QualityCount {
            counts: [0; 128],
            total: 0,
        }
    }

    fn add(&mut self, quality_char: u8) {
        let idx = (quality_char as usize).min(127);
        self.counts[idx] += 1;
        self.total += 1;
    }

    fn percentile(&self, fraction: f64, offset: u8) -> f64 {
        if self.total == 0 {
            return 0.0;
        }
        let target = (self.total as f64 * fraction).ceil() as u64;
        let mut cumulative = 0u64;
        for (i, &count) in self.counts.iter().enumerate() {
            cumulative += count;
            if cumulative >= target {
                return i as f64 - offset as f64;
            }
        }
        0.0
    }

    fn mean(&self, offset: u8) -> f64 {
        if self.total == 0 {
            return 0.0;
        }
        let sum: f64 = self
            .counts
            .iter()
            .enumerate()
            .map(|(i, &c)| (i as f64 - offset as f64) * c as f64)
            .sum();
        sum / self.total as f64
    }

    fn min_char(&self) -> u8 {
        self.counts
            .iter()
            .position(|&count| count > 0)
            .map_or(255, |i| i as u8)
    }
}

pub struct PerBaseQuality {
    quality_counts: Vec<QualityCount>,
    // Computed results
    groups: Vec<BaseGroup>,
    means: Vec<f64>,
    medians: Vec<f64>,
    lower_quartiles: Vec<f64>,
    upper_quartiles: Vec<f64>,
    p10: Vec<f64>,
    p90: Vec<f64>,
    qc_result: QCResult,
}

impl PerBaseQuality {
    pub fn new() -> Self {
        PerBaseQuality {
            quality_counts: Vec::new(),
            groups: Vec::new(),
            means: Vec::new(),
            medians: Vec::new(),
            lower_quartiles: Vec::new(),
            upper_quartiles: Vec::new(),
            p10: Vec::new(),
            p90: Vec::new(),
            qc_result: QCResult::NotRun,
        }
    }

    /// Maximum number of positions to track individually.
    /// Beyond this, per-position data would be grouped anyway for display.
    /// Capping here saves ~100MB/worker for long reads with 100kb+ sequences.
    const MAX_TRACKED_POSITIONS: usize = 1000;

    fn ensure_length(&mut self, len: usize) {
        let target = len.min(Self::MAX_TRACKED_POSITIONS);
        while self.quality_counts.len() < target {
            self.quality_counts.push(QualityCount::new());
        }
    }
}

impl QCModule for PerBaseQuality {
    fn name(&self) -> &str {
        "Per base sequence quality"
    }

    fn process_sequence(&mut self, seq: &Sequence) {
        let len = seq.quality.len().min(Self::MAX_TRACKED_POSITIONS);
        self.ensure_length(len);
        for (i, &q) in seq.quality[..len].iter().enumerate() {
            self.quality_counts[i].add(q);
        }
    }

    fn calculate_results(&mut self, config: &FastQCConfig) {
        if self.quality_counts.is_empty() {
            return;
        }

        // Detect encoding
        let min_char = self
            .quality_counts
            .iter()
            .map(|qc| qc.min_char())
            .min()
            .unwrap_or(33);
        let encoding = PhredEncoding::detect(min_char);
        let offset = encoding.offset();

        self.groups = BaseGroup::make_groups(self.quality_counts.len());

        for group in &self.groups {
            // Merge quality counts across the group
            let mut merged = QualityCount::new();
            for pos in group.start..=group.end {
                if pos < self.quality_counts.len() {
                    for i in 0..128 {
                        merged.counts[i] += self.quality_counts[pos].counts[i];
                        merged.total += self.quality_counts[pos].counts[i];
                    }
                }
            }

            self.means.push(merged.mean(offset));
            self.medians.push(merged.percentile(0.5, offset));
            self.lower_quartiles.push(merged.percentile(0.25, offset));
            self.upper_quartiles.push(merged.percentile(0.75, offset));
            self.p10.push(merged.percentile(0.1, offset));
            self.p90.push(merged.percentile(0.9, offset));
        }

        // Determine pass/warn/fail
        let warn_lower = config
            .get_limit("quality_base_lower")
            .map(|l| l.warn)
            .unwrap_or(10.0);
        let error_lower = config
            .get_limit("quality_base_lower")
            .map(|l| l.error)
            .unwrap_or(5.0);
        let warn_median = config
            .get_limit("quality_base_median")
            .map(|l| l.warn)
            .unwrap_or(25.0);
        let error_median = config
            .get_limit("quality_base_median")
            .map(|l| l.error)
            .unwrap_or(20.0);

        self.qc_result = QCResult::Pass;

        for i in 0..self.groups.len() {
            if self.lower_quartiles[i] < error_lower || self.medians[i] < error_median {
                self.qc_result = QCResult::Fail;
                break;
            }
            if self.lower_quartiles[i] < warn_lower || self.medians[i] < warn_median {
                self.qc_result = QCResult::Warn;
            }
        }
    }

    fn result(&self) -> QCResult {
        self.qc_result
    }

    fn text_data(&self) -> String {
        let mut out = format!(
            ">>Per base sequence quality\t{}\n\
             #Base\tMean\tMedian\tLower Quartile\tUpper Quartile\t10th Percentile\t90th Percentile\n",
            self.result().label()
        );

        for (i, group) in self.groups.iter().enumerate() {
            out.push_str(&format!(
                "{}\t{:.2}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\n",
                group.label(),
                self.means[i],
                self.medians[i],
                self.lower_quartiles[i],
                self.upper_quartiles[i],
                self.p10[i],
                self.p90[i]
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
        let max_q: f64 = self.p90.iter().copied().fold(0.0_f64, f64::max).max(40.0);

        let bar_w = plot.width / n as f64;
        let y_of = |val: f64| plot.y(val / max_q);

        let mut svg = plot.open();

        // Background quality zones
        let good_y = plot.top;
        let good_h = plot.height * (1.0 - 28.0 / max_q);
        let ok_y = plot.top + good_h;
        let ok_h = plot.height * ((28.0 - 20.0) / max_q);
        let bad_y = ok_y + ok_h;
        let bad_h = plot.height - good_h - ok_h;

        svg.push_str(&format!(
            r##"<rect x="{}" y="{}" width="{}" height="{}" fill="#e6ffe6" />"##,
            plot.left, good_y, plot.width, good_h
        ));
        svg.push_str(&format!(
            r##"<rect x="{}" y="{}" width="{}" height="{}" fill="#ffffcc" />"##,
            plot.left, ok_y, plot.width, ok_h
        ));
        svg.push_str(&format!(
            r##"<rect x="{}" y="{}" width="{}" height="{}" fill="#ffe6e6" />"##,
            plot.left, bad_y, plot.width, bad_h
        ));

        // Box plots
        for i in 0..n {
            let x = plot.left + i as f64 * bar_w;
            let cx = x + bar_w / 2.0;

            let y_p90 = y_of(self.p90[i]);
            let y_uq = y_of(self.upper_quartiles[i]);
            let y_med = y_of(self.medians[i]);
            let y_lq = y_of(self.lower_quartiles[i]);
            let y_p10 = y_of(self.p10[i]);

            // Whisker lines
            svg.push_str(&format!(
                r##"<line x1="{cx}" y1="{}" x2="{cx}" y2="{}" stroke="#333" stroke-width="0.5" />"##,
                y_p90, y_uq
            ));
            svg.push_str(&format!(
                r##"<line x1="{cx}" y1="{}" x2="{cx}" y2="{}" stroke="#333" stroke-width="0.5" />"##,
                y_lq, y_p10
            ));

            // Whisker caps
            let cap_w = bar_w * 0.3;
            svg.push_str(&format!(
                r##"<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="#333" stroke-width="0.5" />"##,
                cx - cap_w,
                y_p90,
                cx + cap_w,
                y_p90
            ));
            svg.push_str(&format!(
                r##"<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="#333" stroke-width="0.5" />"##,
                cx - cap_w,
                y_p10,
                cx + cap_w,
                y_p10
            ));

            // IQR box
            let box_w = bar_w * 0.6;
            let box_h = (y_lq - y_uq).abs().max(1.0);
            svg.push_str(&format!(
                r##"<rect x="{}" y="{}" width="{}" height="{}" fill="#ffd700" stroke="#333" stroke-width="0.5" />"##,
                cx - box_w / 2.0,
                y_uq.min(y_lq),
                box_w,
                box_h
            ));

            // Median line
            svg.push_str(&format!(
                r##"<line x1="{}" y1="{y_med}" x2="{}" y2="{y_med}" stroke="red" stroke-width="1.5" />"##,
                cx - box_w / 2.0,
                cx + box_w / 2.0
            ));
        }

        // Mean line
        polyline(
            &mut svg,
            (0..n).map(|i| {
                (
                    plot.left + i as f64 * bar_w + bar_w / 2.0,
                    y_of(self.means[i]),
                )
            }),
            r##"stroke="#2222ff" stroke-width="1""##,
        );

        plot.axes(&mut svg);

        // Y-axis labels
        let step = if max_q > 30.0 { 10.0 } else { 5.0 };
        let mut v = 0.0;
        while v <= max_q {
            plot.y_tick(&mut svg, y_of(v), v as u32);
            v += step;
        }

        // X-axis labels (show subset)
        let label_step = (n / 20).max(1);
        for i in (0..n).step_by(label_step) {
            let x = plot.left + i as f64 * bar_w + bar_w / 2.0;
            plot.x_tick_rotated(&mut svg, x, self.groups[i].label());
        }

        plot.finish(
            svg,
            "Quality scores across all bases",
            "Quality Score",
            "Position in read (bp)",
        )
    }

    fn as_any_mut(&mut self) -> &mut dyn Any {
        self
    }

    fn merge_from(&mut self, other: &mut dyn QCModule) {
        if let Some(other) = other.as_any_mut().downcast_mut::<Self>() {
            self.ensure_length(other.quality_counts.len());
            for (i, oqc) in other.quality_counts.iter().enumerate() {
                for j in 0..128 {
                    self.quality_counts[i].counts[j] += oqc.counts[j];
                }
                self.quality_counts[i].total += oqc.total;
            }
        }
    }

    fn supports_merge(&self) -> bool {
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Phred+33: '#' = Q2, 'I' = Q40.
    fn sample_counts() -> QualityCount {
        let mut qc = QualityCount::new();
        for _ in 0..3 {
            qc.add(b'#');
        }
        for _ in 0..2 {
            qc.add(b'I');
        }
        qc
    }

    #[test]
    fn mean_matches_hand_computed_value() {
        let qc = sample_counts();
        // (2*3 + 40*2) / 5 = 17.2
        assert!((qc.mean(33) - 17.2).abs() < 1e-9);
    }

    #[test]
    fn percentile_matches_hand_computed_value() {
        let qc = sample_counts();
        // median (p50): target = ceil(5*0.5) = 3 -> falls within the Q2 bucket
        assert_eq!(qc.percentile(0.5, 33), 2.0);
        // p90: target = ceil(5*0.9) = 5 -> falls within the Q40 bucket
        assert_eq!(qc.percentile(0.9, 33), 40.0);
    }

    #[test]
    fn empty_counts_return_zero_not_panic() {
        let qc = QualityCount::new();
        assert_eq!(qc.mean(33), 0.0);
        assert_eq!(qc.percentile(0.5, 33), 0.0);
    }
}
