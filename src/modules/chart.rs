//! Shared SVG furniture for the report charts.
//!
//! Every chart is drawn on the same 800 x 400 canvas, with the same axes,
//! tick labels, title and axis titles. A module computes its own data marks
//! and hands the text of its labels to the helpers here, so the geometry and
//! the look of the charts are defined once.

use std::fmt::Display;

const WIDTH: f64 = 800.0;
const HEIGHT: f64 = 400.0;
const MARGIN_RIGHT: f64 = 20.0;
const MARGIN_TOP: f64 = 30.0;

/// The plot rectangle inside the canvas margins.
///
/// The coordinate helpers keep the same order of floating-point operations
/// as the per-chart arithmetic they replaced, because the numbers are written
/// into the SVG at full precision and a reordered sum would change them in
/// the last digit.
#[derive(Clone, Copy)]
pub(super) struct Plot {
    /// Canvas x of the left edge, which is also the left margin.
    pub left: f64,
    /// Canvas y of the top edge, which is also the top margin.
    pub top: f64,
    pub width: f64,
    pub height: f64,
}

impl Plot {
    /// A plot with the standard top and right margins and the given left and
    /// bottom ones.
    pub(super) fn new(margin_left: f64, margin_bottom: f64) -> Self {
        Plot {
            left: margin_left,
            top: MARGIN_TOP,
            width: WIDTH - margin_left - MARGIN_RIGHT,
            height: HEIGHT - MARGIN_TOP - margin_bottom,
        }
    }

    /// Canvas x of the point `frac` (0 to 1) of the way across the plot.
    pub(super) fn x(&self, frac: f64) -> f64 {
        self.left + frac * self.width
    }

    /// Canvas y of the point `frac` (0 to 1) of the way up the plot.
    pub(super) fn y(&self, frac: f64) -> f64 {
        self.top + self.height * (1.0 - frac)
    }

    /// Canvas x of the centre of slot `i` when the plot is cut into `n` equal
    /// slots, as the per-position charts do.
    pub(super) fn slot_x(&self, i: usize, n: usize) -> f64 {
        self.x((i as f64 + 0.5) / n as f64)
    }

    /// Canvas y of the x axis.
    pub(super) fn bottom(&self) -> f64 {
        self.top + self.height
    }

    /// Canvas x of the right edge.
    pub(super) fn right(&self) -> f64 {
        self.left + self.width
    }

    /// The opening `<svg>` tag of the standard canvas.
    pub(super) fn open(&self) -> String {
        format!(
            r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {} {}" font-family="Arial, sans-serif" font-size="11">"##,
            WIDTH, HEIGHT
        )
    }

    /// The left and bottom axis lines.
    pub(super) fn axes(&self, svg: &mut String) {
        svg.push_str(&format!(
            r##"<line x1="{l}" y1="{t}" x2="{l}" y2="{b}" stroke="black" />"##,
            l = self.left,
            t = self.top,
            b = self.bottom()
        ));
        svg.push_str(&format!(
            r##"<line x1="{l}" y1="{b}" x2="{r}" y2="{b}" stroke="black" />"##,
            l = self.left,
            b = self.bottom(),
            r = self.right()
        ));
    }

    /// A right-aligned label beside the y axis, centred on canvas `y`.
    pub(super) fn y_tick(&self, svg: &mut String, y: f64, label: impl Display) {
        svg.push_str(&format!(
            r##"<text x="{}" y="{}" text-anchor="end" dominant-baseline="middle" font-size="10">{}</text>"##,
            self.left - 5.0,
            y,
            label
        ));
    }

    /// Six evenly spaced y-axis labels from 0 to `max`, worded by `label`.
    pub(super) fn y_ticks(&self, svg: &mut String, max: f64, label: impl Fn(f64) -> String) {
        let steps = 5;
        for i in 0..=steps {
            let frac = i as f64 / steps as f64;
            self.y_tick(svg, self.y(frac), label(max * frac));
        }
    }

    /// A label centred under the x axis at canvas `x`.
    pub(super) fn x_tick(&self, svg: &mut String, x: f64, label: impl Display) {
        svg.push_str(&format!(
            r##"<text x="{}" y="{}" text-anchor="middle" font-size="10">{}</text>"##,
            x,
            self.bottom() + 15.0,
            label
        ));
    }

    /// A label under the x axis at canvas `x`, turned 45 degrees so long
    /// labels do not run into each other.
    pub(super) fn x_tick_rotated(&self, svg: &mut String, x: f64, label: impl Display) {
        let y = self.bottom() + 15.0;
        svg.push_str(&format!(
            r##"<text x="{x}" y="{y}" text-anchor="end" transform="rotate(-45 {x} {y})" font-size="9">{label}</text>"##
        ));
    }

    /// Rotated labels for the `n` slots of [`Plot::slot_x`], thinned to one
    /// every `n / max_labels` slots (and never fewer than every slot).
    pub(super) fn slot_labels(
        &self,
        svg: &mut String,
        n: usize,
        max_labels: usize,
        label: impl Fn(usize) -> String,
    ) {
        let step = (n / max_labels).max(1);
        for i in (0..n).step_by(step) {
            self.x_tick_rotated(svg, self.slot_x(i, n), label(i));
        }
    }

    /// The chart title and the two axis titles, then the closing tag.
    /// Returns the finished SVG.
    pub(super) fn finish(
        &self,
        mut svg: String,
        title: &str,
        y_label: &str,
        x_label: &str,
    ) -> String {
        svg.push_str(&format!(
            r##"<text x="{}" y="18" text-anchor="middle" font-size="13" font-weight="bold">{}</text>"##,
            WIDTH / 2.0,
            title
        ));
        let middle = self.top + self.height / 2.0;
        svg.push_str(&format!(
            r##"<text x="15" y="{middle}" text-anchor="middle" transform="rotate(-90 15 {middle})" font-size="11">{y_label}</text>"##
        ));
        svg.push_str(&format!(
            r##"<text x="{}" y="{}" text-anchor="middle" font-size="11">{}</text>"##,
            self.left + self.width / 2.0,
            HEIGHT - 5.0,
            x_label
        ));
        svg.push_str("</svg>");
        svg
    }
}

/// Append an unfilled `<polyline>` through `points`, drawn with the given
/// stroke attributes (for example `stroke="#ff0000" stroke-width="2"`).
/// Coordinates are written to one decimal place.
pub(super) fn polyline(
    svg: &mut String,
    points: impl IntoIterator<Item = (f64, f64)>,
    stroke: &str,
) {
    svg.push_str(r##"<polyline points=""##);
    for (i, (x, y)) in points.into_iter().enumerate() {
        if i > 0 {
            svg.push(' ');
        }
        svg.push_str(&format!("{:.1},{:.1}", x, y));
    }
    svg.push_str(&format!(r##"" fill="none" {stroke} />"##));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn plot() -> Plot {
        Plot::new(60.0, 80.0)
    }

    #[test]
    fn the_plot_sits_inside_the_canvas_margins() {
        let p = plot();
        assert_eq!(
            (p.left, p.top, p.width, p.height),
            (60.0, 30.0, 720.0, 290.0)
        );
        assert_eq!((p.right(), p.bottom()), (780.0, 320.0));
    }

    #[test]
    fn fractions_map_onto_the_plot_with_y_growing_upward() {
        let p = plot();
        assert_eq!((p.x(0.0), p.x(1.0)), (60.0, 780.0));
        assert_eq!((p.y(0.0), p.y(1.0)), (320.0, 30.0));
    }

    #[test]
    fn slots_are_centred_in_equal_slices_of_the_plot() {
        let p = plot();
        // Four slots of 180 px each, starting at the left margin.
        let centres: Vec<f64> = (0..4).map(|i| p.slot_x(i, 4)).collect();
        assert_eq!(centres, [150.0, 330.0, 510.0, 690.0]);
    }

    #[test]
    fn open_declares_the_standard_canvas() {
        assert_eq!(
            plot().open(),
            r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 800 400" font-family="Arial, sans-serif" font-size="11">"##
        );
    }

    #[test]
    fn axes_run_along_the_left_and_bottom_edges() {
        let mut svg = String::new();
        plot().axes(&mut svg);
        assert_eq!(
            svg,
            concat!(
                r##"<line x1="60" y1="30" x2="60" y2="320" stroke="black" />"##,
                r##"<line x1="60" y1="320" x2="780" y2="320" stroke="black" />"##
            )
        );
    }

    #[test]
    fn y_ticks_label_zero_to_max_in_six_even_steps() {
        let mut svg = String::new();
        plot().y_ticks(&mut svg, 10.0, |v| format!("L{v}"));
        let labels: Vec<&str> = svg
            .split(r#"font-size="10">"#)
            .skip(1)
            .map(|rest| rest.split("</text>").next().unwrap())
            .collect();
        assert_eq!(labels, ["L0", "L2", "L4", "L6", "L8", "L10"]);
    }

    #[test]
    fn y_tick_is_right_aligned_five_pixels_left_of_the_axis() {
        let mut svg = String::new();
        plot().y_tick(&mut svg, 175.0, "20%");
        assert_eq!(
            svg,
            r##"<text x="55" y="175" text-anchor="end" dominant-baseline="middle" font-size="10">20%</text>"##
        );
    }

    #[test]
    fn x_ticks_hang_fifteen_pixels_below_the_axis() {
        let p = plot();
        let (mut flat, mut turned) = (String::new(), String::new());
        p.x_tick(&mut flat, 100.5, 7);
        p.x_tick_rotated(&mut turned, 100.5, "12-14");
        assert_eq!(
            flat,
            r##"<text x="100.5" y="335" text-anchor="middle" font-size="10">7</text>"##
        );
        assert_eq!(
            turned,
            r##"<text x="100.5" y="335" text-anchor="end" transform="rotate(-45 100.5 335)" font-size="9">12-14</text>"##
        );
    }

    #[test]
    fn slot_labels_are_thinned_but_never_below_one_per_slot() {
        let p = plot();
        let count = |n, max| {
            let mut svg = String::new();
            p.slot_labels(&mut svg, n, max, |i| i.to_string());
            svg.matches("rotate(-45").count()
        };
        // 100 slots, about 15 labels: every 6th slot, so slots 0, 6, ..., 96.
        assert_eq!(count(100, 15), 17);
        // Fewer slots than the budget: every slot gets a label.
        assert_eq!(count(16, 16), 16);
        assert_eq!(count(5, 15), 5);
    }

    #[test]
    fn finish_adds_the_titles_and_closes_the_svg() {
        let svg = plot().finish("<g/>".to_string(), "Title", "Count", "Position (bp)");
        assert_eq!(
            svg,
            concat!(
                "<g/>",
                r##"<text x="400" y="18" text-anchor="middle" font-size="13" font-weight="bold">Title</text>"##,
                r##"<text x="15" y="175" text-anchor="middle" transform="rotate(-90 15 175)" font-size="11">Count</text>"##,
                r##"<text x="420" y="395" text-anchor="middle" font-size="11">Position (bp)</text>"##,
                "</svg>"
            )
        );
    }

    #[test]
    fn polyline_writes_points_to_one_decimal_place() {
        let mut svg = String::new();
        polyline(
            &mut svg,
            [(1.0, 2.26), (7.77, 4.0)],
            r##"stroke="red" stroke-width="2""##,
        );
        assert_eq!(
            svg,
            r##"<polyline points="1.0,2.3 7.8,4.0" fill="none" stroke="red" stroke-width="2" />"##
        );
    }
}
