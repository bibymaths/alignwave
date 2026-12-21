//! A minimal SVG writer for the plots charton cannot draw (see [`super`]):
//! rectangles, lines, polylines, text and embedded PNG images, plus a
//! linear axis. Numbers are written with two decimals, so the output is a
//! pure function of the input.

use std::fmt::Write as _;

use super::style::{FONT_STACK, INK};

/// Escape `s` for SVG text and attribute values.
pub(crate) fn esc(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            // Control characters are not allowed in XML 1.0.
            c if (c as u32) < 0x20 && c != '\t' && c != '\n' && c != '\r' => out.push(' '),
            c => out.push(c),
        }
    }
    out
}

/// Fixed two-decimal number (no `-0.00`).
pub(crate) fn num(v: f64) -> String {
    let s = format!("{v:.2}");
    if s == "-0.00" {
        "0.00".into()
    } else {
        s
    }
}

/// Text anchor.
#[derive(Clone, Copy)]
pub(crate) enum Anchor {
    Start,
    Middle,
    End,
}

impl Anchor {
    fn css(self) -> &'static str {
        match self {
            Anchor::Start => "start",
            Anchor::Middle => "middle",
            Anchor::End => "end",
        }
    }
}

/// An SVG document under construction.
pub(crate) struct Svg {
    w: f64,
    h: f64,
    body: String,
}

impl Svg {
    /// A `w x h` canvas with a white background.
    pub(crate) fn new(w: f64, h: f64) -> Svg {
        let mut s = Svg {
            w,
            h,
            body: String::new(),
        };
        s.rect(0.0, 0.0, w, h, "#ffffff", None);
        s
    }

    pub(crate) fn rect(
        &mut self,
        x: f64,
        y: f64,
        w: f64,
        h: f64,
        fill: &str,
        stroke: Option<&str>,
    ) {
        let stroke = stroke.map_or(String::new(), |c| {
            format!(" stroke=\"{c}\" stroke-width=\"1\"")
        });
        let _ = writeln!(
            self.body,
            "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" fill=\"{fill}\"{stroke}/>",
            num(x),
            num(y),
            num(w),
            num(h)
        );
    }

    pub(crate) fn line(&mut self, x1: f64, y1: f64, x2: f64, y2: f64, color: &str, width: f64) {
        let _ = writeln!(
            self.body,
            "<line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" stroke=\"{color}\" stroke-width=\"{}\" stroke-linecap=\"square\"/>",
            num(x1),
            num(y1),
            num(x2),
            num(y2),
            num(width)
        );
    }

    /// An open polyline; consecutive points equal at two decimals are
    /// written once.
    pub(crate) fn polyline(&mut self, pts: &[(f64, f64)], color: &str, width: f64) {
        let mut out = String::new();
        let mut last = String::new();
        for &(x, y) in pts {
            let p = format!("{},{}", num(x), num(y));
            if p != last {
                if !out.is_empty() {
                    out.push(' ');
                }
                out.push_str(&p);
                last = p;
            }
        }
        let _ = writeln!(
            self.body,
            "<polyline points=\"{out}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"{}\" stroke-linejoin=\"round\" stroke-linecap=\"round\"/>",
            num(width)
        );
    }

    /// Text at `(x, y)` (baseline), optionally rotated by `rotate` degrees
    /// about that point.
    pub(crate) fn text(&mut self, x: f64, y: f64, s: &str, size: f64, anchor: Anchor, rotate: f64) {
        let rot = if rotate == 0.0 {
            String::new()
        } else {
            format!(
                " transform=\"rotate({} {} {})\"",
                num(rotate),
                num(x),
                num(y)
            )
        };
        let _ = writeln!(
            self.body,
            "<text x=\"{}\" y=\"{}\" font-family=\"{FONT_STACK}\" font-size=\"{}\" fill=\"{INK}\" text-anchor=\"{}\"{rot}>{}</text>",
            num(x),
            num(y),
            num(size),
            anchor.css(),
            esc(s)
        );
    }

    /// An embedded PNG stretched over `(x, y, w, h)`, drawn with
    /// nearest-neighbour sampling.
    pub(crate) fn png(&mut self, x: f64, y: f64, w: f64, h: f64, png: &[u8]) {
        let _ = writeln!(
            self.body,
            "<image x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" preserveAspectRatio=\"none\" image-rendering=\"optimizeSpeed\" style=\"image-rendering:pixelated\" href=\"data:image/png;base64,{}\"/>",
            num(x),
            num(y),
            num(w),
            num(h),
            charton::base64::encode(png)
        );
    }

    /// Title centred at the top.
    pub(crate) fn title(&mut self, title: &str) {
        let w = self.w;
        self.text(w / 2.0, 28.0, title, 16.0, Anchor::Middle, 0.0);
    }

    pub(crate) fn finish(self) -> String {
        format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{}\" height=\"{}\" viewBox=\"0 0 {} {}\">\n{}</svg>\n",
            num(self.w),
            num(self.h),
            num(self.w),
            num(self.h),
            self.body
        )
    }
}

/// About `n` "nice" ticks (steps of 1, 2 or 5 times a power of ten) in
/// `[lo, hi]`. A degenerate range gives `[lo]`.
pub(crate) fn ticks(lo: f64, hi: f64, n: usize) -> Vec<f64> {
    if !(lo.is_finite() && hi.is_finite()) || hi <= lo || n == 0 {
        return vec![lo];
    }
    let raw = (hi - lo) / n as f64;
    let mag = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0]
        .iter()
        .map(|m| m * mag)
        .find(|s| *s >= raw)
        .unwrap_or(10.0 * mag);
    let first = (lo / step).ceil() as i64;
    let last = (hi / step).floor() as i64;
    (first..=last).map(|k| k as f64 * step).collect()
}

/// Tick label: an integer without decimals, otherwise up to three
/// significant decimals with trailing zeros removed.
pub(crate) fn label(v: f64) -> String {
    if v == v.round() && v.abs() < 1e15 {
        format!("{}", v as i64)
    } else {
        let s = format!("{v:.3}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

/// The "no data" plot: the title and a centred note on a 640 x 360 canvas.
pub(crate) fn no_data(title: &str) -> String {
    let mut s = Svg::new(640.0, 360.0);
    s.title(title);
    s.rect(
        40.0,
        50.0,
        560.0,
        270.0,
        "#ffffff",
        Some(super::style::MISSING),
    );
    s.text(320.0, 190.0, "no data", 14.0, Anchor::Middle, 0.0);
    s.finish()
}
