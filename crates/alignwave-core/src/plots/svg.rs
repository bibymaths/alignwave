//! A minimal SVG writer for the plots charton cannot draw (see [`super`]):
//! rectangles, lines, polylines, text and embedded PNG images, plus a
//! linear axis. Numbers are written with two decimals, so the output is a
//! pure function of the input.

use std::fmt::Write as _;

use super::style::{hex, viridis, FONT_STACK, INK, MISSING};
use crate::{AwError, Result};

/// Escape `s` for SVG text and attribute values (XML escaping only; run
/// user-derived text through [`super::clean_label`] first).
pub(crate) fn esc(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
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
            esc(&super::clean_label(s))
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
/// decimals with trailing zeros removed; never `-0`.
pub(crate) fn label(v: f64) -> String {
    let s = if v == v.round() && v.abs() < 1e15 {
        format!("{}", v as i64)
    } else {
        let s = format!("{v:.3}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    };
    // Never "-0" (from -0.0004 and the like).
    if s == "-0" {
        "0".into()
    } else {
        s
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

/// RGBA PNG of a `rows x cols` row-major grid, one pixel per value,
/// coloured by viridis over `lo..=hi`; NaN is [`super::style::MISSING`], and
/// a constant range (`lo == hi`) is drawn at the middle of the ramp.
pub(crate) fn heat_png(
    rows: usize,
    cols: usize,
    vals: &[f32],
    lo: f32,
    hi: f32,
) -> Result<Vec<u8>> {
    let mut pm = resvg::tiny_skia::Pixmap::new(cols as u32, rows as u32)
        .ok_or_else(|| AwError::Plot("heatmap: empty raster".into()))?;
    let span = hi - lo;
    for (px, &v) in pm.data_mut().as_chunks_mut::<4>().0.iter_mut().zip(vals) {
        let t = if v.is_nan() {
            f64::NAN
        } else if span > 0.0 {
            ((v - lo) / span) as f64
        } else {
            0.5
        };
        let c = viridis(t);
        px.copy_from_slice(&[c[0], c[1], c[2], 255]);
    }
    pm.encode_png()
        .map_err(|e| AwError::Plot(format!("heatmap raster: {e}")))
}

/// Vertical viridis colour bar `16` wide at `(x, top)`, `h` high, with
/// `caption` below it. `range` is the `(lo, hi)` of the colours; `None`
/// (no finite value) draws a grey bar labelled "no data", and `lo == hi` a
/// solid bar (the colour [`heat_png`] uses) with one label.
pub(crate) fn colour_bar(
    s: &mut Svg,
    x: f64,
    top: f64,
    h: f64,
    range: Option<(f64, f64)>,
    caption: &str,
) {
    let w = 16.0;
    let tx = x + w + 6.0;
    match range {
        Some((lo, hi)) if hi > lo => {
            let steps = 64;
            for k in 0..steps {
                let t = 1.0 - (k as f64 + 0.5) / steps as f64;
                let y = top + h * k as f64 / steps as f64;
                s.rect(x, y, w, h / steps as f64 + 0.5, &hex(viridis(t)), None);
            }
            for (v, y) in [(hi, top), ((lo + hi) / 2.0, top + h / 2.0), (lo, top + h)] {
                s.text(tx, y + 4.0, &label(v), 11.0, Anchor::Start, 0.0);
            }
        }
        Some((v, _)) => {
            s.rect(x, top, w, h, &hex(viridis(0.5)), None);
            s.text(tx, top + h / 2.0 + 4.0, &label(v), 11.0, Anchor::Start, 0.0);
        }
        None => {
            s.rect(x, top, w, h, MISSING, None);
            s.text(tx, top + 4.0, "no data", 11.0, Anchor::Start, 0.0);
        }
    }
    s.rect(x, top, w, h, "none", Some(INK));
    s.text(
        x + w / 2.0,
        top + h + 24.0,
        caption,
        11.0,
        Anchor::Middle,
        0.0,
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn labels_never_negative_zero() {
        assert_eq!(label(-0.0), "0");
        assert_eq!(label(-0.0004), "0");
        assert_eq!(label(-0.25), "-0.25");
        assert_eq!(label(3.0), "3");
        assert_eq!(num(-0.001), "0.00");
    }

    #[test]
    fn clean_label_drops_controls_only() {
        assert_eq!(
            super::super::clean_label("a\u{1}b<&\"\u{7f}\u{85}"),
            "a b<&\"  "
        );
        assert_eq!(esc("a<&\"'>"), "a&lt;&amp;&quot;&apos;&gt;");
    }

    #[test]
    fn unique_labels_find_a_free_suffix() {
        let names: Vec<String> = ["a", "a (2)", "a", "a", "b\u{1}"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        assert_eq!(
            super::super::pair::unique_labels(&names),
            ["a", "a (2)", "a (3)", "a (4)", "b "]
        );
    }
}
