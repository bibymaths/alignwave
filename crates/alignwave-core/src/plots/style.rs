//! The one colour-blind-safe style shared by every plot and the web app.
//!
//! - Categories: the Okabe–Ito palette ([`OKABE_ITO`]; Okabe & Ito, "Color
//!   Universal Design", 2002), in its usual order.
//! - Heatmaps: viridis. Charts drawn by charton use its built-in
//!   `ColorMap::Viridis`; the direct-SVG plots (the DP heatmap colour bar
//!   and raster) interpolate linearly between the ten [`VIRIDIS`] stops
//!   (matplotlib's viridis sampled at `0, 1/9, ..., 1`). Both are viridis;
//!   charton uses its own sixteen stops, so the two can differ in the last
//!   hex digit.
//! - Missing data (a skipped grid point, a NaN cell): [`MISSING`].
//! - Text: [`FONT_FAMILY`], the embedded font (see [`super`]).
//!
//! [`palette_json`] exports all of this for the web app.

/// Okabe–Ito categorical palette: black, orange, sky blue, bluish green,
/// yellow, blue, vermilion, reddish purple.
pub const OKABE_ITO: [&str; 8] = [
    "#000000", "#e69f00", "#56b4e9", "#009e73", "#f0e442", "#0072b2", "#d55e00", "#cc79a7",
];

/// Viridis ramp, low to high: ten evenly spaced stops.
pub const VIRIDIS: [&str; 10] = [
    "#440154", "#482878", "#3e4989", "#31688e", "#26828e", "#1f9e89", "#35b779", "#6ece58",
    "#b5de2b", "#fde725",
];

/// Fill for cells with no data.
pub const MISSING: &str = "#d9d9d9";

/// Colour of overlays drawn on a viridis heatmap (the DP path): Okabe–Ito
/// vermilion.
pub const OVERLAY: &str = OKABE_ITO[6];

/// Colour of the anchor segments of an anchored DP heatmap, drawn under
/// the path: white.
pub const ANCHOR: &str = "#ffffff";

/// Text and axis colour.
pub const INK: &str = "#222222";

/// Family name of the embedded font (`assets/fonts/Inter-Regular-subset.ttf`).
pub const FONT_FAMILY: &str = "Inter";

/// The CSS font stack written into SVG text: the embedded family first.
pub const FONT_STACK: &str = "Inter, sans-serif";

/// The style as JSON, for the web app:
///
/// ```json
/// {"categorical": ["#000000", ...], "categorical_name": "okabe-ito",
///  "font_family": "Inter", "ink": "#222222", "missing": "#d9d9d9",
///  "overlay": "#d55e00", "sequential": ["#440154", ...],
///  "sequential_name": "viridis"}
/// ```
///
/// Keys are sorted; colours are lower-case `#rrggbb`.
pub fn palette_json() -> String {
    serde_json::json!({
        "categorical_name": "okabe-ito",
        "categorical": OKABE_ITO,
        "sequential_name": "viridis",
        "sequential": VIRIDIS,
        "missing": MISSING,
        "overlay": OVERLAY,
        "ink": INK,
        "font_family": FONT_FAMILY,
    })
    .to_string()
}

/// `#rrggbb` to RGB. Panics on a malformed constant (only used on the
/// constants above).
pub(crate) fn rgb(hex: &str) -> [u8; 3] {
    let p = |k: usize| u8::from_str_radix(&hex[k..k + 2], 16).expect("hex colour");
    [p(1), p(3), p(5)]
}

/// Viridis at `t` in `[0, 1]` (clamped; NaN gives [`MISSING`]), linearly
/// interpolated between the [`VIRIDIS`] stops.
pub(crate) fn viridis(t: f64) -> [u8; 3] {
    if t.is_nan() {
        return rgb(MISSING);
    }
    let t = t.clamp(0.0, 1.0) * (VIRIDIS.len() - 1) as f64;
    let k = (t.floor() as usize).min(VIRIDIS.len() - 2);
    let f = t - k as f64;
    let (a, b) = (rgb(VIRIDIS[k]), rgb(VIRIDIS[k + 1]));
    let mix = |x: u8, y: u8| (x as f64 + (y as f64 - x as f64) * f).round() as u8;
    [mix(a[0], b[0]), mix(a[1], b[1]), mix(a[2], b[2])]
}

/// `#rrggbb` of an RGB triple.
pub(crate) fn hex(c: [u8; 3]) -> String {
    format!("#{:02x}{:02x}{:02x}", c[0], c[1], c[2])
}
