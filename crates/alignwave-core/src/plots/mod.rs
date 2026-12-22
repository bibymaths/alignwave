//! Plots: every figure alignwave exports, as PDF and SVG, plus PNG on
//! request.
//!
//! # API
//!
//! Every plot function takes `(data..., title: &str, fmts: &[PlotFormat])`
//! and returns a [`PlotSet`] whose files are `plots/<name>.<ext>`, with one
//! fixed `<name>` per function:
//!
//! | function | `<name>` | data | drawn by |
//! |---|---|---|---|
//! | [`dp_heatmap`] | `dp_heatmap_<mode>` (`global`, `local`, `semiglobal`, `lcs`) | [`LodMosaic`] + DP [`Path`](crate::dp::Path) + [`Mode`](crate::Mode) | direct SVG |
//! | [`dp_heatmap_anchored`] | `dp_heatmap_<mode>` | [`stitched_mosaic`] + path + [`anchor_segments`] | direct SVG |
//! | [`residue_support_panel`] | `residue_support` | `&[SupportRow]` | charton (two panels) |
//! | [`blocks_comparison`] | `blocks_comparison` | `&[(&str, &[Block])]` | charton |
//! | [`method_comparison`] | `method_comparison` | [`crate::compare_methods`] rows | charton |
//! | [`substitution_heatmap`] | `substitution_heatmap` | [`crate::substitution_counts`] | charton |
//! | [`identity_heatmap`] | `identity_heatmap` | `&MsaResult` | charton; direct SVG raster above 128 sequences |
//! | [`dendrogram`] | `dendrogram` | `&MsaResult` | direct SVG |
//! | [`conservation_track`] | `conservation` | `MsaResult::conservation` | charton |
//! | [`gap_grid_surface`] | `gap_grid` | `&GapGrid` | charton |
//! | [`builder_comparison`] | `builder_comparison` | `MsaResult::builder_scores` | charton |
//! | [`refine_trace`] | `refine_trace` | `MsaResult::refine_trace` | charton |
//!
//! [`msa_plots`] renders all six MSA plots of one result.
//!
//! Labels: every user-derived label (sequence ids, block-set and method
//! names, titles) goes through one cleaning step that turns control
//! characters (NCBI's Ctrl-A, for one) into spaces, so that no input can
//! make a file that is not well-formed XML; charton and the direct-SVG
//! writer then XML-escape it.
//!
//! Formats: `fmts` is a set. It is deduplicated and the files come in the
//! fixed order PDF, SVG, PNG; PNG is produced only when [`PlotFormat::Png`]
//! is in `fmts`. An empty `fmts` is [`AwError::InvalidInput`]. Degenerate
//! data (no rows, only NaN values, an empty tree...) gives a valid "no data"
//! plot with the title; each function documents its cases and the inputs
//! that are `InvalidInput` instead.
//!
//! # charton 0.10
//!
//! charton is a grammar-of-graphics engine (Altair-like). Marks: point,
//! line, bar, area, rect (heatmap over continuous or categorical axes),
//! rule, tick, text, path, polygon, boxplot, violin, errorbar, histogram,
//! density, 2D density and contour, with layering (`and`), facets, polar
//! coordinates and a geo projection. Exports: SVG with no feature; PNG with
//! feature `png` (tiny-skia) and PDF with feature `pdf` (krilla); `wgpu`
//! and `terminal` add GPU and terminal output. It has no tree / dendrogram
//! mark and no raster-image mark, and no 3D surface.
//!
//! Its `pdf` and `png` features resolve text through a process-wide fontdb
//! that loads every system font (`charton::core::font`), so their output
//! would depend on the machine. alignwave therefore enables **no** charton
//! feature and uses charton only to produce SVG. PDF and PNG are made from
//! that SVG (or from the direct SVG below) with `usvg` 0.45, `svg2pdf` 0.13
//! and `resvg` 0.45, whose font database holds only the embedded font.
//!
//! Direct SVG (the private `svg` module):
//! - [`dendrogram`]: charton has no tree layout.
//! - [`dp_heatmap`]: charton's rect mark writes one `<rect>` per cell (about
//!   20 MB of SVG for the 512 x 512 bins below), so the heatmap is one
//!   embedded PNG image (nearest-neighbour sampled) with the path, axes
//!   and colour bar drawn as SVG.
//! - [`identity_heatmap`] above [`IDENTITY_CELLS_MAX_SEQS`] (128) sequences,
//!   or with a non-finite identity: the same raster machinery.
//! - The "no data" plots.
//!
//! Category order: charton 0.10 ignores explicit discrete domains on its
//! rect mark and orders categories by first appearance in the data (first
//! y category at the bottom), so every plot emits its rows in the order it
//! wants on the axes.
//!
//! [`gap_grid_surface`] draws the grid surface as a heatmap (open x extend,
//! coloured by SP): charton has no 3D surface.
//!
//! # Fonts
//!
//! One embedded font, `assets/fonts/Inter-Regular-subset.ttf` (Inter 4.001
//! subset to Basic Latin, Latin-1 and a few symbols; SIL Open Font License
//! 1.1, `assets/fonts/OFL.txt`). PDF and PNG text use only this font: the
//! usvg font database contains nothing else, and every generic family maps
//! to it, so no system font is ever read. PDF embeds a subset of it. SVG
//! files reference it by name (`font-family="Inter, sans-serif"` in direct
//! SVG; charton writes its theme font stack, Inter first) and do not embed
//! it, so an SVG viewer draws the text with its own copy of Inter or a
//! sans-serif fallback; text positions are fixed in the SVG either way.
//! A character outside the subset is drawn as the font's `.notdef` glyph in
//! PDF/PNG.
//!
//! # Determinism
//!
//! The same input gives byte-identical files, on every run on one machine:
//! charton's SVG and the direct SVG are pure functions of the data (fixed
//! decimals, no ids from counters or clocks); `svg2pdf::to_pdf` writes no
//! creation date, modification date or document id (its info dictionary
//! has only `Producer (svg2pdf)`), and its font subset tag is a hash of the
//! glyphs used; resvg's rasteriser and PNG encoder have no time or random
//! input. Nothing needed pinning or stripping. The tests check this for
//! every plot and format.
//!
//! # wasm32
//!
//! The module is always built, on every target, with all three formats:
//! charton (no features), usvg, svg2pdf and resvg are pure Rust, read no
//! files (external `href`s are refused) and build for
//! `wasm32-unknown-unknown`. PNG works on wasm32 too. `tests/plots_wasm.rs`
//! renders a charton plot and a direct-SVG plot in all three formats under
//! wasm-bindgen-test (CI's wasm job runs it in Node).

mod dp;
mod msa;
mod pair;
pub mod style;
pub(crate) mod svg;

use std::sync::{Arc, OnceLock};

use charton::prelude::*;
use resvg::usvg;

pub use self::dp::{
    anchor_segments, dp_heatmap, dp_heatmap_anchored, lod_mosaic, stitched_mosaic, LodMosaic,
    HEATMAP_MAX_BINS,
};
pub use self::msa::{
    builder_comparison, conservation_track, dendrogram, gap_grid_surface, identity_heatmap,
    identity_order, msa_plots, refine_trace, IDENTITY_CELLS_MAX_SEQS,
};
pub use self::pair::{
    blocks_comparison, method_comparison, residue_support_panel, substitution_heatmap,
};
pub use self::style::palette_json;
use crate::{AwError, Result};

/// An output format.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum PlotFormat {
    Pdf,
    Svg,
    Png,
}

impl PlotFormat {
    /// File extension: `pdf`, `svg` or `png`.
    pub fn ext(self) -> &'static str {
        match self {
            PlotFormat::Pdf => "pdf",
            PlotFormat::Svg => "svg",
            PlotFormat::Png => "png",
        }
    }
}

/// The files of one plot: `(relative path, bytes)` with paths
/// `plots/<name>.<ext>`, in the order PDF, SVG, PNG.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PlotSet {
    pub files: Vec<(String, Vec<u8>)>,
}

impl PlotSet {
    /// Append the files of `other`.
    pub fn extend(&mut self, other: PlotSet) {
        self.files.extend(other.files);
    }
}

/// PNG pixels per SVG unit (an SVG unit is a CSS pixel, 96 dpi): 2 gives
/// 192 dpi.
pub const PNG_SCALE: f32 = 2.0;

/// The embedded font (see the module docs).
const FONT: &[u8] = include_bytes!("../../assets/fonts/Inter-Regular-subset.ttf");

/// The font database of every conversion: the embedded font only, with all
/// generic families mapped to it.
fn fontdb() -> Arc<usvg::fontdb::Database> {
    static DB: OnceLock<Arc<usvg::fontdb::Database>> = OnceLock::new();
    DB.get_or_init(|| {
        let mut db = usvg::fontdb::Database::new();
        db.load_font_data(FONT.to_vec());
        db.set_serif_family(style::FONT_FAMILY);
        db.set_sans_serif_family(style::FONT_FAMILY);
        db.set_monospace_family(style::FONT_FAMILY);
        db.set_cursive_family(style::FONT_FAMILY);
        db.set_fantasy_family(style::FONT_FAMILY);
        Arc::new(db)
    })
    .clone()
}

/// Validated formats: deduplicated, in [`PlotFormat`] order.
pub(crate) fn formats(fmts: &[PlotFormat]) -> Result<Vec<PlotFormat>> {
    if fmts.is_empty() {
        return Err(AwError::InvalidInput(
            "plot needs at least one output format".into(),
        ));
    }
    let mut f = fmts.to_vec();
    f.sort();
    f.dedup();
    Ok(f)
}

fn parse(svg: &str) -> Result<usvg::Tree> {
    let opts = usvg::Options {
        fontdb: fontdb(),
        font_family: style::FONT_FAMILY.into(),
        // Never read files: only data: URLs are resolved.
        resources_dir: None,
        image_href_resolver: usvg::ImageHrefResolver {
            resolve_data: usvg::ImageHrefResolver::default_data_resolver(),
            resolve_string: Box::new(|_, _| None),
        },
        ..usvg::Options::default()
    };
    usvg::Tree::from_str(svg, &opts).map_err(|e| AwError::Plot(format!("SVG parse: {e}")))
}

fn to_pdf(tree: &usvg::Tree) -> Result<Vec<u8>> {
    svg2pdf::to_pdf(
        tree,
        svg2pdf::ConversionOptions::default(),
        svg2pdf::PageOptions::default(),
    )
    .map_err(|e| AwError::Plot(format!("PDF: {e}")))
}

fn to_png(tree: &usvg::Tree) -> Result<Vec<u8>> {
    let size = tree.size().to_int_size().scale_by(PNG_SCALE);
    let size = size.ok_or_else(|| AwError::Plot("PNG: empty canvas".into()))?;
    let mut pm = resvg::tiny_skia::Pixmap::new(size.width(), size.height())
        .ok_or_else(|| AwError::Plot("PNG: canvas too large".into()))?;
    pm.fill(resvg::tiny_skia::Color::WHITE);
    resvg::render(
        tree,
        resvg::tiny_skia::Transform::from_scale(PNG_SCALE, PNG_SCALE),
        &mut pm.as_mut(),
    );
    pm.encode_png()
        .map_err(|e| AwError::Plot(format!("PNG: {e}")))
}

/// The files of plot `name` from its SVG text.
pub(crate) fn finish(name: &str, svg: String, fmts: &[PlotFormat]) -> Result<PlotSet> {
    let fmts = formats(fmts)?;
    let tree = if fmts.iter().any(|f| *f != PlotFormat::Svg) {
        Some(parse(&svg)?)
    } else {
        None
    };
    let mut files = Vec::with_capacity(fmts.len());
    for f in fmts {
        let bytes = match f {
            PlotFormat::Svg => svg.as_bytes().to_vec(),
            PlotFormat::Pdf => to_pdf(tree.as_ref().expect("parsed"))?,
            PlotFormat::Png => to_png(tree.as_ref().expect("parsed"))?,
        };
        files.push((format!("plots/{name}.{}", f.ext()), bytes));
    }
    Ok(PlotSet { files })
}

/// The "no data" plot `name`.
pub(crate) fn finish_no_data(name: &str, title: &str, fmts: &[PlotFormat]) -> Result<PlotSet> {
    formats(fmts)?;
    finish(name, svg::no_data(title), fmts)
}

fn charton_err(e: charton::error::ChartonError) -> AwError {
    AwError::Plot(format!("charton: {e}"))
}

/// Default chart size (SVG units).
pub(crate) const WIDTH: u32 = 720;
pub(crate) const HEIGHT: u32 = 440;

/// The shared charton theme: embedded font, Okabe–Ito categories, viridis
/// heatmaps.
pub(crate) fn theme(t: charton::theme::Theme) -> charton::theme::Theme {
    t.with_title_family(style::FONT_STACK)
        .with_label_family(style::FONT_STACK)
        .with_tick_label_family(style::FONT_STACK)
        .with_legend_label_family(style::FONT_STACK)
        .with_palette(style::OKABE_ITO)
        .with_color_map(ColorMap::Viridis)
}

/// Finish a charton chart: shared theme, size, title, then the files.
pub(crate) fn finish_chart(
    name: &str,
    chart: LayeredChart,
    title: &str,
    fmts: &[PlotFormat],
) -> Result<PlotSet> {
    formats(fmts)?;
    let svg = chart
        .with_size(WIDTH, HEIGHT)
        .configure_theme(theme)
        .with_title(clean_label(title))
        .to_svg()
        .map_err(charton_err)?;
    finish(name, svg, fmts)
}

/// A user-derived label (sequence id, method or block-set name, title) made
/// safe for every output: each control character (Unicode `Cc`: C0, DEL,
/// C1, e.g. NCBI's Ctrl-A id separator) and each XML 1.0 non-character
/// (U+FFFE, U+FFFF) becomes a space. XML special characters are kept;
/// charton and the direct-SVG writer escape them. Every plot passes its
/// labels and its title through this before drawing.
pub(crate) fn clean_label(s: &str) -> String {
    s.chars()
        .map(|c| {
            if c.is_control() || c == '\u{FFFE}' || c == '\u{FFFF}' {
                ' '
            } else {
                c
            }
        })
        .collect()
}

/// Finish a charton page of several panels: shared theme, size, title,
/// then the files. Each panel should carry [`theme`] too.
pub(crate) fn finish_composition(
    name: &str,
    page: Composition,
    title: &str,
    fmts: &[PlotFormat],
) -> Result<PlotSet> {
    formats(fmts)?;
    let svg = page
        .with_size(WIDTH, HEIGHT + 160)
        .configure_theme(theme)
        .with_title(clean_label(title))
        .to_svg()
        .map_err(charton_err)?;
    finish(name, svg, fmts)
}

/// `Result` adapter for charton calls.
pub(crate) trait ChartonResult<T> {
    fn plot(self) -> Result<T>;
}

impl<T> ChartonResult<T> for std::result::Result<T, charton::error::ChartonError> {
    fn plot(self) -> Result<T> {
        self.map_err(charton_err)
    }
}
