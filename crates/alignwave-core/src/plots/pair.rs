//! Pairwise plots, drawn by charton.

use charton::prelude::*;

use super::{
    clean_label, finish_chart, finish_composition, finish_no_data, formats, style, ChartonResult,
    PlotFormat, PlotSet,
};
use crate::align::AlignStats;
use crate::analysis::{Block, SupportRow};
use crate::Result;

/// Distinct, [`clean_label`]ed labels for `names`: a label already taken
/// gets the first free suffix ` (2)`, ` (3)`, ... in order, so categorical
/// axes never merge two inputs (even when a name already ends in ` (2)`).
pub(crate) fn unique_labels(names: &[String]) -> Vec<String> {
    let mut used: std::collections::BTreeSet<String> = Default::default();
    names
        .iter()
        .map(|n| {
            let n = clean_label(n);
            let mut cand = n.clone();
            let mut k = 1;
            while used.contains(&cand) {
                k += 1;
                cand = format!("{n} ({k})");
            }
            used.insert(cand.clone());
            cand
        })
        .collect()
}

/// A residue byte as an axis label: the character for printable ASCII,
/// `0xNN` otherwise.
fn residue_label(b: u8) -> String {
    if b.is_ascii_graphic() {
        (b as char).to_string()
    } else {
        format!("0x{b:02x}")
    }
}

/// Per-residue support profile of sequence `a`, in two panels sharing the
/// x axis (`a_pos`, 0-based). File `plots/residue_support.<ext>`.
///
/// - Top panel: `dp_score` and `local_support` as two lines (Okabe–Ito
///   colours, reported score units), and a point at `dp_score` for every
///   residue `in_strong_block`.
/// - Bottom panel: `gap_proximity` (the number of gap columns within
///   `window` columns of the residue's column) as a line on its own y axis,
///   unscaled: 0 to `2 * window` counts.
///
/// `rows` is [`crate::SupportReport::rows`]. Non-finite scores (residues
/// outside the aligned region or in gap columns) are left out of the top
/// panel, so a line joins the finite values on either side of a gap; the
/// bottom panel has every row (0 outside the aligned region). No finite
/// score at all (no rows, or an empty Local path whose rows are all NaN)
/// gives the "no data" plot.
pub fn residue_support_panel(
    rows: &[SupportRow],
    title: &str,
    fmts: &[PlotFormat],
) -> Result<PlotSet> {
    const NAME: &str = "residue_support";
    formats(fmts)?;
    let (mut x, mut y, mut series) = (Vec::new(), Vec::new(), Vec::new());
    for r in rows {
        for (name, v) in [("dp_score", r.dp_score), ("local_support", r.local_support)] {
            if v.is_finite() {
                x.push(r.a_pos as f64);
                y.push(v);
                series.push(name);
            }
        }
    }
    if x.is_empty() {
        return finish_no_data(NAME, title, fmts);
    }
    let ds = Dataset::new()
        .with_column("position", x)
        .plot()?
        .with_column("score", y)
        .plot()?
        .with_column("series", series)
        .plot()?;
    let lines = Chart::build(ds)
        .plot()?
        .mark_line()
        .plot()?
        .encode((alt::x("position"), alt::y("score"), alt::color("series")))
        .plot()?;
    let mut upper: LayeredChart = lines.into();
    let strong: Vec<&SupportRow> = rows
        .iter()
        .filter(|r| r.in_strong_block && r.dp_score.is_finite())
        .collect();
    if !strong.is_empty() {
        let ds = Dataset::new()
            .with_column(
                "position",
                strong.iter().map(|r| r.a_pos as f64).collect::<Vec<_>>(),
            )
            .plot()?
            .with_column(
                "score",
                strong.iter().map(|r| r.dp_score).collect::<Vec<_>>(),
            )
            .plot()?;
        let pts = Chart::build(ds)
            .plot()?
            .mark_point()
            .plot()?
            .configure_point(|p| p.with_color(style::OKABE_ITO[3]).with_size(2.5))
            .encode((alt::x("position"), alt::y("score")))
            .plot()?;
        upper = upper.and(pts);
    }
    let upper = upper
        .configure_theme(super::theme)
        .with_show_x_axis(false)
        .with_y_label("score (points = strong block)");
    let ds = Dataset::new()
        .with_column(
            "position",
            rows.iter().map(|r| r.a_pos as f64).collect::<Vec<_>>(),
        )
        .plot()?
        .with_column(
            "gap proximity",
            rows.iter()
                .map(|r| r.gap_proximity as f64)
                .collect::<Vec<_>>(),
        )
        .plot()?;
    let lower = Chart::build(ds)
        .plot()?
        .mark_line()
        .plot()?
        .configure_line(|l| l.with_color(style::OKABE_ITO[6]))
        .encode((alt::x("position"), alt::y("gap proximity")))
        .plot()?
        .configure_theme(super::theme)
        .with_x_label("position in a (0-based)")
        .with_y_label("gap proximity");
    let page = Composition::vconcat((upper, lower))
        .with_row_height(0, TrackSize::fill(2.0))
        .with_row_height(1, TrackSize::fill(1.0))
        .with_align(Align::Each)
        .with_row_spacing(8.0);
    finish_composition(NAME, page, title, fmts)
}

/// Conserved blocks of several alignments of the same pair, one row per
/// method: each block is a bar over its residues of `a`
/// (`a_start .. a_start + len`, 0-based). File
/// `plots/blocks_comparison.<ext>`.
///
/// `sets` is `(method name, blocks)` per alignment, e.g. the
/// [`crate::conserved_blocks`] of a Global, a Local and an Lcs result; rows
/// keep the order of `sets`, the first at the bottom (a repeated name gets
/// a ` (2)` suffix; names are cleaned of control characters). A set with
/// no blocks has no row. No blocks in any set (or no sets) gives the "no
/// data" plot.
pub fn blocks_comparison(
    sets: &[(&str, &[Block])],
    title: &str,
    fmts: &[PlotFormat],
) -> Result<PlotSet> {
    const NAME: &str = "blocks_comparison";
    formats(fmts)?;
    let names = unique_labels(&sets.iter().map(|s| s.0.to_string()).collect::<Vec<_>>());
    let (mut method, mut start, mut end) = (Vec::new(), Vec::new(), Vec::new());
    for (name, (_, blocks)) in names.iter().zip(sets) {
        for b in blocks.iter() {
            method.push(name.clone());
            start.push(b.a_start as f64);
            end.push((b.a_start + b.len) as f64);
        }
    }
    if method.is_empty() {
        return finish_no_data(NAME, title, fmts);
    }
    let ds = Dataset::new()
        .with_column("method", method)
        .plot()?
        .with_column("start", start)
        .plot()?
        .with_column("end", end)
        .plot()?;
    let chart = Chart::build(ds)
        .plot()?
        .mark_rule()
        .plot()?
        .configure_rule(|r| r.with_stroke_width(10.0))
        .encode((
            alt::x("method"),
            alt::y("start"),
            alt::y2("end"),
            alt::color("method"),
        ))
        .plot()?
        .coord_flip()
        .with_x_label("method")
        .with_y_label("position in a (0-based)");
    finish_chart(NAME, chart, title, fmts)
}

/// Identity, similarity and gap percentages of each alignment method, as
/// grouped bars. File `plots/method_comparison.<ext>`.
///
/// `rows` is the output of [`crate::compare_methods`]: `(mode, stats,
/// score)` per result. Each bar group is labelled `<mode>: <score>`; gap %
/// is `stats.gaps / stats.length * 100` (0 for an empty alignment). No rows
/// gives the "no data" plot.
pub fn method_comparison(
    rows: &[(String, AlignStats, f64)],
    title: &str,
    fmts: &[PlotFormat],
) -> Result<PlotSet> {
    const NAME: &str = "method_comparison";
    formats(fmts)?;
    if rows.is_empty() {
        return finish_no_data(NAME, title, fmts);
    }
    let labels = unique_labels(
        &rows
            .iter()
            .map(|(m, _, s)| format!("{m}: {}", super::svg::label(*s)))
            .collect::<Vec<_>>(),
    );
    let (mut method, mut metric, mut pct) = (Vec::new(), Vec::new(), Vec::new());
    for (label, (_, st, _)) in labels.iter().zip(rows) {
        let gap = if st.length == 0 {
            0.0
        } else {
            st.gaps as f64 / st.length as f64 * 100.0
        };
        for (name, v) in [
            ("identity %", st.identity_pct),
            ("similarity %", st.similarity_pct),
            ("gap %", gap),
        ] {
            method.push(label.clone());
            metric.push(name);
            pct.push(if v.is_finite() { v } else { 0.0 });
        }
    }
    let ds = Dataset::new()
        .with_column("method", method)
        .plot()?
        .with_column("metric", metric)
        .plot()?
        .with_column("percent", pct)
        .plot()?;
    let chart = Chart::build(ds)
        .plot()?
        .mark_bar()
        .plot()?
        .encode((alt::x("method"), alt::y("percent"), alt::color("metric")))
        .plot()?
        .with_x_label("method: score")
        .with_y_label("percent of alignment columns");
    finish_chart(NAME, chart, title, fmts)
}

/// Heatmap of aligned residue-pair counts: `a` residue across, `b` residue
/// down, colour = count (viridis). File `plots/substitution_heatmap.<ext>`.
///
/// `counts` is [`crate::substitution_counts`] (`(a_res, b_res, count)`).
/// Both axes list every residue that occurs on either side, sorted by
/// byte; pairs that never occur are drawn with count 0. Non-printable
/// bytes are labelled `0xNN`. No counts gives the "no data" plot.
pub fn substitution_heatmap(
    counts: &[(u8, u8, usize)],
    title: &str,
    fmts: &[PlotFormat],
) -> Result<PlotSet> {
    const NAME: &str = "substitution_heatmap";
    formats(fmts)?;
    if counts.is_empty() {
        return finish_no_data(NAME, title, fmts);
    }
    let mut res: Vec<u8> = counts.iter().flat_map(|c| [c.0, c.1]).collect();
    res.sort_unstable();
    res.dedup();
    let mut table = std::collections::BTreeMap::new();
    for &(a, b, n) in counts {
        *table.entry((a, b)).or_insert(0usize) += n;
    }
    let (mut xa, mut yb, mut v) = (Vec::new(), Vec::new(), Vec::new());
    for &a in &res {
        for &b in &res {
            xa.push(residue_label(a));
            yb.push(residue_label(b));
            v.push(*table.get(&(a, b)).unwrap_or(&0) as f64);
        }
    }
    let ds = Dataset::new()
        .with_column("a", xa)
        .plot()?
        .with_column("b", yb)
        .plot()?
        .with_column("count", v)
        .plot()?;
    let chart = Chart::build(ds)
        .plot()?
        .mark_rect()
        .plot()?
        .encode((alt::x("a"), alt::y("b"), alt::color("count")))
        .plot()?
        .with_x_label("residue in a")
        .with_y_label("residue in b");
    finish_chart(NAME, chart, title, fmts)
}
