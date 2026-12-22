//! MSA plots: identity heatmap, guide-tree dendrogram (direct SVG),
//! conservation track, gap-grid surface, builder comparison and the
//! refinement trace.

use charton::prelude::*;

use super::pair::unique_labels;
use super::svg::{colour_bar, heat_png, label, ticks, Anchor, Svg};
use super::{
    finish, finish_chart, finish_no_data, formats, style, ChartonResult, PlotFormat, PlotSet,
};
use crate::msa::{Builder, GapGrid, MsaResult};
use crate::{from_units, AwError, Result};

/// Above this many sequences [`identity_heatmap`] draws a raster image
/// instead of one charton cell per pair.
pub const IDENTITY_CELLS_MAX_SEQS: usize = 128;

/// The order of the sequences (taxon indices into `r.msa.ids`) on both axes
/// of [`identity_heatmap`]: the guide tree's leaves top to bottom as
/// [`dendrogram`] draws them (depth-first, left child first). Input order
/// `0..n` when the tree is empty or malformed, or its leaves are not
/// exactly the `n` ids once each.
pub fn identity_order(r: &MsaResult) -> Vec<usize> {
    let n = r.msa.ids.len();
    let input: Vec<usize> = (0..n).collect();
    if r.tree.nodes.is_empty() {
        return input;
    }
    let Ok((_, leaves)) = layout(r) else {
        return input;
    };
    let taxa: Vec<usize> = leaves
        .iter()
        .map(|&k| r.tree.nodes[k].leaf.expect("leaf"))
        .collect();
    let mut sorted = taxa.clone();
    sorted.sort_unstable();
    if sorted == input {
        taxa
    } else {
        input
    }
}

/// Percent identity of every pair of sequences of the final MSA
/// (`r.identity`, as 0–100 %, viridis over the range of the finite
/// values). File `plots/identity_heatmap.<ext>`.
///
/// Both axes list the sequences in guide-tree order ([`identity_order`]):
/// the first leaf of the dendrogram is the top row and the left column.
/// Ids are cleaned of control characters and repeated ids get a ` (2)`
/// suffix.
///
/// Up to [`IDENTITY_CELLS_MAX_SEQS`] (128) sequences with finite identities
/// it is a charton heatmap with every id as a tick label. Above 128
/// sequences, or when any identity is not finite, it is drawn as one
/// embedded raster image (one pixel per pair, nearest-neighbour sampled,
/// non-finite values in [`style::MISSING`]) with a colour bar, and the tick
/// labels are thinned to at most 40 per axis (every `ceil(n / 40)`-th
/// sequence).
///
/// No sequences gives the "no data" plot; a single sequence gives a
/// one-cell heatmap. `InvalidInput` unless `r.identity` is `n x n` for the
/// `n = r.msa.ids.len()` ids.
pub fn identity_heatmap(r: &MsaResult, title: &str, fmts: &[PlotFormat]) -> Result<PlotSet> {
    const NAME: &str = "identity_heatmap";
    formats(fmts)?;
    let n = r.msa.ids.len();
    if r.identity.len() != n || r.identity.iter().any(|row| row.len() != n) {
        return Err(AwError::InvalidInput(format!(
            "identity heatmap: identity matrix is not {n} x {n}"
        )));
    }
    if n == 0 {
        return finish_no_data(NAME, title, fmts);
    }
    let order = identity_order(r);
    let all = unique_labels(&r.msa.ids);
    let ids: Vec<String> = order.iter().map(|&t| all[t].clone()).collect();
    let finite = r.identity.iter().flatten().all(|v| v.is_finite());
    if n > IDENTITY_CELLS_MAX_SEQS || !finite {
        return identity_raster(r, &order, &ids, title, fmts);
    }
    // charton orders the categories of a rect mark by first appearance
    // (it ignores explicit domains) and draws the first y category at the
    // bottom: rows go out last leaf first, columns first leaf first.
    let (mut x, mut y, mut v) = (Vec::new(), Vec::new(), Vec::new());
    for (pi, &i) in order.iter().enumerate().rev() {
        for (pj, &j) in order.iter().enumerate() {
            x.push(ids[pj].clone());
            y.push(ids[pi].clone());
            v.push(r.identity[i][j] * 100.0);
        }
    }
    let ds = Dataset::new()
        .with_column("sequence", x)
        .plot()?
        .with_column("versus", y)
        .plot()?
        .with_column("identity %", v)
        .plot()?;
    let chart = Chart::build(ds)
        .plot()?
        .mark_rect()
        .plot()?
        .encode((
            alt::x("sequence"),
            alt::y("versus"),
            alt::color("identity %"),
        ))
        .plot()?
        .with_x_label("sequence (guide-tree order)")
        .with_y_label("sequence (guide-tree order)");
    finish_chart(NAME, chart, title, fmts)
}

/// The raster form of [`identity_heatmap`].
fn identity_raster(
    r: &MsaResult,
    order: &[usize],
    ids: &[String],
    title: &str,
    fmts: &[PlotFormat],
) -> Result<PlotSet> {
    let n = order.len();
    let vals: Vec<f32> = order
        .iter()
        .flat_map(|&i| {
            order
                .iter()
                .map(move |&j| (r.identity[i][j] * 100.0) as f32)
        })
        .collect();
    let (lo, hi) = vals
        .iter()
        .filter(|v| v.is_finite())
        .fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), &v| {
            (a.min(v), b.max(v))
        });
    let range = (lo <= hi).then_some((lo as f64, hi as f64));
    let png = heat_png(n, n, &vals, lo, hi)?;
    let step = n.div_ceil(40);
    let chars = ids
        .iter()
        .step_by(step)
        .map(|s| s.chars().count())
        .max()
        .unwrap_or(0)
        .min(32) as f64;
    let side = 560.0;
    let (left, top) = (40.0 + 6.5 * chars, 56.0);
    let width = left + side + 120.0;
    let height = top + side + 40.0 + 6.5 * chars;
    let short = |s: &String| -> String {
        if s.chars().count() > 32 {
            s.chars().take(31).chain(['…']).collect()
        } else {
            s.clone()
        }
    };
    let mut s = Svg::new(width, height);
    s.title(title);
    s.png(left, top, side, side, &png);
    s.rect(left, top, side, side, "none", Some(style::INK));
    let cell = side / n as f64;
    for k in (0..n).step_by(step) {
        let c = (k as f64 + 0.5) * cell;
        s.line(left - 4.0, top + c, left, top + c, style::INK, 1.0);
        s.text(
            left - 6.0,
            top + c + 3.5,
            &short(&ids[k]),
            10.0,
            Anchor::End,
            0.0,
        );
        let (x, y) = (left + c, top + side);
        s.line(x, y, x, y + 4.0, style::INK, 1.0);
        s.text(x + 3.5, y + 8.0, &short(&ids[k]), 10.0, Anchor::End, -90.0);
    }
    colour_bar(&mut s, left + side + 24.0, top, side, range, "identity %");
    finish("identity_heatmap", s.finish(), fmts)
}

/// One node of the laid-out tree.
struct Laid {
    /// Distance from the root.
    x: f64,
    /// Leaf row (leaves) or the mean of the children's rows.
    y: f64,
}

/// Lay out `r.tree` from its root: depth-first, left child first, leaves
/// on consecutive rows. Returns per-node layout (`None` for unreachable
/// nodes) and the leaves in drawing order.
fn layout(r: &MsaResult) -> Result<(Vec<Option<Laid>>, Vec<usize>)> {
    let nodes = &r.tree.nodes;
    let bad = |m: String| Err(AwError::InvalidInput(format!("dendrogram: {m}")));
    let root = nodes.len() - 1;
    let mut lay: Vec<Option<Laid>> = (0..nodes.len()).map(|_| None).collect();
    let mut visited = vec![false; nodes.len()];
    let mut leaves = Vec::new();
    // Pre-order pass for x (and validation), post-order pass for y.
    enum Step {
        Enter(usize, f64),
        Exit(usize),
    }
    let mut stack = vec![Step::Enter(root, 0.0)];
    while let Some(step) = stack.pop() {
        match step {
            Step::Enter(k, x) => {
                if visited[k] {
                    return bad(format!("node {k} is reached twice (cycle or shared child)"));
                }
                visited[k] = true;
                let node = &nodes[k];
                match (node.children, node.leaf) {
                    (Some((a, b)), _) => {
                        for c in [a, b] {
                            if c >= nodes.len() {
                                return bad(format!("node {k} has child {c} of {}", nodes.len()));
                            }
                            let len = nodes[c].branch_len;
                            if !len.is_finite() {
                                return bad(format!("node {c} has branch length {len}"));
                            }
                        }
                        lay[k] = Some(Laid { x, y: 0.0 });
                        stack.push(Step::Exit(k));
                        stack.push(Step::Enter(b, x + nodes[b].branch_len.max(0.0)));
                        stack.push(Step::Enter(a, x + nodes[a].branch_len.max(0.0)));
                    }
                    (None, Some(t)) => {
                        if t >= r.msa.ids.len() {
                            return bad(format!(
                                "leaf {k} is taxon {t} of {} ids",
                                r.msa.ids.len()
                            ));
                        }
                        lay[k] = Some(Laid {
                            x,
                            y: leaves.len() as f64,
                        });
                        leaves.push(k);
                    }
                    (None, None) => return bad(format!("node {k} is neither leaf nor internal")),
                }
            }
            Step::Exit(k) => {
                let (a, b) = nodes[k].children.expect("internal node");
                let ya = lay[a].as_ref().expect("child laid out").y;
                let yb = lay[b].as_ref().expect("child laid out").y;
                lay[k].as_mut().expect("entered").y = (ya + yb) / 2.0;
            }
        }
    }
    Ok((lay, leaves))
}

/// The guide tree as a rectangular dendrogram: root on the left, leaves on
/// the right labelled with their ids, horizontal distance = branch length
/// (axis below). Drawn as direct SVG (charton has no tree layout). File
/// `plots/dendrogram.<ext>`.
///
/// `r.tree` and `r.msa.ids` are used. Leaves are drawn top to bottom in
/// depth-first order (left child first). Negative branch lengths are drawn
/// as 0. The root is the last node ([`crate::Tree::root`]); nodes it does
/// not reach are not drawn. A tree with no nodes gives the "no data" plot; a single leaf is
/// drawn as one labelled leaf. `InvalidInput` for a malformed tree: a child
/// index out of range, a node reached twice (a cycle or shared child), a
/// node that is neither leaf nor internal, a leaf taxon without an id, or a
/// non-finite branch length.
pub fn dendrogram(r: &MsaResult, title: &str, fmts: &[PlotFormat]) -> Result<PlotSet> {
    const NAME: &str = "dendrogram";
    formats(fmts)?;
    if r.tree.nodes.is_empty() {
        return finish_no_data(NAME, title, fmts);
    }
    let (lay, leaves) = layout(r)?;
    let depth = lay.iter().flatten().map(|l| l.x).fold(0.0, f64::max);
    let span = if depth > 0.0 { depth } else { 1.0 };
    let label_chars = leaves
        .iter()
        .map(|&k| {
            r.msa.ids[r.tree.nodes[k].leaf.expect("leaf")]
                .chars()
                .count()
        })
        .max()
        .unwrap_or(0)
        .min(48);
    let (left, top, row_h) = (40.0, 56.0, 22.0);
    let tw = 480.0;
    let width = left + tw + 16.0 + 7.0 * label_chars as f64 + 24.0;
    let th = row_h * (leaves.len().max(1) - 1) as f64;
    let height = top + th + 80.0;
    let px = |x: f64| left + x / span * tw;
    let py = |y: f64| top + y * row_h;

    let mut s = Svg::new(width.max(560.0), height);
    s.title(title);
    let ink = style::INK;
    for (k, node) in r.tree.nodes.iter().enumerate() {
        let Some(l) = &lay[k] else { continue };
        if let Some((a, b)) = node.children {
            let (la, lb) = (
                lay[a].as_ref().expect("laid"),
                lay[b].as_ref().expect("laid"),
            );
            s.line(px(l.x), py(la.y), px(l.x), py(lb.y), ink, 1.5);
            for c in [la, lb] {
                s.line(px(l.x), py(c.y), px(c.x), py(c.y), ink, 1.5);
            }
        }
    }
    if leaves.len() == 1 {
        // A lone leaf: a short stub from the root.
        s.line(left - 12.0, py(0.0), px(0.0), py(0.0), ink, 1.5);
    }
    for &k in &leaves {
        let l = lay[k].as_ref().expect("laid");
        let id = &r.msa.ids[r.tree.nodes[k].leaf.expect("leaf")];
        let shown: String = if id.chars().count() > 48 {
            id.chars().take(47).chain(['…']).collect()
        } else {
            id.clone()
        };
        s.text(
            px(l.x) + 6.0,
            py(l.y) + 4.0,
            &shown,
            12.0,
            Anchor::Start,
            0.0,
        );
    }
    // Branch-length axis.
    let ay = top + th + 24.0;
    s.line(left, ay, left + tw, ay, ink, 1.0);
    for t in ticks(0.0, span, 5) {
        s.line(px(t), ay, px(t), ay + 5.0, ink, 1.0);
        s.text(px(t), ay + 18.0, &label(t), 11.0, Anchor::Middle, 0.0);
    }
    s.text(
        left + tw / 2.0,
        ay + 40.0,
        "branch length (distance from root)",
        12.0,
        Anchor::Middle,
        0.0,
    );
    finish(NAME, s.finish(), fmts)
}

/// Per-column identity and gap fractions of the MSA as two lines against
/// the column number (1-based). File `plots/conservation.<ext>`.
///
/// `conservation` is [`MsaResult::conservation`] (`(identity, gap)` per
/// column). Non-finite values are left out. No columns gives the "no
/// data" plot.
pub fn conservation_track(
    conservation: &[(f64, f64)],
    title: &str,
    fmts: &[PlotFormat],
) -> Result<PlotSet> {
    const NAME: &str = "conservation";
    formats(fmts)?;
    let (mut x, mut y, mut series) = (Vec::new(), Vec::new(), Vec::new());
    for (k, &(id, gap)) in conservation.iter().enumerate() {
        for (name, v) in [("identity", id), ("gap", gap)] {
            if v.is_finite() {
                x.push((k + 1) as f64);
                y.push(v);
                series.push(name);
            }
        }
    }
    if x.is_empty() {
        return finish_no_data(NAME, title, fmts);
    }
    let ds = Dataset::new()
        .with_column("column", x)
        .plot()?
        .with_column("fraction", y)
        .plot()?
        .with_column("series", series)
        .plot()?;
    let chart = Chart::build(ds)
        .plot()?
        .mark_line()
        .plot()?
        .encode((alt::x("column"), alt::y("fraction"), alt::color("series")))
        .plot()?
        .with_y_domain(0.0, 1.0)
        .with_x_label("alignment column")
        .with_y_label("fraction of sequences");
    finish_chart(NAME, chart, title, fmts)
}

/// The gap-penalty grid search as a surface seen from above: a heatmap of
/// the selection score [`GapGrid::sp_ref`] (SP under the reference gap
/// model, reported units) over gap extend (across) and gap open (down),
/// both ascending. File `plots/gap_grid.<ext>`. [`msa_plots`] names the
/// reference model in the title.
///
/// Points the search skipped (`i64::MIN`) are drawn in charton's
/// missing-value grey (`#808080`). charton has no 3D
/// surface, hence the heatmap. An empty grid, or one whose points were all
/// skipped, gives the "no data" plot; `MsaResult::grid == None` has no
/// grid to pass ([`msa_plots`] then leaves this plot out). `InvalidInput`
/// unless `grid.sp_ref` is `open.len() x extend.len()`.
pub fn gap_grid_surface(grid: &GapGrid, title: &str, fmts: &[PlotFormat]) -> Result<PlotSet> {
    const NAME: &str = "gap_grid";
    formats(fmts)?;
    let sp = &grid.sp_ref;
    if sp.len() != grid.open.len() || sp.iter().any(|r| r.len() != grid.extend.len()) {
        return Err(AwError::InvalidInput(format!(
            "gap grid: sp_ref is not {} x {}",
            grid.open.len(),
            grid.extend.len()
        )));
    }
    let ol = unique_labels(&grid.open.iter().map(|&v| label(v)).collect::<Vec<_>>());
    let el = unique_labels(&grid.extend.iter().map(|&v| label(v)).collect::<Vec<_>>());
    // Every grid point is a cell, so charton's first-appearance category
    // order is ascending on both axes; a skipped point has no value and is
    // drawn in charton's missing-value grey.
    let (mut x, mut y, mut v) = (Vec::new(), Vec::new(), Vec::new());
    for (o, row) in sp.iter().enumerate() {
        for (e, &sp) in row.iter().enumerate() {
            x.push(el[e].clone());
            y.push(ol[o].clone());
            v.push((sp != i64::MIN).then(|| from_units(sp)));
        }
    }
    if v.iter().all(Option::is_none) {
        return finish_no_data(NAME, title, fmts);
    }
    let ds = Dataset::new()
        .with_column("extend", x)
        .plot()?
        .with_column("open", y)
        .plot()?
        .with_column("SP score (ref gaps)", v)
        .plot()?;
    let chart = Chart::build(ds)
        .plot()?
        .mark_rect()
        .plot()?
        .encode((
            alt::x("extend"),
            alt::y("open"),
            alt::color("SP score (ref gaps)"),
        ))
        .plot()?
        .with_x_label("gap extend")
        .with_y_label("gap open");
    finish_chart(NAME, chart, title, fmts)
}

/// SP score (reported units) of each MSA builder as bars; the chosen one is
/// labelled `(chosen)`. File `plots/builder_comparison.<ext>`.
///
/// `scores` is [`MsaResult::builder_scores`], `chosen` is
/// [`MsaResult::chosen`]. No scores gives the "no data" plot.
pub fn builder_comparison(
    scores: &[(Builder, i64)],
    chosen: Builder,
    title: &str,
    fmts: &[PlotFormat],
) -> Result<PlotSet> {
    const NAME: &str = "builder_comparison";
    formats(fmts)?;
    if scores.is_empty() {
        return finish_no_data(NAME, title, fmts);
    }
    let names = unique_labels(
        &scores
            .iter()
            .map(|(b, _)| {
                if *b == chosen {
                    format!("{} (chosen)", b.name())
                } else {
                    b.name().to_string()
                }
            })
            .collect::<Vec<_>>(),
    );
    let sp: Vec<f64> = scores.iter().map(|&(_, s)| from_units(s)).collect();
    let ds = Dataset::new()
        .with_column("builder", names.clone())
        .plot()?
        .with_column("SP score", sp)
        .plot()?;
    let chart = Chart::build(ds)
        .plot()?
        .mark_bar()
        .plot()?
        .encode((alt::x("builder"), alt::y("SP score"), alt::color("builder")))
        .plot()?
        .with_x_label("builder")
        .with_y_label("SP score");
    finish_chart(NAME, chart, title, fmts)
}

/// Best SP score (reported units) after each refinement round, as a line
/// with points. File `plots/refine_trace.<ext>`.
///
/// `trace` is [`MsaResult::refine_trace`] (round 1 first). An empty trace
/// (no refinement rounds) gives the "no data" plot.
pub fn refine_trace(trace: &[i64], title: &str, fmts: &[PlotFormat]) -> Result<PlotSet> {
    const NAME: &str = "refine_trace";
    formats(fmts)?;
    if trace.is_empty() {
        return finish_no_data(NAME, title, fmts);
    }
    let round: Vec<f64> = (1..=trace.len()).map(|k| k as f64).collect();
    let sp: Vec<f64> = trace.iter().map(|&s| from_units(s)).collect();
    let ds = Dataset::new()
        .with_column("round", round)
        .plot()?
        .with_column("SP score", sp)
        .plot()?;
    let line = Chart::build(ds.clone())
        .plot()?
        .mark_line()
        .plot()?
        .configure_line(|l| l.with_color(style::OKABE_ITO[5]))
        .encode((alt::x("round"), alt::y("SP score")))
        .plot()?;
    let pts = Chart::build(ds)
        .plot()?
        .mark_point()
        .plot()?
        .configure_point(|p| p.with_color(style::OKABE_ITO[5]).with_size(4.0))
        .encode((alt::x("round"), alt::y("SP score")))
        .plot()?;
    // Integer ticks only: rounds are whole numbers.
    let xt: Vec<(f64, String)> = ticks(1.0, trace.len() as f64, 6)
        .into_iter()
        .filter(|t| t.fract() == 0.0)
        .map(|t| (t, label(t)))
        .collect();
    let xt = if xt.is_empty() {
        vec![(1.0, "1".to_string())]
    } else {
        xt
    };
    let chart = line
        .and(pts)
        .with_x_ticks(xt)
        .with_x_label("refinement round")
        .with_y_label("best SP score");
    finish_chart(NAME, chart, title, fmts)
}

/// Every MSA plot of `r`, in this order: [`identity_heatmap`],
/// [`dendrogram`], [`conservation_track`], [`gap_grid_surface`] (only when
/// `r.grid` is `Some`), [`builder_comparison`], [`refine_trace`], each with
/// a fixed title.
pub fn msa_plots(r: &MsaResult, fmts: &[PlotFormat]) -> Result<PlotSet> {
    formats(fmts)?;
    let mut set = identity_heatmap(r, "Percent identity", fmts)?;
    set.extend(dendrogram(r, "Guide tree", fmts)?);
    set.extend(conservation_track(
        &r.conservation,
        "Column conservation",
        fmts,
    )?);
    if let Some(g) = &r.grid {
        let title = format!(
            "Gap-penalty grid search (SP under reference gaps {} / {})",
            from_units(g.ref_gaps.open as i64),
            from_units(g.ref_gaps.extend as i64)
        );
        set.extend(gap_grid_surface(g, &title, fmts)?);
    }
    set.extend(builder_comparison(
        &r.builder_scores,
        r.chosen,
        "MSA builders",
        fmts,
    )?);
    set.extend(refine_trace(&r.refine_trace, "Refinement", fmts)?);
    Ok(set)
}
