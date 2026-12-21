//! MSA plots: identity heatmap, guide-tree dendrogram (direct SVG),
//! conservation track, gap-grid surface, builder comparison and the
//! refinement trace.

use charton::prelude::*;
use charton::scale::ScaleDomain;

use super::pair::unique_labels;
use super::svg::{label, ticks, Anchor, Svg};
use super::{
    finish, finish_chart, finish_no_data, formats, style, ChartonResult, PlotFormat, PlotSet,
};
use crate::msa::{Builder, GapGrid, MsaResult};
use crate::{from_units, AwError, Result};

/// Percent identity of every pair of sequences of the final MSA
/// (`r.identity`, as 0–100 %), ids on both axes in input order. File
/// `plots/identity_heatmap.<ext>`.
///
/// Repeated ids get a ` (2)` suffix. No sequences gives the "no data"
/// plot; a single sequence gives a one-cell heatmap. `InvalidInput` unless
/// `r.identity` is `n x n` for the `n = r.msa.ids.len()` ids.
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
    let ids = unique_labels(&r.msa.ids);
    let (mut x, mut y, mut v) = (Vec::new(), Vec::new(), Vec::new());
    for (i, row) in r.identity.iter().enumerate() {
        for (j, &val) in row.iter().enumerate() {
            x.push(ids[j].clone());
            y.push(ids[i].clone());
            v.push(if val.is_finite() { val * 100.0 } else { 0.0 });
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
            alt::x("sequence").with_domain(ScaleDomain::Discrete(ids.clone())),
            alt::y("versus").with_domain(ScaleDomain::Discrete(ids)),
            alt::color("identity %"),
        ))
        .plot()?
        .with_x_label("sequence")
        .with_y_label("sequence");
    finish_chart(NAME, chart, title, fmts)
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
/// SP score (reported units) over gap extend (across) and gap open (down),
/// both ascending. File `plots/gap_grid.<ext>`.
///
/// Points the search skipped (`i64::MIN`) are left blank. charton has no 3D
/// surface, hence the heatmap. An empty grid, or one whose points were all
/// skipped, gives the "no data" plot; `MsaResult::grid == None` has no
/// grid to pass ([`msa_plots`] then leaves this plot out). `InvalidInput`
/// unless `grid.sp` is `open.len() x extend.len()`.
pub fn gap_grid_surface(grid: &GapGrid, title: &str, fmts: &[PlotFormat]) -> Result<PlotSet> {
    const NAME: &str = "gap_grid";
    formats(fmts)?;
    if grid.sp.len() != grid.open.len() || grid.sp.iter().any(|r| r.len() != grid.extend.len()) {
        return Err(AwError::InvalidInput(format!(
            "gap grid: sp is not {} x {}",
            grid.open.len(),
            grid.extend.len()
        )));
    }
    let ol = unique_labels(&grid.open.iter().map(|&v| label(v)).collect::<Vec<_>>());
    let el = unique_labels(&grid.extend.iter().map(|&v| label(v)).collect::<Vec<_>>());
    let (mut x, mut y, mut v) = (Vec::new(), Vec::new(), Vec::new());
    for (o, row) in grid.sp.iter().enumerate() {
        for (e, &sp) in row.iter().enumerate() {
            if sp != i64::MIN {
                x.push(el[e].clone());
                y.push(ol[o].clone());
                v.push(from_units(sp));
            }
        }
    }
    if v.is_empty() {
        return finish_no_data(NAME, title, fmts);
    }
    let ds = Dataset::new()
        .with_column("extend", x)
        .plot()?
        .with_column("open", y)
        .plot()?
        .with_column("SP score", v)
        .plot()?;
    let chart = Chart::build(ds)
        .plot()?
        .mark_rect()
        .plot()?
        .encode((
            alt::x("extend").with_domain(ScaleDomain::Discrete(el)),
            alt::y("open").with_domain(ScaleDomain::Discrete(ol)),
            alt::color("SP score"),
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
        .encode((
            alt::x("builder").with_domain(ScaleDomain::Discrete(names)),
            alt::y("SP score"),
            alt::color("builder"),
        ))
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
        set.extend(gap_grid_surface(g, "Gap-penalty grid search", fmts)?);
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
