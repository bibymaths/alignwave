//! The DP heatmap: the per-tile LOD summaries assembled into one mosaic,
//! max-pooled to at most [`HEATMAP_MAX_BINS`] squared bins, with the
//! alignment path on top.

use super::style;
use super::svg::{colour_bar, heat_png, label, ticks, Anchor, Svg};
use super::{finish, finish_no_data, formats, PlotFormat, PlotSet};
use crate::align::{Seed, WindowRun};
use crate::dp::types::LOD_MAX;
use crate::dp::{CheckpointStore, Mode, Op, Path, TileGrid, TileMask, NEG_INF};
use crate::{AwError, Result, SCALE};

/// Side cap of the heatmap raster: [`dp_heatmap`] max-pools a larger
/// [`LodMosaic`] to at most `512 x 512` bins.
pub const HEATMAP_MAX_BINS: usize = 512;

/// The LOD summaries of every tile of a DP, assembled into one grid.
///
/// - `values`: row-major `rows x cols`, the maximum H of each bin in
///   reported units (internal / [`SCALE`]); `NaN` marks a bin with no data.
/// - `row_start[r]`: the first DP row (1-based, as in [`TileGrid`]) that
///   mosaic row `r` covers; it covers rows up to `row_start[r + 1] - 1`
///   (the last one up to `m`). Strictly increasing, `row_start[0] == 1`.
///   `col_start` is the same for columns, up to `n`.
/// - `m`, `n`: the DP's sequence lengths.
///
/// Bins have different sizes in general: a full tile of side `t` has
/// `min(LOD_MAX, t)` bins per side, an edge tile of `h < t` rows
/// `min(LOD_MAX, h)` (see [`lod_mosaic`]).
#[derive(Debug, Clone, PartialEq)]
pub struct LodMosaic {
    pub rows: usize,
    pub cols: usize,
    pub values: Vec<f32>,
    pub row_start: Vec<usize>,
    pub col_start: Vec<usize>,
    pub m: usize,
    pub n: usize,
}

impl LodMosaic {
    /// A mosaic with one DP cell per bin (`m = rows`, `n = cols`).
    /// `InvalidInput` unless `values.len() == rows * cols`.
    pub fn uniform(rows: usize, cols: usize, values: Vec<f32>) -> Result<LodMosaic> {
        let mo = LodMosaic {
            rows,
            cols,
            values,
            row_start: (1..=rows).collect(),
            col_start: (1..=cols).collect(),
            m: rows,
            n: cols,
        };
        mo.validate()?;
        Ok(mo)
    }

    /// `InvalidInput` unless the fields are consistent (see the type docs).
    pub fn validate(&self) -> Result<()> {
        let bad = |m: String| Err(AwError::InvalidInput(format!("LOD mosaic: {m}")));
        if self.rows.checked_mul(self.cols) != Some(self.values.len()) {
            return bad(format!(
                "{} values for {} x {} bins",
                self.values.len(),
                self.rows,
                self.cols
            ));
        }
        for (name, starts, len, bins) in [
            ("row", &self.row_start, self.m, self.rows),
            ("col", &self.col_start, self.n, self.cols),
        ] {
            if starts.len() != bins {
                return bad(format!("{} {name} starts for {bins} bins", starts.len()));
            }
            if bins > 0 && starts[0] != 1 {
                return bad(format!("first {name} bin starts at {}", starts[0]));
            }
            if starts.windows(2).any(|w| w[0] >= w[1]) {
                return bad(format!("{name} starts are not strictly increasing"));
            }
            if starts.last().is_some_and(|&s| s > len) {
                return bad(format!("{name} bins go past {len}"));
            }
            if bins == 0 && len > 0 {
                return bad(format!("no {name} bins for length {len}"));
            }
        }
        Ok(())
    }

    /// Position of DP lattice row `i` (0..=m) in mosaic rows (0..=rows):
    /// the bottom edge of cell `i`, linearly inside its bin.
    fn row_pos(&self, i: usize) -> f64 {
        pos(&self.row_start, self.m, i)
    }

    fn col_pos(&self, j: usize) -> f64 {
        pos(&self.col_start, self.n, j)
    }
}

fn pos(starts: &[usize], len: usize, i: usize) -> f64 {
    if i == 0 || starts.is_empty() {
        return 0.0;
    }
    let b = starts.partition_point(|&s| s <= i) - 1;
    let end = starts.get(b + 1).copied().unwrap_or(len + 1);
    b as f64 + (i + 1 - starts[b]) as f64 / (end - starts[b]) as f64
}

/// First local index of each of the `g = min(LOD_MAX, len)` bins of a tile
/// side of `len` cells: local `x` goes to bin `x * g / len`
/// ([`crate::TileResult::lod`]), so bin `b` starts at `ceil(b * len / g)`.
fn bin_starts(len: usize) -> Vec<usize> {
    let g = len.min(LOD_MAX);
    (0..g).map(|b| (b * len).div_ceil(g)).collect()
}

/// Assemble the LOD summaries of every tile of `grid` from `store`.
///
/// Tile `(ti, tj)` of `h x w` cells stores a row-major
/// `min(LOD_MAX, h) x min(LOD_MAX, w)` grid of max H ([`crate::TileResult`]),
/// local row `r` in bin `r * gh / h`. The mosaic stacks these grids in tile
/// order: `rows` is the sum of `min(LOD_MAX, h)` over the tile rows, `cols`
/// the same over the tile columns, and `row_start` / `col_start` record the
/// first DP row / column of each bin. Values are converted to reported
/// units; a value at or below `NEG_INF / 2` (no finite H) becomes `NaN`.
///
/// `mask` is the run's [`TileMask`] for a masked (banded) run, `None` for
/// a full run. Tiles the mask skipped are never read from `store`; their
/// bins are `NaN` (no data).
///
/// Anchored pairwise runs ([`crate::PairwiseResult::windows`]) have one
/// tile grid per window and no single grid over the whole DP: see
/// [`stitched_mosaic`].
///
/// A grid with `m == 0` or `n == 0` gives an empty mosaic. Errors:
/// `InvalidInput` for `tile == 0` or a mask that does not fit `grid`; a
/// store error for a tile that should be there (never stored, unreadable)
/// is returned as is; a stored LOD of the wrong length is
/// [`AwError::Store`].
pub fn lod_mosaic(
    store: &dyn CheckpointStore,
    grid: TileGrid,
    mask: Option<&TileMask>,
) -> Result<LodMosaic> {
    if grid.tile == 0 {
        return Err(AwError::InvalidInput("LOD mosaic: tile size 0".into()));
    }
    let (tr, tc) = if grid.m == 0 || grid.n == 0 {
        (0, 0)
    } else {
        (grid.tiles_r(), grid.tiles_c())
    };
    if let Some(mk) = mask {
        if (tr, tc) != (0, 0) && !mk.fits(grid) {
            return Err(AwError::InvalidInput(format!(
                "LOD mosaic: mask is {:?} tiles, grid is {tr} x {tc}",
                mk.shape()
            )));
        }
    }
    let side = |count: usize, len: usize| {
        let mut starts = Vec::new();
        let mut offs = Vec::with_capacity(count);
        for t in 0..count {
            let c0 = 1 + t * grid.tile;
            let h = (c0 + grid.tile).min(len + 1) - c0;
            offs.push(starts.len());
            starts.extend(bin_starts(h).into_iter().map(|s| c0 + s));
        }
        (starts, offs)
    };
    let (row_start, row_off) = side(tr, grid.m);
    let (col_start, col_off) = side(tc, grid.n);
    let (rows, cols) = (row_start.len(), col_start.len());
    let mut values = vec![f32::NAN; rows * cols];
    for ti in 0..tr {
        for tj in 0..tc {
            if mask.is_some_and(|mk| !mk.computed(ti, tj)) {
                continue; // skipped: its bins stay NaN
            }
            let t = grid.coords(ti, tj);
            let (gh, gw) = (t.height().min(LOD_MAX), t.width().min(LOD_MAX));
            let lod = store.lod(ti, tj)?;
            if lod.len() != gh * gw {
                return Err(AwError::Store(format!(
                    "tile ({ti},{tj}): LOD has {} values, expected {gh} x {gw}",
                    lod.len()
                )));
            }
            for r in 0..gh {
                let row = &mut values[(row_off[ti] + r) * cols + col_off[tj]..][..gw];
                for (dst, &v) in row.iter_mut().zip(&lod[r * gw..(r + 1) * gw]) {
                    *dst = if v <= NEG_INF / 2 {
                        f32::NAN
                    } else {
                        v as f32 / SCALE as f32
                    };
                }
            }
        }
    }
    Ok(LodMosaic {
        rows,
        cols,
        values,
        row_start,
        col_start,
        m: grid.m,
        n: grid.n,
    })
}

/// One mosaic over the whole `m x n` DP of an anchored pairwise result,
/// stitched from its windows' LOD summaries in global `(i, j)`
/// coordinates.
///
/// `windows` are [`crate::PairwiseResult::windows`] and `stores[k]` the
/// checkpoint store of `windows[k]` (`None` when it was not kept). The
/// mosaic has uniform global bins, `min(m, `[`HEATMAP_MAX_BINS`]`)` rows by
/// `min(n, HEATMAP_MAX_BINS)` columns: bin `p` covers DP rows
/// `ceil(p · m / R) + 1 ..= ceil((p + 1) · m / R)` (columns likewise), so a
/// stitched mosaic is never larger than the heatmap raster and
/// [`dp_heatmap`]'s max-pool passes it through. Each window's
/// [`lod_mosaic`] bin (window rows `r0..=r1` are global rows
/// `a_range.0 + r0 ..= a_range.0 + r1`) is max-pooled into every global
/// bin it overlaps. A bin that overlaps no window with a store (anchor
/// runs, pure-gap stretches, the regions off the path) is `NaN`.
///
/// Scale: each window is its own DP, started from `(0, 0)` of the window,
/// so its values are that window's H scores, not the global DP's; windows
/// are not offset by the score of the path before them. Colours compare
/// cells within a window, not across windows (the heatmap legend says
/// so).
///
/// Errors: `InvalidInput` when `stores.len() != windows.len()` or a window
/// does not fit `m x n` (or its grid does not match its ranges); store
/// errors from [`lod_mosaic`] unchanged.
pub fn stitched_mosaic(
    m: usize,
    n: usize,
    windows: &[WindowRun],
    stores: &[Option<&dyn CheckpointStore>],
) -> Result<LodMosaic> {
    if stores.len() != windows.len() {
        return Err(AwError::InvalidInput(format!(
            "stitched mosaic: {} stores for {} windows",
            stores.len(),
            windows.len()
        )));
    }
    for w in windows {
        let fits = w.a_range.0 <= w.a_range.1
            && w.a_range.1 <= m
            && w.b_range.0 <= w.b_range.1
            && w.b_range.1 <= n
            && (w.grid.m, w.grid.n) == (w.a_range.1 - w.a_range.0, w.b_range.1 - w.b_range.0);
        if !fits {
            return Err(AwError::InvalidInput(format!(
                "stitched mosaic: window {} ({:?} x {:?}, grid {} x {}) does not fit {m} x {n}",
                w.run_id, w.a_range, w.b_range, w.grid.m, w.grid.n
            )));
        }
    }
    let starts = |len: usize| -> Vec<usize> {
        let bins = len.min(HEATMAP_MAX_BINS);
        (0..bins).map(|p| (p * len).div_ceil(bins) + 1).collect()
    };
    let (row_start, col_start) = (starts(m), starts(n));
    let (rows, cols) = (row_start.len(), col_start.len());
    let mut values = vec![f32::NAN; rows * cols];
    // The global bin holding DP row (or column) `i >= 1`.
    let bin = |st: &[usize], i: usize| st.partition_point(|&s| s <= i) - 1;
    let last = |st: &[usize], k: usize, len: usize| st.get(k + 1).map_or(len, |&s| s - 1);
    for (w, st) in windows.iter().zip(stores) {
        let Some(st) = st else { continue };
        let wm = lod_mosaic(*st, w.grid, None)?;
        for r in 0..wm.rows {
            let (r0, r1) = (wm.row_start[r], last(&wm.row_start, r, wm.m));
            let (p0, p1) = (
                bin(&row_start, w.a_range.0 + r0),
                bin(&row_start, w.a_range.0 + r1),
            );
            for c in 0..wm.cols {
                let v = wm.values[r * wm.cols + c];
                if v.is_nan() {
                    continue;
                }
                let (c0, c1) = (wm.col_start[c], last(&wm.col_start, c, wm.n));
                let (q0, q1) = (
                    bin(&col_start, w.b_range.0 + c0),
                    bin(&col_start, w.b_range.0 + c1),
                );
                for p in p0..=p1 {
                    for d in &mut values[p * cols + q0..=p * cols + q1] {
                        // NaN-ignoring max.
                        *d = d.max(v);
                    }
                }
            }
        }
    }
    Ok(LodMosaic {
        rows,
        cols,
        values,
        row_start,
        col_start,
        m,
        n,
    })
}

/// The anchors of an anchored Global or Lcs result: the maximal runs of
/// [`Op::Diag`] in `path` that lie outside every window of `windows`
/// (a window covers lattice `a_range.0 ..= a_range.1` x `b_range.0 ..=
/// b_range.1`; an op is inside when both its end points are), as [`Seed`]s
/// `(qpos, tpos, len)` in global residue coordinates. Anchored alignment
/// joins the windows with the chain's anchors as fixed Diag runs, so these
/// are those anchors (two anchors with only an empty window between them
/// come out as one run). A full DP (`windows` empty) gives the whole path's
/// Diag runs; an anchored Local result's path lies inside its one window
/// and has none.
pub fn anchor_segments(path: &Path, windows: &[WindowRun]) -> Vec<Seed> {
    // Windows' a-ranges are disjoint; sweep them in row order with the
    // (monotone) path.
    let mut ws: Vec<&WindowRun> = windows.iter().collect();
    ws.sort_by_key(|w| w.a_range);
    let mut k = 0;
    let mut inside = |i: usize, j: usize| {
        while k < ws.len() && ws[k].a_range.1 <= i {
            k += 1;
        }
        ws.get(k).is_some_and(|w| {
            w.a_range.0 <= i && i < w.a_range.1 && w.b_range.0 <= j && j < w.b_range.1
        })
    };
    let mut out: Vec<Seed> = Vec::new();
    let (mut i, mut j) = path.start;
    let mut open: Option<Seed> = None;
    for &op in &path.ops {
        let diag_out = op == Op::Diag && !inside(i, j);
        match (&mut open, diag_out) {
            (Some(s), true) => s.len += 1,
            (None, true) => {
                open = Some(Seed {
                    qpos: i,
                    tpos: j,
                    len: 1,
                })
            }
            (_, false) => out.extend(open.take()),
        }
        match op {
            Op::Diag => {
                i += 1;
                j += 1;
            }
            Op::Up => i += 1,
            Op::Left => j += 1,
        }
    }
    out.extend(open);
    out
}

/// Max-pool `mo` to at most `HEATMAP_MAX_BINS` per side. Mosaic row `r`
/// goes to pooled row `r * R / rows` (`R = min(rows, 512)`), so pooled row
/// `p` takes the maximum over mosaic rows `ceil(p * rows / R) ..
/// ceil((p + 1) * rows / R)` (likewise columns), ignoring NaN; a block
/// that is all NaN stays NaN. A side of at most 512 bins passes through
/// unchanged.
pub(crate) fn pool(mo: &LodMosaic) -> (usize, usize, Vec<f32>) {
    let pr = mo.rows.min(HEATMAP_MAX_BINS);
    let pc = mo.cols.min(HEATMAP_MAX_BINS);
    if (pr, pc) == (mo.rows, mo.cols) {
        return (pr, pc, mo.values.clone());
    }
    let col_bin: Vec<usize> = (0..mo.cols).map(|c| c * pc / mo.cols).collect();
    let mut out = vec![f32::NAN; pr * pc];
    for r in 0..mo.rows {
        let p = r * pr / mo.rows;
        let dst = &mut out[p * pc..(p + 1) * pc];
        for (c, &v) in mo.values[r * mo.cols..(r + 1) * mo.cols].iter().enumerate() {
            let d = &mut dst[col_bin[c]];
            // NaN-ignoring max: `f32::max` returns the non-NaN operand.
            *d = d.max(v);
        }
    }
    (pr, pc, out)
}

/// Integer ticks in `0..=len`.
fn int_ticks(len: usize) -> Vec<f64> {
    ticks(0.0, len as f64, 6)
        .into_iter()
        .filter(|t| t.fract() == 0.0)
        .collect()
}

/// The DP lattice points of `path`: `start`, then the point after each op.
/// `InvalidInput` unless the ops lead from `start` to `end` inside
/// `0..=m x 0..=n`.
fn lattice(path: &Path, m: usize, n: usize) -> Result<Vec<(usize, usize)>> {
    let (mut i, mut j) = path.start;
    let mut pts = Vec::with_capacity(path.ops.len() + 1);
    pts.push((i, j));
    for &op in &path.ops {
        match op {
            Op::Diag => {
                i += 1;
                j += 1;
            }
            Op::Up => i += 1,
            Op::Left => j += 1,
        }
        pts.push((i, j));
    }
    if (i, j) != path.end {
        return Err(AwError::InvalidInput(format!(
            "DP heatmap: path ops end at ({i}, {j}), path.end is {:?}",
            path.end
        )));
    }
    if i > m || j > n || path.start.0 > m || path.start.1 > n {
        return Err(AwError::InvalidInput(format!(
            "DP heatmap: path reaches ({i}, {j}) outside the {m} x {n} DP"
        )));
    }
    // Keep only the corners of straight runs.
    let mut out: Vec<(usize, usize)> = Vec::with_capacity(pts.len());
    for p in pts {
        if out.len() >= 2 {
            let (a, b) = (out[out.len() - 2], out[out.len() - 1]);
            let same = (b.0 - a.0, b.1 - a.1) == (p.0 - b.0, p.1 - b.1);
            if same {
                *out.last_mut().expect("len >= 2") = p;
                continue;
            }
        }
        out.push(p);
    }
    Ok(out)
}

/// Heatmap of the DP matrix (the LOD max H of each bin) with `path`
/// overlaid. File `plots/dp_heatmap_<mode>.<ext>`, `<mode>` one of
/// `global`, `local`, `semiglobal`, `lcs` ([`Mode::name`]): one heatmap per
/// alignment mode. `mode` is the mode of the run `lod` and `path` come
/// from; it names the file and nothing else.
///
/// `lod` is the mosaic of the run ([`lod_mosaic`]); `path` its alignment
/// path in DP lattice coordinates (`start` to `end`, `0..=m x 0..=n`).
/// Rows (top to bottom) are positions in `a`, columns positions in `b`.
///
/// The mosaic is max-pooled to at most [`HEATMAP_MAX_BINS`] x
/// [`HEATMAP_MAX_BINS`] bins (each pooled bin is the maximum of the
/// mosaic bins it covers; NaN bins are ignored) and drawn as one embedded
/// PNG image with nearest-neighbour sampling, coloured by viridis over the
/// finite values' range; NaN bins are [`style::MISSING`]. The path is drawn
/// in mosaic coordinates, linearly inside each bin, so after pooling it is
/// placed to within one displayed bin. Axis ticks are DP row / column
/// numbers.
///
/// No data: a mosaic with no bins gives the "no data" plot; an all-NaN
/// mosaic is drawn grey. An empty `path.ops` draws no path. Errors:
/// `InvalidInput` for an inconsistent mosaic ([`LodMosaic::validate`]) or a
/// path whose ops do not lead from `start` to `end`, or that leaves the DP.
pub fn dp_heatmap(
    lod: &LodMosaic,
    path: &Path,
    mode: Mode,
    title: &str,
    fmts: &[PlotFormat],
) -> Result<PlotSet> {
    dp_heatmap_anchored(lod, path, &[], mode, title, fmts)
}

/// [`dp_heatmap`] of an anchored result: `lod` is its [`stitched_mosaic`]
/// and `path` its full stitched path; each anchor of `anchors`
/// ([`anchor_segments`]) is drawn as a diagonal segment from lattice point
/// `(qpos, tpos)` to `(qpos + len, tpos + len)`, one SVG `<line>` in
/// [`style::ANCHOR`], 4 px wide, under the path (which is drawn last, on
/// top). Two legend lines sit under the colour bar when there are
/// anchors: "white: anchors" and "H per window" (each window of a
/// [`stitched_mosaic`] shows its own DP's values). With no anchors this is exactly [`dp_heatmap`].
/// Errors: as [`dp_heatmap`], and `InvalidInput` for an anchor that leaves
/// the DP.
pub fn dp_heatmap_anchored(
    lod: &LodMosaic,
    path: &Path,
    anchors: &[Seed],
    mode: Mode,
    title: &str,
    fmts: &[PlotFormat],
) -> Result<PlotSet> {
    let name = format!("dp_heatmap_{}", mode.name());
    let name = name.as_str();
    formats(fmts)?;
    lod.validate()?;
    if lod.rows == 0 || lod.cols == 0 {
        return finish_no_data(name, title, fmts);
    }
    let pts = lattice(path, lod.m, lod.n)?;
    if let Some(s) = anchors
        .iter()
        .find(|s| s.qpos + s.len > lod.m || s.tpos + s.len > lod.n)
    {
        return Err(AwError::InvalidInput(format!(
            "DP heatmap: anchor {s:?} leaves the {} x {} DP",
            lod.m, lod.n
        )));
    }
    let (pr, pc, pooled) = pool(lod);
    let (lo, hi) = pooled
        .iter()
        .filter(|v| v.is_finite())
        .fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), &v| {
            (a.min(v), b.max(v))
        });
    let finite = lo <= hi;
    let png = heat_png(pr, pc, &pooled, lo, hi)?;

    // Plot area: aspect of the mosaic inside a 520 x 520 box.
    let boxs = 520.0;
    let (ph, pw) = if lod.rows >= lod.cols {
        (boxs, (boxs * lod.cols as f64 / lod.rows as f64).max(40.0))
    } else {
        ((boxs * lod.rows as f64 / lod.cols as f64).max(40.0), boxs)
    };
    let (left, top) = (80.0, 56.0);
    let width = left + pw + 150.0;
    let height = top + ph + 70.0;
    let mut s = Svg::new(width, height);
    s.title(title);
    s.png(left, top, pw, ph, &png);
    s.rect(left, top, pw, ph, "none", Some(style::INK));

    // Axes: DP column j (b) along the top-to-bottom x axis below the
    // plot, DP row i (a) down the left.
    let x_of = |j: usize| left + lod.col_pos(j) / lod.cols as f64 * pw;
    let y_of = |i: usize| top + lod.row_pos(i) / lod.rows as f64 * ph;
    for t in int_ticks(lod.n) {
        let x = x_of(t as usize);
        s.line(x, top + ph, x, top + ph + 5.0, style::INK, 1.0);
        s.text(x, top + ph + 18.0, &label(t), 11.0, Anchor::Middle, 0.0);
    }
    for t in int_ticks(lod.m) {
        let y = y_of(t as usize);
        s.line(left - 5.0, y, left, y, style::INK, 1.0);
        s.text(left - 8.0, y + 4.0, &label(t), 11.0, Anchor::End, 0.0);
    }
    s.text(
        left + pw / 2.0,
        top + ph + 44.0,
        "position in b",
        12.0,
        Anchor::Middle,
        0.0,
    );
    s.text(
        24.0,
        top + ph / 2.0,
        "position in a",
        12.0,
        Anchor::Middle,
        -90.0,
    );

    for a in anchors {
        s.line(
            x_of(a.tpos),
            y_of(a.qpos),
            x_of(a.tpos + a.len),
            y_of(a.qpos + a.len),
            style::ANCHOR,
            4.0,
        );
    }
    if !anchors.is_empty() {
        s.text(
            left + pw + 24.0,
            top + ph + 44.0,
            "white: anchors",
            11.0,
            Anchor::Start,
            0.0,
        );
        s.text(
            left + pw + 24.0,
            top + ph + 58.0,
            "H per window",
            11.0,
            Anchor::Start,
            0.0,
        );
    }
    if pts.len() >= 2 {
        let line: Vec<(f64, f64)> = pts.iter().map(|&(i, j)| (x_of(j), y_of(i))).collect();
        s.polyline(&line, style::OVERLAY, 1.5);
    }

    colour_bar(
        &mut s,
        left + pw + 24.0,
        top,
        ph,
        finite.then_some((lo as f64, hi as f64)),
        "max H",
    );
    finish(name, s.finish(), fmts)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Brute-force pooling with the documented ceil-based ranges.
    fn pooled_by_ranges(mo: &LodMosaic) -> Vec<f32> {
        let (pr, pc) = (mo.rows.min(512), mo.cols.min(512));
        let range = |p: usize, len: usize, out: usize| {
            ((p * len).div_ceil(out), ((p + 1) * len).div_ceil(out))
        };
        let mut out = Vec::new();
        for p in 0..pr {
            for q in 0..pc {
                let (r0, r1) = range(p, mo.rows, pr);
                let (c0, c1) = range(q, mo.cols, pc);
                let mut best = f32::NAN;
                for r in r0..r1 {
                    for c in c0..c1 {
                        let v = mo.values[r * mo.cols + c];
                        if !v.is_nan() && (best.is_nan() || v > best) {
                            best = v;
                        }
                    }
                }
                out.push(best);
            }
        }
        out
    }

    fn same(a: &[f32], b: &[f32]) -> bool {
        a.len() == b.len()
            && a.iter()
                .zip(b)
                .all(|(x, y)| (x.is_nan() && y.is_nan()) || x == y)
    }

    #[test]
    fn pool_1030_rows_by_7_cols() {
        let (rows, cols) = (1030, 7);
        let values: Vec<f32> = (0..rows * cols)
            .map(|k| {
                let (r, c) = (k / cols, k % cols);
                // Rows 202 and 203 are exactly pooled row 100: all NaN.
                if (r + c) % 5 == 0 || r == 202 || r == 203 {
                    f32::NAN
                } else {
                    (r * 10 + c) as f32
                }
            })
            .collect();
        let mo = LodMosaic::uniform(rows, cols, values).unwrap();
        let (pr, pc, got) = pool(&mo);
        assert_eq!((pr, pc), (512, 7));
        assert!(same(&got, &pooled_by_ranges(&mo)));
        // Pooled row 0 is mosaic rows 0..3: column 1 holds 1, 11, 21.
        assert_eq!(got[1], 21.0);
        // Column 0, rows 0..3: row 0 is NaN ((0 + 0) % 5), so max(10, 20).
        assert_eq!(got[0], 20.0);
        // Pooled row 100 = mosaic rows 202..204, all NaN: stays NaN.
        assert!((0..7).all(|c| got[100 * 7 + c].is_nan()));
        // The last pooled row is mosaic rows 1028..1030; in column 6 row
        // 1029 is NaN ((1029 + 6) % 5 == 0), so the max is row 1028.
        assert_eq!(got[511 * 7 + 6], 1028.0 * 10.0 + 6.0);
    }

    #[test]
    fn pool_passes_small_sides_through() {
        let values: Vec<f32> = (0..300 * 7)
            .map(|k| if k % 11 == 0 { f32::NAN } else { k as f32 })
            .collect();
        let mo = LodMosaic::uniform(300, 7, values.clone()).unwrap();
        let (pr, pc, got) = pool(&mo);
        assert_eq!((pr, pc), (300, 7));
        assert!(same(&got, &values));
        // Wide: 3 x 1500 pools columns only.
        let values: Vec<f32> = (0..3 * 1500).map(|k| k as f32).collect();
        let mo = LodMosaic::uniform(3, 1500, values).unwrap();
        let (pr, pc, got) = pool(&mo);
        assert_eq!((pr, pc), (3, 512));
        assert!(same(&got, &pooled_by_ranges(&mo)));
    }
}
