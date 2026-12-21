//! The DP heatmap: the per-tile LOD summaries assembled into one mosaic,
//! max-pooled to at most [`HEATMAP_MAX_BINS`] squared bins, with the
//! alignment path on top.

use super::style::{self, rgb, viridis};
use super::svg::{label, ticks, Anchor, Svg};
use super::{finish, finish_no_data, formats, PlotFormat, PlotSet};
use crate::dp::types::LOD_MAX;
use crate::dp::{CheckpointStore, Op, Path, TileGrid, NEG_INF};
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
/// A grid with `m == 0` or `n == 0` gives an empty mosaic. Errors:
/// `InvalidInput` for `tile == 0`; a store error (a tile that was never
/// stored, as in a masked or windowed run, included) is returned as is; a
/// stored LOD of the wrong length is [`AwError::Store`].
pub fn lod_mosaic(store: &dyn CheckpointStore, grid: TileGrid) -> Result<LodMosaic> {
    if grid.tile == 0 {
        return Err(AwError::InvalidInput("LOD mosaic: tile size 0".into()));
    }
    let (tr, tc) = if grid.m == 0 || grid.n == 0 {
        (0, 0)
    } else {
        (grid.tiles_r(), grid.tiles_c())
    };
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

/// Max-pool `mo` to at most `HEATMAP_MAX_BINS` per side: pooled row `p` of
/// `R` takes the maximum over mosaic rows `p * rows / R .. (p + 1) * rows /
/// R` (likewise columns), ignoring NaN (all NaN gives NaN).
fn pool(mo: &LodMosaic) -> (usize, usize, Vec<f32>) {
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

fn png_of(rows: usize, cols: usize, vals: &[f32], lo: f32, hi: f32) -> Result<Vec<u8>> {
    let mut pm = resvg::tiny_skia::Pixmap::new(cols as u32, rows as u32)
        .ok_or_else(|| AwError::Plot("DP heatmap: empty raster".into()))?;
    let span = hi - lo;
    for (px, &v) in pm.data_mut().chunks_exact_mut(4).zip(vals) {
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
        .map_err(|e| AwError::Plot(format!("DP heatmap raster: {e}")))
}

/// Heatmap of the DP matrix (the LOD max H of each bin) with `path`
/// overlaid. File `plots/dp_heatmap.<ext>`.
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
    title: &str,
    fmts: &[PlotFormat],
) -> Result<PlotSet> {
    const NAME: &str = "dp_heatmap";
    formats(fmts)?;
    lod.validate()?;
    if lod.rows == 0 || lod.cols == 0 {
        return finish_no_data(NAME, title, fmts);
    }
    let pts = lattice(path, lod.m, lod.n)?;
    let (pr, pc, pooled) = pool(lod);
    let (lo, hi) = pooled
        .iter()
        .filter(|v| v.is_finite())
        .fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), &v| {
            (a.min(v), b.max(v))
        });
    let finite = lo <= hi;
    let png = png_of(pr, pc, &pooled, lo, hi)?;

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

    if pts.len() >= 2 {
        let line: Vec<(f64, f64)> = pts.iter().map(|&(i, j)| (x_of(j), y_of(i))).collect();
        s.polyline(&line, style::OVERLAY, 1.5);
    }

    // Colour bar.
    let (bx, bw) = (left + pw + 24.0, 16.0);
    let steps = 64;
    for k in 0..steps {
        let t = 1.0 - (k as f64 + 0.5) / steps as f64;
        let c = if finite {
            viridis(t)
        } else {
            rgb(style::MISSING)
        };
        let y = top + ph * k as f64 / steps as f64;
        s.rect(bx, y, bw, ph / steps as f64 + 0.5, &style::hex(c), None);
    }
    s.rect(bx, top, bw, ph, "none", Some(style::INK));
    if finite {
        for (v, y) in [(hi, top), (lo, top + ph)] {
            s.text(
                bx + bw + 6.0,
                y + 4.0,
                &label(v as f64),
                11.0,
                Anchor::Start,
                0.0,
            );
        }
        let mid = (lo + hi) / 2.0;
        s.text(
            bx + bw + 6.0,
            top + ph / 2.0 + 4.0,
            &label(mid as f64),
            11.0,
            Anchor::Start,
            0.0,
        );
    } else {
        s.text(
            bx + bw + 6.0,
            top + 4.0,
            "no data",
            11.0,
            Anchor::Start,
            0.0,
        );
    }
    s.text(
        bx + bw / 2.0,
        top + ph + 24.0,
        "max H",
        11.0,
        Anchor::Middle,
        0.0,
    );
    finish(NAME, s.finish(), fmts)
}
