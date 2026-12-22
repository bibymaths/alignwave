//! Per-residue support profile.

use std::collections::{BTreeMap, BTreeSet};

use super::blocks::strong_blocks;
use super::columns;
use crate::align::{PairwiseOptions, PairwiseResult};
use crate::dp::types::gap_cost;
use crate::dp::{
    recompute_tile, run_forward, CellScorer, CheckpointStore, DpProblem, ForwardSummary,
    KernelKind, LcsScorer, MemStore, Mode, Op, ResidueScorer, TileGrid,
};
use crate::progress::NoProgress;
use crate::scoring::{from_units, GapModel, SCALE};
use crate::{AwError, Result, Warning};

/// One row of the residue support profile (one residue of sequence `a`).
///
/// Residues outside the aligned region, and residues of `a` that no alignment
/// column contains, have `NaN` scores, `in_strong_block == false`,
/// `gap_distance == usize::MAX` and `gap_proximity == 0`.
#[derive(Debug, Clone)]
pub struct SupportRow {
    /// 0-based residue index in the ungapped `a`.
    pub a_pos: usize,
    /// Reported-unit path score at the residue's Diag column, `NaN` when the
    /// residue sits in a gap column or outside the aligned region.
    pub dp_score: f64,
    /// Python's `local_support`, exact: the maximum of the DP H layer, in
    /// reported units, over the residue's window of the full `(m + 1) x
    /// (n + 1)` matrix of the result's mode (row 0 and column 0 included,
    /// clipped at the matrix edges). For a residue in a Diag column at DP
    /// cell `(i, j)` the window is rows `i - window ..= i + window` and
    /// columns `j - window ..= j + window`; for a residue in a gap column
    /// (no partner) it is those rows and every column. The H values are
    /// recomputed (see [`residue_support`]), never approximated.
    ///
    /// Exception: when `m * n` exceeds [`LOCAL_SUPPORT_EXACT_CELLS`]
    /// (1e9) nothing is recomputed, and this is a lower bound instead: the
    /// maximum running path score over the path cells in the same window.
    /// The report then carries warning `"local_support_approx"`.
    pub local_support: f64,
    /// Inside a `high_identity` or `conservative` gap-free block.
    pub in_strong_block: bool,
    /// Number of Diag columns strictly between the residue's column and the
    /// nearest gap column (a column with a gap in either row): 0 when the
    /// residue is itself aligned to a gap or sits directly next to a gap
    /// column, 1 with one Diag column in between, and so on. `usize::MAX`
    /// when the aligned region has no gap column or the residue is outside
    /// it.
    pub gap_distance: usize,
    /// Python's `gap_proximity`: the number of gap columns within `window`
    /// columns either side of the residue's column (`residue_profiles.py:
    /// 161-170`); 0 outside the aligned region.
    pub gap_proximity: usize,
}

/// Above this many DP cells (`m * n`) [`residue_support`] does not
/// recompute the DP: `local_support` falls back to a lower bound and the
/// report carries warning `"local_support_approx"`.
pub const LOCAL_SUPPORT_EXACT_CELLS: u128 = 1_000_000_000;

/// Output of [`residue_support`].
#[derive(Debug, Clone)]
pub struct SupportReport {
    /// One row per residue of `a`, `a_pos` 0-based.
    pub rows: Vec<SupportRow>,
    /// `"local_support_approx"` when `local_support` is a lower bound;
    /// otherwise empty.
    pub warnings: Vec<Warning>,
}

/// The support profile of `r`: one [`SupportRow`] per residue of `a`,
/// mirroring `residue_profiles.py` `compute_residue_support` (lines 22-178),
/// whose default window is 2; the plan's default of 5 is the usual argument.
///
/// Arguments: `a` and `b` are the two full, ungapped sequences `r` was
/// computed from, and `opts` the options of that run (its matrix scores
/// `dp_score` and classifies `conservative` blocks; its tile size is the
/// grid of `store`). Mode, gaps and kernel come from `r` (`r.gaps` is what
/// ran, `{0, 0}` in Lcs mode). `store` is the run's checkpoint store, if it
/// kept one; see `local_support` below.
///
/// - `dp_score` (Python `dp_matrix[i+1, j+1]`, lines 114-127): the running
///   score of the path at the residue's Diag column, from the path start,
///   with the affine model (first gap residue `open`, further ones `extend`;
///   Lcs: `SCALE` per match), in reported units. For a canonical optimal path
///   this equals the DP H at that cell in every mode (Local starts at 0 at
///   the path start, SemiGlobal's free end gaps are not in the path).
/// - `local_support` (lines 128-146): Python takes the max of its stored DP
///   matrix over the residue's window (see [`SupportRow::local_support`]).
///   Here the H values of that window are recomputed exactly:
///   - With `store` (a run with `playback == true` that was not anchored),
///     the tiles intersecting the windows are recomputed from the stored
///     boundaries ([`recompute_tile`]) with the kernel the run recorded
///     (`r.kernel`; an error if it cannot run here).
///   - Without one (`playback == false`, Global's linear-space Hirschberg
///     run, or any anchored result), the full DP of `r.mode` is re-run into
///     a [`MemStore`] with the same options and the tiles are recomputed
///     from that, with `r.kernel`, or the best kernel available here if
///     `r.kernel` is not (all kernels are bit-exact). For an anchored
///     result this is the full unanchored DP, the matrix Python would have
///     had.
///   - A `store` is not used, and the forward pass is re-run instead, when
///     `r` is anchored (warning `"anchored_alignment"` or non-empty
///     [`PairwiseResult::windows`]; a window's store does not cover the
///     full matrix), or when the store reads fine but does not match the
///     grid `TileGrid { m, n, tile: opts.tile }` (its first or last tile
///     has boundaries of the wrong length). A store read error is returned
///     as `Err`, never replaced by a re-forward.
///   - Re-forward memory: the [`MemStore`] holds every tile's boundaries,
///     about `O(m * n / tile)` cells (H/E/F of each tile's bottom row and
///     right column), plus the map from tiles to the windows they serve.
///   - Each tile is recomputed at most once per call and only one
///     recomputed tile is held at a time.
///   - When `m * n > LOCAL_SUPPORT_EXACT_CELLS` (1e9) nothing is recomputed:
///     `local_support` is the maximum running path score over the path
///     cells in the window, a lower bound of the exact value that is at
///     least `dp_score`, and the report carries warning
///     `"local_support_approx"` stating `m * n`, the limit and that the
///     values are lower bounds.
/// - `in_strong_block` (lines 147-159): Python's `high_identity` or
///   `conservative` blocks with Python's own defaults (`fasta_utils.py:
///   229-231`): runs of at least 5 columns with identity `>= 0.7` or
///   similarity `>= 0.8`. [`super::conserved_blocks`] uses the plan's
///   identity 0.8, so the two can differ.
/// - `gap_proximity` (lines 160-170) is Python's count; `gap_distance` is the
///   distance to the nearest gap column.
///
/// Errors: [`AwError::InvalidInput`] when `r`'s path does not fit in
/// `a.len() x b.len()`; store errors (from the grid check or the
/// recompute) and engine errors unchanged.
pub fn residue_support(
    r: &PairwiseResult,
    a: &[u8],
    b: &[u8],
    opts: &PairwiseOptions,
    store: Option<&dyn CheckpointStore>,
    window: usize,
) -> Result<SupportReport> {
    support(
        r,
        a,
        b,
        opts,
        store,
        window,
        LOCAL_SUPPORT_EXACT_CELLS,
        &mut Trace::default(),
    )
}

/// [`residue_support`] with `limit` in place of
/// [`LOCAL_SUPPORT_EXACT_CELLS`], for tests of the lower-bound path.
#[cfg(any(test, feature = "testing"))]
#[doc(hidden)]
pub fn residue_support_with_limit(
    r: &PairwiseResult,
    a: &[u8],
    b: &[u8],
    opts: &PairwiseOptions,
    store: Option<&dyn CheckpointStore>,
    window: usize,
    limit: u128,
) -> Result<SupportReport> {
    support(r, a, b, opts, store, window, limit, &mut Trace::default())
}

/// How [`residue_support`] got its H values, for tests.
#[cfg(any(test, feature = "testing"))]
#[doc(hidden)]
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SupportTrace {
    /// Every `recompute_tile` call, in order.
    pub tiles: Vec<(usize, usize)>,
    /// Whether the caller's store was used (otherwise the forward pass was
    /// re-run, or nothing was recomputed).
    pub used_store: bool,
}

/// [`residue_support`] plus a [`SupportTrace`].
#[cfg(any(test, feature = "testing"))]
#[doc(hidden)]
pub fn residue_support_traced(
    r: &PairwiseResult,
    a: &[u8],
    b: &[u8],
    opts: &PairwiseOptions,
    store: Option<&dyn CheckpointStore>,
    window: usize,
) -> Result<(SupportReport, SupportTrace)> {
    let mut t = Trace::default();
    let rep = support(
        r,
        a,
        b,
        opts,
        store,
        window,
        LOCAL_SUPPORT_EXACT_CELLS,
        &mut t,
    )?;
    Ok((
        rep,
        SupportTrace {
            tiles: t.tiles,
            used_store: t.used_store,
        },
    ))
}

/// Internal record behind [`SupportTrace`].
#[derive(Default)]
struct Trace {
    tiles: Vec<(usize, usize)>,
    used_store: bool,
}

/// The window of one residue: inclusive DP-cell ranges `rows x cols`,
/// clipped to the matrix. `full_row` windows span every column.
struct Query {
    a_pos: usize,
    rows: (usize, usize),
    cols: (usize, usize),
    full_row: bool,
}

#[allow(clippy::too_many_arguments)]
fn support(
    r: &PairwiseResult,
    a: &[u8],
    b: &[u8],
    opts: &PairwiseOptions,
    store: Option<&dyn CheckpointStore>,
    window: usize,
    limit: u128,
    trace: &mut Trace,
) -> Result<SupportReport> {
    let (start, end) = (r.path.start, r.path.end);
    if end.0 > a.len() || end.1 > b.len() || start.0 > end.0 || start.1 > end.1 {
        return Err(AwError::InvalidInput(format!(
            "the result's path ends at {:?}, outside the {} x {} sequences given",
            r.path.end,
            a.len(),
            b.len()
        )));
    }
    let m = &opts.matrix;
    let a_len = a.len();
    let (dm, dn) = (a.len(), b.len());
    let exact = (dm as u128) * (dn as u128) <= limit;
    let mut warnings = Vec::new();
    let mut rows: Vec<SupportRow> = (0..a_len)
        .map(|a_pos| SupportRow {
            a_pos,
            dp_score: f64::NAN,
            local_support: f64::NAN,
            in_strong_block: false,
            gap_distance: usize::MAX,
            gap_proximity: 0,
        })
        .collect();
    let cols = columns(r);
    if cols.is_empty() {
        return Ok(SupportReport {
            rows,
            warnings: Vec::new(),
        });
    }

    // Path cells (DP coordinates) with the running score in quarter units.
    let mut cells: Vec<(usize, usize, i64)> = Vec::with_capacity(cols.len() + 1);
    cells.push((r.path.start.0, r.path.start.1, 0));
    let mut score = 0i64;
    let mut prev: Option<Op> = None;
    for c in &cols {
        score += match c.op {
            Op::Diag if r.mode == Mode::Lcs => {
                if c.a == c.b {
                    i64::from(SCALE)
                } else {
                    0
                }
            }
            Op::Diag => i64::from(m.score(c.a, c.b)),
            Op::Up | Op::Left if prev == Some(c.op) => i64::from(r.gaps.extend),
            Op::Up | Op::Left => i64::from(r.gaps.open),
        };
        prev = Some(c.op);
        cells.push((
            c.ai + (c.op != Op::Left) as usize,
            c.bj + (c.op != Op::Up) as usize,
            score,
        ));
    }

    // Gap columns: sorted positions and a prefix count for the window count.
    let gap_cols: Vec<usize> = (0..cols.len())
        .filter(|&k| cols[k].op != Op::Diag)
        .collect();
    let mut gap_prefix = vec![0usize; cols.len() + 1];
    for k in 0..cols.len() {
        gap_prefix[k + 1] = gap_prefix[k] + usize::from(cols[k].op != Op::Diag);
    }

    let strong = strong_blocks(&cols, m);
    let mut queries: Vec<Query> = Vec::new();

    for (k, c) in cols.iter().enumerate() {
        if c.op == Op::Left || c.ai >= a_len {
            continue;
        }
        let row = &mut rows[c.ai];
        let (ri, cj, running) = cells[k + 1];
        if c.op == Op::Diag {
            row.dp_score = from_units(running);
        }
        let w = window;
        if exact {
            queries.push(Query {
                a_pos: c.ai,
                rows: (ri.saturating_sub(w), ri.saturating_add(w).min(dm)),
                cols: if c.op == Op::Diag {
                    (cj.saturating_sub(w), cj.saturating_add(w).min(dn))
                } else {
                    (0, dn)
                },
                full_row: c.op != Op::Diag,
            });
        } else {
            row.local_support = path_cell_bound(&cells, c.op, ri, cj, w);
        }
        row.in_strong_block = strong.iter().any(|&(s, len)| (s..s + len).contains(&c.ai));
        row.gap_distance = match gap_cols.binary_search(&k) {
            Ok(_) => 0,
            Err(p) => {
                let before = p.checked_sub(1).map(|q| k - gap_cols[q]);
                let after = gap_cols.get(p).map(|&g| g - k);
                match (before, after) {
                    (Some(x), Some(y)) => x.min(y) - 1,
                    (Some(x), None) | (None, Some(x)) => x - 1,
                    (None, None) => usize::MAX,
                }
            }
        };
        let (a, b) = (
            k.saturating_sub(w),
            k.saturating_add(w).saturating_add(1).min(cols.len()),
        );
        row.gap_proximity = gap_prefix[b] - gap_prefix[a];
    }
    if exact {
        let best = window_maxima(r, a, b, opts, store, &queries, trace)?;
        for (q, h) in queries.iter().zip(best) {
            rows[q.a_pos].local_support = from_units(i64::from(h));
        }
    } else {
        warnings.push(Warning {
            code: "local_support_approx",
            message: format!(
                "local_support is a lower bound: the {dm} x {dn} DP has {} cells, above the \
                 limit of {limit} cells for recomputing it, so each value is the maximum \
                 path score in the window rather than the maximum of the DP matrix",
                (dm as u128) * (dn as u128)
            ),
        });
    }
    Ok(SupportReport { rows, warnings })
}

/// The lower bound used above the cell limit: the maximum running path
/// score over the path cells within `w` rows (and, for a Diag residue, `w`
/// columns) of `(ri, cj)`. Both coordinates are non-decreasing along the
/// path, so each filter is a contiguous run of `cells`.
fn path_cell_bound(cells: &[(usize, usize, i64)], op: Op, ri: usize, cj: usize, w: usize) -> f64 {
    let lo = cells.partition_point(|x| x.0 < ri.saturating_sub(w));
    let hi = cells.partition_point(|x| x.0 <= ri.saturating_add(w));
    let (lo, hi) = if op == Op::Diag {
        let (lj, hj) = (
            cells.partition_point(|x| x.1 < cj.saturating_sub(w)),
            cells.partition_point(|x| x.1 <= cj.saturating_add(w)),
        );
        (lo.max(lj), hi.min(hj))
    } else {
        (lo, hi)
    };
    // The residue's own cell is always in range.
    from_units(cells[lo..hi].iter().map(|x| x.2).max().expect("own cell"))
}

/// H at row 0 / column 0 index `k` (row 0 at column `k`, or column 0 at
/// row `k`; both edges have the same values). Global/Lcs: `0` at `k = 0`,
/// then `open + (k - 1) * extend`; Local/SemiGlobal: `0`. Non-increasing
/// in `k` (`open <= 0`, `extend <= 0`), so the max over `k in lo..=hi` is
/// the value at `lo`.
fn edge_h(mode: Mode, gaps: GapModel, k: usize) -> i32 {
    if k == 0 || !matches!(mode, Mode::Global | Mode::Lcs) {
        0
    } else {
        gap_cost(gaps, k)
    }
}

/// Whether `store` can serve `r`'s full DP on `grid` (ruling R32: a read
/// error is returned, never turned into a re-forward).
///
/// - `Ok(false)` without reading the store when `r` is anchored (an
///   `"anchored_alignment"` warning or non-empty windows).
/// - Tile `(0, 0)` is read first. Any read error is `Err`. Boundaries of
///   other lengths than `grid` gives it (`min(tile, m)` rows,
///   `min(tile, n)` columns) mean a store of another grid: `Ok(false)`. A
///   different tile size always shows here unless both sizes cover the
///   matrix in one tile, which is the same layout.
/// - Then the last tile: a read error is `Err` (with a matching tile
///   `(0, 0)` the layouts agree, so the tile should exist); other lengths
///   mean a store of a larger DP: `Ok(false)`.
fn usable_store(r: &PairwiseResult, store: &dyn CheckpointStore, grid: TileGrid) -> Result<bool> {
    let anchored =
        !r.windows.is_empty() || r.warnings.iter().any(|w| w.code == "anchored_alignment");
    if anchored {
        return Ok(false);
    }
    let fits = |ti: usize, tj: usize| -> Result<bool> {
        let t = grid.coords(ti, tj);
        let bottom = store.bottom(ti, tj)?;
        let right = store.right(ti, tj)?;
        Ok(bottom.h.len() == t.width() + 1 && right.h.len() == t.height())
    };
    Ok(fits(0, 0)? && fits(grid.tiles_r() - 1, grid.tiles_c() - 1)?)
}

/// Exact max of H over each query's window (internal units).
///
/// Row 0 and column 0 come from [`edge_h`]. Interior cells come from
/// recomputed tiles: `store` when [`usable_store`] accepts it, otherwise a
/// forward pass re-run into a [`MemStore`]. Tiles are visited in
/// `(ti, tj)` order, each recomputed once and dropped before the next.
/// Full-row windows use per-row maxima, so their cost per tile does not
/// depend on the tile width.
fn window_maxima(
    r: &PairwiseResult,
    a: &[u8],
    b: &[u8],
    opts: &PairwiseOptions,
    store: Option<&dyn CheckpointStore>,
    qs: &[Query],
    trace: &mut Trace,
) -> Result<Vec<i32>> {
    let (m, n) = (a.len(), b.len());
    let mut best: Vec<i32> = qs
        .iter()
        .map(|q| {
            let mut v = i32::MIN;
            if q.rows.0 == 0 {
                v = v.max(edge_h(r.mode, r.gaps, q.cols.0));
            }
            if q.cols.0 == 0 {
                v = v.max(edge_h(r.mode, r.gaps, q.rows.0));
            }
            v
        })
        .collect();
    if m == 0 || n == 0 {
        return Ok(best);
    }
    let grid = TileGrid {
        m,
        n,
        tile: opts.tile,
    };
    if grid.tile == 0 {
        return Err(AwError::InvalidInput("tile size must be >= 1".into()));
    }
    let t = grid.tile;

    // Which tiles each bounded window needs, and which interior rows the
    // full-row windows need.
    let mut per_tile: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    let mut needed_rows: BTreeSet<usize> = BTreeSet::new();
    for (k, q) in qs.iter().enumerate() {
        let (r0, r1) = (q.rows.0.max(1), q.rows.1);
        if r0 > r1 {
            continue;
        }
        if q.full_row {
            needed_rows.extend(r0..=r1);
            continue;
        }
        let (c0, c1) = (q.cols.0.max(1), q.cols.1);
        if c0 > c1 {
            continue;
        }
        for ti in (r0 - 1) / t..=(r1 - 1) / t {
            for tj in (c0 - 1) / t..=(c1 - 1) / t {
                per_tile.entry((ti, tj)).or_default().push(k);
            }
        }
    }
    if per_tile.is_empty() && needed_rows.is_empty() {
        return Ok(best);
    }
    let full_tile_rows: BTreeSet<usize> = needed_rows.iter().map(|&i| (i - 1) / t).collect();
    let tile_rows: BTreeSet<usize> = per_tile
        .keys()
        .map(|&(ti, _)| ti)
        .chain(full_tile_rows.iter().copied())
        .collect();

    let (rs, ls);
    let scorer: &dyn CellScorer = if r.mode == Mode::Lcs {
        ls = LcsScorer::new(a, b);
        &ls
    } else {
        rs = ResidueScorer::new(a, b, &opts.matrix);
        &rs
    };
    let store = match store {
        Some(s) if usable_store(r, s, grid)? => Some(s),
        _ => None,
    };
    // A run's store is recomputed with the kernel that wrote it; a re-run
    // may use any kernel (all are bit-exact).
    let kernel = match store {
        Some(_) => r.kernel.resolve()?,
        None => r.kernel.resolve().or_else(|_| KernelKind::Auto.resolve())?,
    };
    let p = DpProblem {
        mode: r.mode,
        gaps: r.gaps,
        scorer,
        kernel,
    };
    let own;
    let (store, summary): (&dyn CheckpointStore, ForwardSummary) = match store {
        Some(s) => {
            trace.used_store = true;
            (
                s,
                ForwardSummary {
                    score: 0, // not read by recompute_tile
                    end: r.path.end,
                    grid,
                    kernel,
                },
            )
        }
        None => {
            own = MemStore::new();
            let s = run_forward(&p, grid, &own, &NoProgress)?;
            (&own, s)
        }
    };

    let mut row_max: BTreeMap<usize, i32> = BTreeMap::new();
    for &ti in &tile_rows {
        let tjs: Vec<usize> = if full_tile_rows.contains(&ti) {
            (0..grid.tiles_c()).collect()
        } else {
            per_tile
                .range((ti, 0)..(ti + 1, 0))
                .map(|(&(_, tj), _)| tj)
                .collect()
        };
        for tj in tjs {
            trace.tiles.push((ti, tj));
            let cells = recompute_tile(&p, &summary, store, ti, tj)?;
            let c = cells.coords;
            let width = c.width();
            let row = |i: usize| &cells.h[(i - c.r0) * width..(i - c.r0 + 1) * width];
            for &i in needed_rows.range(c.r0..c.r1) {
                let v = *row(i).iter().max().expect("tiles are non-empty");
                let e = row_max.entry(i).or_insert(i32::MIN);
                *e = (*e).max(v);
            }
            for &k in per_tile.get(&(ti, tj)).into_iter().flatten() {
                let q = &qs[k];
                let (r0, r1) = (q.rows.0.max(c.r0), q.rows.1.min(c.r1 - 1));
                let (c0, c1) = (q.cols.0.max(c.c0), q.cols.1.min(c.c1 - 1));
                for i in r0..=r1 {
                    let v = row(i)[c0 - c.c0..=c1 - c.c0]
                        .iter()
                        .copied()
                        .max()
                        .expect("non-empty intersection");
                    best[k] = best[k].max(v);
                }
            }
        }
    }
    for (k, q) in qs.iter().enumerate() {
        if q.full_row {
            for (_, &v) in row_max.range(q.rows.0.max(1)..=q.rows.1) {
                best[k] = best[k].max(v);
            }
        }
    }
    Ok(best)
}
