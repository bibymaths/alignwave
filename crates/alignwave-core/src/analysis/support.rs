//! Per-residue support profile.

use super::blocks::strong_blocks;
use super::columns;
use crate::align::PairwiseResult;
use crate::dp::{Mode, Op};
use crate::scoring::{from_units, SubstMatrix, SCALE};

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
    /// Maximum path score over the path cells within `window` rows and, for
    /// a Diag residue, `window` columns of the residue's DP cell.
    pub local_support: f64,
    /// Inside a `high_identity` or `conservative` gap-free block.
    pub in_strong_block: bool,
    /// Number of Diag columns strictly between the residue's column and the
    /// nearest gap column (a column with a gap in either row): 0 when the
    /// residue is itself aligned to a gap or sits directly next to a gap
    /// column, 1 with one Diag column in between, and so on. `usize::MAX` when the aligned region has no
    /// gap column or the residue is outside it.
    pub gap_distance: usize,
    /// Python's `gap_proximity`: the number of gap columns within `window`
    /// columns either side of the residue's column (`residue_profiles.py:
    /// 161-170`); 0 outside the aligned region.
    pub gap_proximity: usize,
}

/// The support profile of `r`: one [`SupportRow`] per residue of `a`
/// (`a_len` residues, `a_pos` 0-based), mirroring `residue_profiles.py`
/// `compute_residue_support` (lines 22-178), whose default window is 2; the
/// plan's default of 5 is the usual argument.
///
/// Signature additions over the plan: `m` (a result does not carry its
/// matrix; it classifies `conservative` strong blocks) and `a_len` (the
/// result only knows the aligned region). The gap model comes from `r.gaps`.
///
/// - `dp_score` (Python `dp_matrix[i+1, j+1]`, lines 114-127): Python reads a
///   stored matrix; here it is the running score of the path at the residue's
///   Diag column, from the path start, with the affine model (first gap
///   residue `open`, further ones `extend`; Lcs: `SCALE` per match), in
///   reported units. For a canonical optimal path this equals the DP H at
///   that cell in every mode (Local starts at 0 at the path start,
///   SemiGlobal's free end gaps are not in the path).
/// - `local_support` (lines 128-146): Python takes the max over the
///   `(2w+1)^2` window of the stored DP matrix. The matrix is not kept here
///   (the tiled engine only checkpoints tile borders), so the max is taken
///   over the cells of the path in that window. This is a lower bound of
///   Python's DP-matrix value, because off-path cells in the window can score
///   higher, and it is at least `dp_score`. A residue in a gap column uses
///   the row window only, as Python does for a residue without a partner.
/// - `in_strong_block` (lines 147-159): Python's `high_identity` or
///   `conservative` blocks with Python's own defaults (`fasta_utils.py:
///   229-231`): runs of at least 5 columns with identity `>= 0.7` or
///   similarity `>= 0.8`. [`super::conserved_blocks`] uses the plan's
///   identity 0.8, so the two can differ.
/// - `gap_proximity` (lines 160-170) is Python's count; `gap_distance` is the
///   distance to the nearest gap column.
pub fn residue_support(
    r: &PairwiseResult,
    m: &SubstMatrix,
    a_len: usize,
    window: usize,
) -> Vec<SupportRow> {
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
        return rows;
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

    for (k, c) in cols.iter().enumerate() {
        if c.op == Op::Left || c.ai >= a_len {
            continue;
        }
        let row = &mut rows[c.ai];
        let (ri, cj, running) = cells[k + 1];
        if c.op == Op::Diag {
            row.dp_score = from_units(running);
        }
        // Local support: path cells within the window (both coordinates are
        // non-decreasing along the path, so each filter is a contiguous run).
        let w = window;
        let lo = cells.partition_point(|x| x.0 < ri.saturating_sub(w));
        let hi = cells.partition_point(|x| x.0 <= ri + w);
        let (lo, hi) = if c.op == Op::Diag {
            let (lj, hj) = (
                cells.partition_point(|x| x.1 < cj.saturating_sub(w)),
                cells.partition_point(|x| x.1 <= cj + w),
            );
            (lo.max(lj), hi.min(hj))
        } else {
            (lo, hi)
        };
        if lo < hi {
            let best = cells[lo..hi].iter().map(|x| x.2).max().expect("non-empty");
            row.local_support = from_units(best);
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
        let (a, b) = (k.saturating_sub(w), (k + w + 1).min(cols.len()));
        row.gap_proximity = gap_prefix[b] - gap_prefix[a];
    }
    rows
}
