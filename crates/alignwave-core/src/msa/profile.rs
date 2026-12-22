//! Column profiles and the profile-profile cell scorer.

use super::{Msa, GAP};
use crate::{AwError, CellScorer, GapModel, Result, SubstMatrix};

/// Slots per profile column: matrix indices `0..31` plus the gap slot.
pub const PROFILE_SLOTS: usize = 32;
/// Slot of the gap frequency (the last one).
pub const GAP_SLOT: usize = PROFILE_SLOTS - 1;

/// Per-column residue frequencies of an [`Msa`].
///
/// `cols[c][x]` is the fraction of the `nseq` rows whose residue in column
/// `c` has matrix index `x` ([`SubstMatrix::index`]); `cols[c][GAP_SLOT]` is
/// the fraction of gaps. Each column sums to 1 (up to `f32` rounding).
#[derive(Debug, Clone, PartialEq)]
pub struct Profile {
    pub cols: Vec<[f32; PROFILE_SLOTS]>,
    pub nseq: usize,
}

impl Profile {
    /// Profile of `msa` under `m`.
    ///
    /// Returns a `Result` (the brief's signature returns `Profile`):
    /// [`AwError::InvalidInput`] when `msa` fails [`Msa::validate`], has no
    /// rows, or `m.size()` exceeds 31 (the slots left beside the gap slot).
    pub fn from_msa(msa: &Msa, m: &SubstMatrix) -> Result<Profile> {
        msa.validate()?;
        if m.size() > GAP_SLOT {
            return Err(AwError::InvalidInput(format!(
                "matrix '{}' has {} residue slots; profiles hold at most {GAP_SLOT}",
                m.name,
                m.size()
            )));
        }
        let nseq = msa.nseq();
        if nseq == 0 {
            return Err(AwError::InvalidInput("msa has no sequences".into()));
        }
        let mut counts = vec![[0u32; PROFILE_SLOTS]; msa.len()];
        for row in &msa.rows {
            for (c, &r) in counts.iter_mut().zip(row) {
                let slot = if r == GAP {
                    GAP_SLOT
                } else {
                    m.index(r) as usize
                };
                c[slot] += 1;
            }
        }
        let cols = counts
            .into_iter()
            .map(|c| c.map(|k| (k as f64 / nseq as f64) as f32))
            .collect();
        Ok(Profile { cols, nseq })
    }

    /// Number of columns.
    pub fn len(&self) -> usize {
        self.cols.len()
    }

    /// Whether the profile has no columns.
    pub fn is_empty(&self) -> bool {
        self.cols.is_empty()
    }
}

/// Profile-profile scores for the DP engine, in quarter units (the internal
/// score scale, like [`crate::ResidueScorer`]).
///
/// The score of column `a[i]` against column `b[j]` is the average, over all
/// pairs of one row of `a` and one row of `b` (that is, weighted by the two
/// columns' frequencies), of the per-pair column score of upstream
/// SequenceMSAligner's `calculate_sp_score` (`src/main.cpp` at c56be4d,
/// lines 1309–1369, cases at 1339–1364):
///
/// - residue vs residue: the substitution score `m.score_idx(x, y)`
///   (upstream lines 1339–1344);
/// - residue vs gap: [`GapModel::extend`] (upstream lines 1346–1357; extend at 1351,
///   open + extend at 1355);
/// - gap vs gap: 0 (upstream lines 1359–1364).
///
/// The average is rounded half away from zero to an `i32`.
///
/// Residue vs gap: upstream tracks a gap state per pair of rows across
/// columns and charges `gap_open + gap_extend` on the first gap column of a
/// run and `gap_extend` on each further one. Upstream's `open + extend` is
/// alignwave's [`GapModel::open`] (the cost of a gap's first residue) and
/// upstream's `extend` is [`GapModel::extend`]. A cell scorer sees one
/// column pair and no run state, so the mix always uses the continuation
/// cost, [`GapModel::extend`], never `open`. Gaps that the profile DP itself
/// opens (whole-column Up/Left moves) are still charged `open`/`extend` by
/// the engine.
///
/// The scorer owns everything it needs (it keeps no reference to the
/// profiles), so it can outlive them, e.g. in a browser tile job.
pub struct ProfileScorer {
    /// Columns of `a` (DP rows) and of `b` (DP columns).
    rows: usize,
    cols: usize,
    /// `va[i * PROFILE_SLOTS + y]`: sum over the rows of column `a[i]` of
    /// their pair score against one row holding slot `y` (a residue index or
    /// the gap slot).
    va: Vec<i64>,
    /// Non-zero `(slot, row count)` entries of each column of `b`.
    bsparse: Vec<Vec<(usize, i64)>>,
    /// `a.nseq * b.nseq`: the number of row pairs per cell.
    pairs: i64,
    /// Most frequent residue slot per column (ties: lowest index), `None`
    /// for an all-gap column.
    top_a: Vec<Option<usize>>,
    top_b: Vec<Option<usize>>,
}

/// Row counts of a profile column (`frequency * nseq`, exact for any
/// realistic `nseq`).
fn counts(col: &[f32; PROFILE_SLOTS], nseq: usize) -> [i64; PROFILE_SLOTS] {
    let c = col.map(|f| (f as f64 * nseq as f64).round() as i64);
    debug_assert!(
        col.iter()
            .all(|&f| (f as f64 * nseq as f64 - (f as f64 * nseq as f64).round()).abs() < 1e-3),
        "profile frequencies are not multiples of 1/nseq"
    );
    debug_assert_eq!(
        c.iter().sum::<i64>(),
        nseq as i64,
        "profile column counts do not sum to nseq"
    );
    c
}

impl ProfileScorer {
    /// Scorer for `a` (rows) against `b` (columns). `a` and `b` must come
    /// from [`Profile::from_msa`] with the same `m`; panics if `m.size()`
    /// exceeds 31, which `from_msa` rejects.
    ///
    /// The average is computed exactly: integer row counts (recovered from
    /// the frequencies) times pair scores, divided by `a.nseq * b.nseq` with
    /// integer rounding, so no `f32` error can move a half.
    pub fn new(a: &Profile, b: &Profile, m: &SubstMatrix, g: GapModel) -> ProfileScorer {
        let size = m.size();
        assert!(
            size <= GAP_SLOT,
            "matrix has more than {GAP_SLOT} slots; Profile::from_msa rejects it"
        );
        // Pair score of slots x and y.
        let pair = |x: usize, y: usize| -> i64 {
            match (x == GAP_SLOT, y == GAP_SLOT) {
                (false, false) => m.score_idx(x as u8, y as u8) as i64,
                (true, true) => 0,
                _ => g.extend as i64,
            }
        };
        let slots: Vec<usize> = (0..size).chain([GAP_SLOT]).collect();
        let mut va = vec![0; a.cols.len() * PROFILE_SLOTS];
        for (i, col) in a.cols.iter().enumerate() {
            let ca = counts(col, a.nseq);
            for &y in &slots {
                va[i * PROFILE_SLOTS + y] = slots.iter().map(|&x| ca[x] * pair(x, y)).sum();
            }
        }
        let bsparse = b
            .cols
            .iter()
            .map(|col| {
                let cb = counts(col, b.nseq);
                slots
                    .iter()
                    .filter(|&&y| cb[y] != 0)
                    .map(|&y| (y, cb[y]))
                    .collect()
            })
            .collect();
        let top = |p: &Profile| -> Vec<Option<usize>> {
            p.cols
                .iter()
                .map(|col| {
                    let mut best: Option<usize> = None;
                    for x in 0..size {
                        if col[x] > 0.0 && best.is_none_or(|b| col[x] > col[b]) {
                            best = Some(x);
                        }
                    }
                    best
                })
                .collect()
        };
        ProfileScorer {
            rows: a.cols.len(),
            cols: b.cols.len(),
            va,
            bsparse,
            pairs: (a.nseq as i64 * b.nseq as i64).max(1),
            top_a: top(a),
            top_b: top(b),
        }
    }
}

/// `num / den` (`den > 0`) rounded half away from zero.
#[inline]
pub(super) fn div_round(num: i64, den: i64) -> i32 {
    let q = (2 * num.abs() + den) / (2 * den);
    (if num < 0 { -q } else { q }) as i32
}

impl CellScorer for ProfileScorer {
    fn rows(&self) -> usize {
        self.rows
    }
    fn cols(&self) -> usize {
        self.cols
    }
    fn fill_row(&self, i: usize, j0: usize, out: &mut [i32]) {
        let va = &self.va[i * PROFILE_SLOTS..(i + 1) * PROFILE_SLOTS];
        for (o, col) in out.iter_mut().zip(&self.bsparse[j0..]) {
            *o = div_round(col.iter().map(|&(y, k)| va[y] * k).sum(), self.pairs);
        }
    }
    /// Only consulted by the Lcs tie rule, which MSA never uses: true when
    /// both columns have a residue and their most frequent residues (ties:
    /// lowest matrix index) are the same matrix slot.
    fn is_match(&self, i: usize, j: usize) -> bool {
        matches!((self.top_a[i], self.top_b[j]), (Some(x), Some(y)) if x == y)
    }
}
