//! Sum-of-pairs score of an MSA.

use super::{Msa, GAP};
use crate::{GapModel, SubstMatrix};

/// Sum-of-pairs score of `msa` in internal quarter units
/// ([`crate::SCALE`]; divide by 4 for the reported score).
///
/// Follows the structure of upstream SequenceMSAligner's `calculate_sp_score`
/// (`src/main.cpp` at c56be4d, lines 1309–1369), except for the gap
/// rounding noted below. For every pair of rows
/// `i < k`, columns left to right, with a gap state per pair that starts
/// outside a gap:
///
/// - residue vs residue: `m.score(x, y)`; the gap state ends
///   (upstream lines 1339–1344);
/// - residue vs gap: [`GapModel::extend`] if the pair is in a gap state,
///   otherwise [`GapModel::open`]; the pair is then in a gap state
///   (upstream lines 1346–1357). Upstream charges `gap_open + gap_extend`
///   on the first column of a gap; that sum is alignwave's `open`, the cost
///   of a gap's first residue. The state is per pair, not per row, so a gap
///   that moves from one row of the pair to the other continues it;
/// - gap vs gap: scores 0 (the column is skipped for this pair) and puts
///   the pair in a gap state, exactly as upstream (lines 1359–1364), so a
///   residue-vs-gap column right after it is charged `extend`.
///
/// Deviation: upstream rounds both penalties to integers before scoring
/// (`iGapOpen = round(gap_open)`, `iGapExtend = round(gap_extend)`, lines
/// 1315–1316), so e.g. extend −0.25 scores 0 there. alignwave charges the
/// exact quarter-unit penalties of `g` (internal scores are quarter units).
///
/// End gaps are counted like any other gap. An MSA with fewer than two rows
/// or no columns scores 0. Rows are read as they are; call
/// [`Msa::validate`] first (a shorter row is only scored up to its length).
///
/// This is not the objective the profile DP of the builders optimises
/// (see [`super::build`]): there a residue-vs-gap pair inside a column
/// always costs `extend`.
pub fn sp_score(msa: &Msa, m: &SubstMatrix, g: GapModel) -> i64 {
    let rows = &msa.rows;
    let mut total = 0i64;
    for i in 0..rows.len() {
        for k in i + 1..rows.len() {
            let mut in_gap = false;
            for (&x, &y) in rows[i].iter().zip(&rows[k]) {
                match (x == GAP, y == GAP) {
                    (false, false) => {
                        total += m.score(x, y) as i64;
                        in_gap = false;
                    }
                    (true, true) => in_gap = true,
                    _ => {
                        total += if in_gap { g.extend } else { g.open } as i64;
                        in_gap = true;
                    }
                }
            }
        }
    }
    total
}
