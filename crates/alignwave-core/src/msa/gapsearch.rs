//! Gap-penalty grid search.

use super::progressive::check_dp;
use super::{build, build_tree, distance_matrix, sp_score, Builder, MsaDp, TreeMethod, NEED_TWO};
use crate::progress::{NoProgress, ProgressEvent, ProgressSink};
use crate::{
    from_units, Alphabet, AwError, CheckpointStore, GapModel, MemStore, Result, SeqRecord,
    SubstMatrix,
};

/// Progress stage id of [`gap_search`].
pub const STAGE_GAP_SEARCH: &str = "msa.gap_search";

/// The scored grid of a [`gap_search`].
#[derive(Debug, Clone, PartialEq)]
pub struct GapGrid {
    /// Gap-open values, ascending (outer loop).
    pub open: Vec<f64>,
    /// Gap-extend values, ascending (inner loop).
    pub extend: Vec<f64>,
    /// `sp[o][e]`: SP score (quarter units) of the progressive MSA built with
    /// `open[o]`, `extend[e]`, scored under those same gaps; `i64::MIN` for
    /// a point upstream's sanity check skips (`|open| < 3 · |extend|`).
    pub sp: Vec<Vec<i64>>,
}

/// Grid axes in quarter units: `(open, extend)`, each `start + k · step`.
/// Protein: open −30..=−6 step 2 (13), extend −5..=−0.25 step 0.25 (20).
/// DNA / RNA: open −25..=−5 step 2 (11), extend −4..=−0.25 step 0.25 (16).
/// Upstream `src/main.cpp` at c56be4d, lines 3195–3222.
fn axes(alpha: Alphabet) -> (Vec<i32>, Vec<i32>) {
    let (o0, no, e0, ne) = match alpha {
        Alphabet::Protein => (-120, 13, -20, 20),
        Alphabet::Dna | Alphabet::Rna => (-100, 11, -16, 16),
    };
    (
        (0..no).map(|k| o0 + 8 * k).collect(),
        (0..ne).map(|k| e0 + k).collect(),
    )
}

/// SP of one grid point (upstream lines 3264–3333): distances under `g`,
/// a UPGMA tree, the progressive MSA along it, SP under `g`.
fn score_point(seqs: &[SeqRecord], m: &SubstMatrix, g: GapModel, dp: MsaDp) -> Result<i64> {
    let d = distance_matrix(seqs, m, g, &NoProgress)?;
    let tree = build_tree(&d, TreeMethod::Upgma)?;
    let store_for = |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
    let (msa, _) = build(
        Builder::Progressive,
        seqs,
        &tree,
        m,
        g,
        dp,
        &store_for,
        false,
        &NoProgress,
    )?;
    Ok(sp_score(&msa, m, g))
}

/// Choose gap penalties for `seqs` by grid search, following the procedure
/// of upstream SequenceMSAligner's `find_optimal_gap_penalties`
/// (`src/main.cpp` at c56be4d, lines 3171–3359). The scores are not
/// upstream's: see deviation 7 below.
///
/// Grid ([`GapGrid`]): protein open −30..=−6 step 2 × extend −5..=−0.25
/// step 0.25 (13 × 20); DNA and RNA open −25..=−5 step 2 × extend
/// −4..=−0.25 step 0.25 (11 × 16). Values come from integer quarter steps,
/// so they are exact multiples of 0.25, and every point has
/// `open <= extend`.
///
/// Each point `(open, extend)` is one [`GapModel`] with exactly those
/// values. Upstream's sanity check skips points with
/// `|open| < 3 · |extend|` (lines 3259–3262); they score `i64::MIN`. Every
/// other point runs upstream's steps (lines 3264–3333): [`distance_matrix`] under
/// the point's gaps, a [`TreeMethod::Upgma`] tree (upstream always uses
/// UPGMA here), the [`Builder::Progressive`] MSA ([`build`] with `dp`,
/// private stores, no playback; unbanded, so the tile does not change the
/// result) and its [`sp_score`] under the point's gaps (exact, deviation 7).
/// Scores are compared raw, without normalisation, as upstream does.
///
/// SP gap scoring (deviation 7): upstream's `calculate_sp_score` rounds the
/// gap penalties to integers (`std::round`, `src/main.cpp` lines
/// 1315–1316), so it scores extend −0.25 as 0 and −0.5 … −1.25 as −1.
/// alignwave's [`sp_score`] charges the exact quarter-unit penalties, so
/// grid scores, and possibly the chosen point, can differ from upstream's.
///
/// Choice: the highest SP; ties go to the first point in grid order (open is
/// the outer loop, extend the inner), as upstream's strict `>` scan over the
/// row-major results (lines 3337–3345).
///
/// Gap semantics (deviation 2): upstream charges `gap_open + gap_extend` for
/// a gap's first residue, alignwave's [`GapModel`] charges `open`. The grid
/// values are used as alignwave's `open` and `extend` directly, so the
/// chosen model is valid input for every alignwave entry point.
///
/// With feature `native` the points run in parallel (rayon); each point is
/// independent and deterministic, so the result does not depend on the
/// thread count.
///
/// Progress: stage [`STAGE_GAP_SEARCH`] with total = number of points and one
/// `Advance { n: 1 }` per point (skipped points included).
///
/// Errors: fewer than 2 sequences is
/// `InvalidInput("msa needs at least 2 sequences")`; tile 0 is
/// `InvalidInput`, a kernel that cannot run here `Unsupported`; errors of
/// the first failing point in grid order propagate.
pub fn gap_search(
    seqs: &[SeqRecord],
    alpha: Alphabet,
    m: &SubstMatrix,
    dp: MsaDp,
    progress: &dyn ProgressSink,
) -> Result<(GapModel, GapGrid)> {
    if seqs.len() < 2 {
        return Err(AwError::InvalidInput(NEED_TWO.into()));
    }
    check_dp(dp)?;
    let (opens, extends) = axes(alpha);
    let points: Vec<(i32, i32)> = opens
        .iter()
        .flat_map(|&o| extends.iter().map(move |&e| (o, e)))
        .collect();
    progress.event(ProgressEvent::StageStart {
        id: STAGE_GAP_SEARCH.into(),
        label: "gap-penalty grid search".into(),
        total: points.len() as u64,
    });
    let one = |&(o, e): &(i32, i32)| -> Result<i64> {
        let r = if o.abs() < 3 * e.abs() {
            Ok(i64::MIN)
        } else {
            score_point(seqs, m, GapModel { open: o, extend: e }, dp)
        };
        progress.event(ProgressEvent::Advance {
            id: STAGE_GAP_SEARCH.into(),
            n: 1,
        });
        r
    };
    #[cfg(feature = "native")]
    let scores: Vec<Result<i64>> = {
        use rayon::prelude::*;
        points.par_iter().map(one).collect()
    };
    #[cfg(not(feature = "native"))]
    let scores: Vec<Result<i64>> = points.iter().map(one).collect();
    // The first error in grid order, whatever the thread schedule.
    let scores: Vec<i64> = scores.into_iter().collect::<Result<_>>()?;
    progress.event(ProgressEvent::StageEnd {
        id: STAGE_GAP_SEARCH.into(),
    });

    let mut best = 0;
    for (k, &s) in scores.iter().enumerate() {
        if s > scores[best] {
            best = k;
        }
    }
    if scores[best] == i64::MIN {
        // Unreachable with the fixed grids (e.g. −30 / −0.25 always passes).
        return Err(AwError::InvalidInput(
            "gap-penalty grid search: no grid point passed |open| >= 3 |extend|".into(),
        ));
    }
    let (o, e) = points[best];
    let grid = GapGrid {
        open: opens.iter().map(|&u| from_units(u as i64)).collect(),
        extend: extends.iter().map(|&u| from_units(u as i64)).collect(),
        sp: scores.chunks(extends.len()).map(<[i64]>::to_vec).collect(),
    };
    Ok((GapModel { open: o, extend: e }, grid))
}
