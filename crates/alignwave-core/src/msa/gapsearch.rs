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

/// Memory the grid points of one [`gap_search`] may hold at once (8 GiB):
/// with feature `native` the number of points run in parallel is capped
/// at this budget over [`point_memory_estimate`].
pub const GAP_SEARCH_MEMORY_BUDGET: u64 = 8 << 30;

/// Bytes one grid point of [`gap_search`] is expected to hold at its peak:
/// `1 KiB` per input residue plus 16 MiB.
///
/// A point keeps no tile store: its distances and its progressive merges
/// run the linear-space global DP, and every merge's profile scorer holds
/// about 500 bytes per profile column on each side (32 slots of `i64`
/// pair sums for one side, 32 `f32` frequencies plus a sparse column list
/// for the other), with `O(n log m)` DP rows on top. 1 KiB per residue
/// covers that with margin; docs/benchmarks.md records measured peaks.
pub fn point_memory_estimate(seqs: &[SeqRecord]) -> u64 {
    let residues: u64 = seqs.iter().map(|s| s.seq.len() as u64).sum();
    residues.saturating_mul(1024).saturating_add(16 << 20)
}

/// Points of [`gap_search`] run at once with feature `native`: the rayon
/// pool's thread count, capped at [`GAP_SEARCH_MEMORY_BUDGET`] over
/// `per_point` bytes, at least 1.
pub fn gap_search_parallelism(threads: usize, per_point: u64) -> usize {
    let fit = (GAP_SEARCH_MEMORY_BUDGET / per_point.max(1)).max(1);
    threads
        .max(1)
        .min(usize::try_from(fit).unwrap_or(usize::MAX))
}

/// The scored grid of a [`gap_search`].
///
/// Both score tables are `open.len() x extend.len()`, quarter units, and
/// hold `i64::MIN` for a point upstream's sanity check skips
/// (`|open| < 3 · |extend|`).
#[derive(Debug, Clone, PartialEq)]
pub struct GapGrid {
    /// Gap-open values, ascending (outer loop).
    pub open: Vec<f64>,
    /// Gap-extend values, ascending (inner loop).
    pub extend: Vec<f64>,
    /// `sp_ref[o][e]`: SP score of the progressive MSA built with
    /// `open[o]`, `extend[e]`, scored under [`GapGrid::ref_gaps`]. The
    /// search picks the highest (deviation 8).
    pub sp_ref: Vec<Vec<i64>>,
    /// `sp_self[o][e]`: SP score of the same MSA under its own gaps
    /// `open[o]`, `extend[e]` (upstream's score; not used for the choice).
    pub sp_self: Vec<Vec<i64>>,
    /// The reference gap model every candidate MSA is scored under.
    pub ref_gaps: GapModel,
}

/// Reference gap models of the built-in matrices, alignwave
/// [`GapModel`] values `(open, extend)` in reported units: for the
/// protein matrices the NCBI BLAST+ `blastp` default gap costs of each
/// matrix, for EDNAFULL the EMBOSS `needle` defaults (gap open 10, gap
/// extend 0.5); see docs/formats.md, deviation 8. They are used literally
/// as alignwave's `open` (first gap residue) and `extend`.
const REFERENCE_GAPS: [(&str, f64, f64); 9] = [
    ("BLOSUM62", -11.0, -1.0),
    ("EDNAFULL", -10.0, -0.5),
    ("BLOSUM45", -15.0, -2.0),
    ("BLOSUM50", -13.0, -2.0),
    ("BLOSUM80", -10.0, -1.0),
    ("BLOSUM90", -10.0, -1.0),
    ("PAM30", -9.0, -1.0),
    ("PAM70", -10.0, -1.0),
    ("PAM250", -14.0, -2.0),
];

/// The reference gap model of [`gap_search`] for matrix `m`, looked up by
/// [`SubstMatrix::name`] (exact, upper case, as [`SubstMatrix::builtin`]
/// names them): BLOSUM62 −11/−1, EDNAFULL −10/−0.5, BLOSUM45 −15/−2,
/// BLOSUM50 −13/−2, BLOSUM80 −10/−1, BLOSUM90 −10/−1, PAM30 −9/−1,
/// PAM70 −10/−1, PAM250 −14/−2 (NCBI `blastp` defaults; EDNAFULL: EMBOSS
/// `needle` defaults). `None` for any other
/// matrix (PAM40, PAM120, PAM200, a matrix file, [`SubstMatrix::simple`]).
pub fn reference_gaps(m: &SubstMatrix) -> Option<GapModel> {
    REFERENCE_GAPS
        .iter()
        .find(|(n, _, _)| *n == m.name)
        .map(|&(_, o, e)| GapModel {
            open: (o * 4.0) as i32,
            extend: (e * 4.0) as i32,
        })
}

/// `explicit`, else [`reference_gaps`] of `m`, else `InvalidInput`
/// ("no reference gap model for matrix NAME; pass ref_gaps (--ref-gaps
/// OPEN,EXTEND)").
pub(crate) fn resolve_ref_gaps(m: &SubstMatrix, explicit: Option<GapModel>) -> Result<GapModel> {
    explicit.or_else(|| reference_gaps(m)).ok_or_else(|| {
        AwError::InvalidInput(format!(
            "no reference gap model for matrix {}; pass ref_gaps (--ref-gaps OPEN,EXTEND)",
            m.name
        ))
    })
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

/// One grid point (upstream lines 3264–3333): distances under `g`, a
/// UPGMA tree, the progressive MSA along it; its SP under `rg` and under
/// `g`.
fn score_point(
    seqs: &[SeqRecord],
    m: &SubstMatrix,
    g: GapModel,
    rg: GapModel,
    dp: MsaDp,
) -> Result<(i64, i64)> {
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
    Ok((sp_score(&msa, m, rg), sp_score(&msa, m, g)))
}

/// Choose gap penalties for `seqs` by grid search, following the procedure
/// of upstream SequenceMSAligner's `find_optimal_gap_penalties`
/// (`src/main.cpp` at c56be4d, lines 3171–3359), except for the score the
/// choice is made on (deviation 8 below) and the SP gap rounding
/// (deviation 7).
///
/// Grid ([`GapGrid`]): protein open −30..=−6 step 2 × extend −5..=−0.25
/// step 0.25 (13 × 20); DNA and RNA open −25..=−5 step 2 × extend
/// −4..=−0.25 step 0.25 (11 × 16). Values come from integer quarter steps,
/// so they are exact multiples of 0.25, and every point has
/// `open <= extend`.
///
/// Each point `(open, extend)` is one [`GapModel`] with exactly those
/// values. Upstream's sanity check skips points with
/// `|open| < 3 · |extend|` (lines 3259–3262); they score `i64::MIN`.
/// Every other point runs upstream's steps (lines 3264–3333):
/// [`distance_matrix`] under the point's gaps, a [`TreeMethod::Upgma`]
/// tree (upstream always uses
/// UPGMA here) and the [`Builder::Progressive`] MSA ([`build`] with `dp`
/// and no playback: unbanded merges without playback run the linear-space
/// global DP, which gives the tiled engine's exact path, so the tile does
/// not change the result). Each candidate MSA gets two [`sp_score`]s (exact, deviation 7):
/// `sp_ref` under the reference gap model and `sp_self` under the point's
/// own gaps. Scores are compared raw, without normalisation, as upstream
/// does.
///
/// Reference model (deviation 8): upstream scores each point's MSA under
/// that point's own gaps, so milder gaps always score higher and its
/// search always picks the mildest corner of the grid. alignwave scores
/// every candidate under one fixed reference [`GapModel`]: `ref_gaps` when
/// given, else [`reference_gaps`] of `m` (NCBI `blastp` defaults for the
/// protein matrices, e.g. BLOSUM62 −11/−1; EMBOSS `needle` defaults for
/// EDNAFULL, −10/−0.5). The reference model only
/// scores; each MSA is still built under its own point's gaps.
///
/// SP gap scoring (deviation 7): upstream's `calculate_sp_score` rounds the
/// gap penalties to integers (`std::round`, `src/main.cpp` lines
/// 1315–1316), so it scores extend −0.25 as 0 and −0.5 … −1.25 as −1.
/// alignwave's [`sp_score`] charges the exact quarter-unit penalties, so
/// grid scores, and possibly the chosen point, can differ from upstream's.
///
/// Choice: the highest `sp_ref`; ties go to the first point in grid order
/// (open is the outer loop, extend the inner), as upstream's strict `>`
/// scan over the row-major results (lines 3337–3345).
///
/// Gap semantics (deviation 2): upstream charges `gap_open + gap_extend` for
/// a gap's first residue, alignwave's [`GapModel`] charges `open`. The grid
/// values are used as alignwave's `open` and `extend` directly, so the
/// chosen model is valid input for every alignwave entry point.
///
/// With feature `native` the points run in parallel (rayon), at most
/// [`gap_search_parallelism`] at once (the rayon threads, capped by
/// [`GAP_SEARCH_MEMORY_BUDGET`] over [`point_memory_estimate`]); each point
/// is independent and deterministic, so the result does not depend on the
/// thread count. A point holds no tile store (see above), so its memory
/// grows with the input length, not with the DP's `m x n`.
///
/// Progress: stage [`STAGE_GAP_SEARCH`] with total = number of points and one
/// `Advance { n: 1 }` per point (skipped points included).
///
/// Errors: fewer than 2 sequences is
/// `InvalidInput("msa needs at least 2 sequences")`; no `ref_gaps` for a
/// matrix without a reference model is `InvalidInput("no reference gap
/// model for matrix NAME; pass ref_gaps (--ref-gaps OPEN,EXTEND)")`; tile 0 is
/// `InvalidInput`, a kernel that cannot run here `Unsupported`; errors of
/// the first failing point in grid order propagate.
pub fn gap_search(
    seqs: &[SeqRecord],
    alpha: Alphabet,
    m: &SubstMatrix,
    ref_gaps: Option<GapModel>,
    dp: MsaDp,
    progress: &dyn ProgressSink,
) -> Result<(GapModel, GapGrid)> {
    if seqs.len() < 2 {
        return Err(AwError::InvalidInput(NEED_TWO.into()));
    }
    let rg = resolve_ref_gaps(m, ref_gaps)?;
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
    let one = |&(o, e): &(i32, i32)| -> Result<(i64, i64)> {
        let r = if o.abs() < 3 * e.abs() {
            Ok((i64::MIN, i64::MIN))
        } else {
            score_point(seqs, m, GapModel { open: o, extend: e }, rg, dp)
        };
        progress.event(ProgressEvent::Advance {
            id: STAGE_GAP_SEARCH.into(),
            n: 1,
        });
        r
    };
    #[cfg(feature = "native")]
    let scores: Vec<Result<(i64, i64)>> = {
        use rayon::prelude::*;
        let threads = rayon::current_num_threads();
        let par = gap_search_parallelism(threads, point_memory_estimate(seqs));
        if par >= threads {
            points.par_iter().map(one).collect()
        } else {
            // A smaller pool bounds the points held at once; if it cannot
            // start, run the points one after the other.
            match rayon::ThreadPoolBuilder::new().num_threads(par).build() {
                Ok(pool) => pool.install(|| points.par_iter().map(one).collect()),
                Err(_) => points.iter().map(one).collect(),
            }
        }
    };
    #[cfg(not(feature = "native"))]
    let scores: Vec<Result<(i64, i64)>> = points.iter().map(one).collect();
    // The first error in grid order, whatever the thread schedule.
    let scores: Vec<(i64, i64)> = scores.into_iter().collect::<Result<_>>()?;
    let (sp_ref, sp_self): (Vec<i64>, Vec<i64>) = scores.into_iter().unzip();
    progress.event(ProgressEvent::StageEnd {
        id: STAGE_GAP_SEARCH.into(),
    });

    let mut best = 0;
    for (k, &s) in sp_ref.iter().enumerate() {
        if s > sp_ref[best] {
            best = k;
        }
    }
    if sp_ref[best] == i64::MIN {
        // Unreachable with the fixed grids (e.g. −30 / −0.25 always passes).
        return Err(AwError::InvalidInput(
            "gap-penalty grid search: no grid point passed |open| >= 3 |extend|".into(),
        ));
    }
    let (o, e) = points[best];
    let grid = GapGrid {
        open: opens.iter().map(|&u| from_units(u as i64)).collect(),
        extend: extends.iter().map(|&u| from_units(u as i64)).collect(),
        sp_ref: sp_ref.chunks(extends.len()).map(<[i64]>::to_vec).collect(),
        sp_self: sp_self.chunks(extends.len()).map(<[i64]>::to_vec).collect(),
        ref_gaps: rg,
    };
    Ok((GapModel { open: o, extend: e }, grid))
}
