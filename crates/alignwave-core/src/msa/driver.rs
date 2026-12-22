//! The MSA driver: gaps, distances, tree, builders, refinement, consensus.

use super::gapsearch::resolve_ref_gaps;
use super::progressive::check_dp;
use super::{
    best_of, build, build_tree, consensus, conservation, distance_matrix, gap_search, refine,
    sp_score, Builder, GapGrid, MergeStep, Msa, MsaDp, Tree, TreeMethod, GAP, MSA_TILE, NEED_TWO,
};
use crate::progress::{ProgressEvent, ProgressSink};
use crate::{
    default_matrix, from_units, Alphabet, AwError, CheckpointStore, GapModel, KernelKind, Result,
    SeqRecord, SubstMatrix, Warning,
};

/// Progress stage id of the guide-tree step of [`run_msa`].
pub const STAGE_TREE: &str = "msa.tree";
/// Progress stage id of the consensus / conservation step of [`run_msa`].
pub const STAGE_CONSENSUS: &str = "msa.consensus";

/// Options of [`run_msa`].
#[derive(Debug, Clone)]
pub struct MsaOptions {
    /// Chooses the gap-search grid (DNA and RNA share one).
    pub alphabet: Alphabet,
    pub matrix: SubstMatrix,
    /// Gap penalties; `None` runs [`gap_search`].
    pub gaps: Option<GapModel>,
    /// Reference gap model the grid search scores every candidate under
    /// (deviation 8); `None` uses [`super::reference_gaps`] of `matrix`.
    /// Only read when `gaps` is `None`; then a matrix without a reference
    /// model needs it (`InvalidInput` otherwise).
    pub ref_gaps: Option<GapModel>,
    pub tree: TreeMethod,
    /// Builders to run, treated as a set: order and duplicates do not matter.
    /// Must not be empty.
    pub builders: Vec<Builder>,
    pub refine_rounds: usize,
    pub refine_iters: usize,
    pub seed: u64,
    /// Tile side of every profile merge (builders, gap search, refinement);
    /// must be > 0. Progressive and Library output, and refinement, do not
    /// depend on it; FFT-banded output does (whole tiles outside the band
    /// are skipped, see [`MSA_TILE`]). The pairwise distances and library
    /// pairs run linear-space Hirschberg, which has no tiles.
    pub tile: usize,
    /// Kernel of every profile merge. Every available kernel gives the same
    /// result; one that cannot run here is `Unsupported` (checked before
    /// any work). The distances and library pairs (Hirschberg) pick the best
    /// available kernel themselves, with the same result for any kernel.
    pub kernel: KernelKind,
    /// Passed through to [`build`]: per-merge checkpoint stores from
    /// `store_for`.
    pub playback: bool,
}

impl MsaOptions {
    /// Defaults for `alphabet`: its default built-in matrix
    /// ([`default_matrix`]), gap search (`gaps: None`) under that matrix's
    /// reference gap model (`ref_gaps: None`), UPGMA (upstream's
    /// guide tree), all three builders, 3 refinement rounds of 10 iterations
    /// (upstream line 3668), seed 42, tile [`MSA_TILE`], `Auto` kernel, no
    /// playback.
    pub fn new(alphabet: Alphabet) -> Result<MsaOptions> {
        Ok(MsaOptions {
            alphabet,
            matrix: SubstMatrix::builtin(default_matrix(alphabet))?,
            gaps: None,
            ref_gaps: None,
            tree: TreeMethod::Upgma,
            builders: vec![Builder::Progressive, Builder::FftBanded, Builder::Library],
            refine_rounds: 3,
            refine_iters: 10,
            seed: 42,
            tile: MSA_TILE,
            kernel: KernelKind::Auto,
            playback: false,
        })
    }
}

/// Everything [`run_msa`] produces.
#[derive(Debug, Clone, PartialEq)]
pub struct MsaResult {
    /// The final (refined) MSA, rows in input order.
    pub msa: Msa,
    pub tree: Tree,
    /// `tree.to_newick(ids)` with the input ids.
    pub newick: String,
    /// [`distance_matrix`] under the chosen gaps.
    pub distances: Vec<Vec<f64>>,
    /// `identity[i][j]`: identical residue columns / columns where row `i`
    /// or row `j` has a residue, from the final MSA; 1 on the diagonal, 0
    /// for a pair with no such columns.
    pub identity: Vec<Vec<f64>>,
    /// The gaps used (given or chosen by the grid search).
    pub gaps: GapModel,
    /// The grid, when [`gap_search`] ran.
    pub grid: Option<GapGrid>,
    /// SP score (quarter units) of each builder's MSA, in [`Builder`]
    /// order.
    pub builder_scores: Vec<(Builder, i64)>,
    pub chosen: Builder,
    /// Best SP after each refinement round ([`refine`]).
    pub refine_trace: Vec<i64>,
    /// The chosen builder's merges.
    pub steps: Vec<MergeStep>,
    pub consensus: Vec<u8>,
    pub conservation: Vec<(f64, f64)>,
    pub warnings: Vec<Warning>,
    /// The kernel every profile merge ran: `opts.kernel` resolved once
    /// (never `Auto`).
    pub kernel: KernelKind,
}

/// Percent identity matrix of the final MSA (controller ruling R41).
fn identity_matrix(msa: &Msa) -> Vec<Vec<f64>> {
    let n = msa.nseq();
    let mut id = vec![vec![0.0; n]; n];
    for i in 0..n {
        id[i][i] = 1.0;
        for j in i + 1..n {
            let (mut same, mut cols) = (0usize, 0usize);
            for (&x, &y) in msa.rows[i].iter().zip(&msa.rows[j]) {
                if x != GAP || y != GAP {
                    cols += 1;
                    same += (x == y) as usize;
                }
            }
            let v = if cols == 0 {
                0.0
            } else {
                same as f64 / cols as f64
            };
            id[i][j] = v;
            id[j][i] = v;
        }
    }
    id
}

/// Run the whole MSA pipeline on `seqs`.
///
/// Follows upstream SequenceMSAligner's driver (`src/main.cpp` at c56be4d,
/// lines 3552–3674):
///
/// 1. Validate: fewer than 2 sequences is
///    `InvalidInput("msa needs at least 2 sequences")`; empty
///    `opts.builders`, `opts.gaps == None` with no `opts.ref_gaps` for a
///    matrix without a reference gap model, a duplicate sequence id (named
///    in the message; FASTA reading does not rename duplicates, call
///    [`crate::make_ids_unique`] first) and `opts.tile == 0` are
///    `InvalidInput`; a kernel that cannot
///    run here is `Unsupported`. `opts.tile` and `opts.kernel` go to every
///    profile merge ([`MsaDp`]).
/// 2. Gaps: `opts.gaps`, or [`gap_search`] with `opts.ref_gaps` when
///    `None` (upstream lines 3552–3565); a grid search adds warning
///    `gap_search` naming the chosen open and extend and the reference
///    model.
/// 3. [`distance_matrix`] under the gaps and [`build_tree`] with
///    `opts.tree` (upstream 3569–3572; upstream always uses UPGMA, here the
///    method is an option). Progress stage [`STAGE_TREE`].
/// 4. Builders: [`build`] for each builder in the set `opts.builders`, in
///    [`Builder`] order (concurrently with feature `native`), with
///    `store_for` and `opts.playback` (upstream 3616–3649). The only calls
///    to `store_for` are these builders' merges.
/// 5. [`best_of`]: highest SP, ties to Progressive (upstream 3651–3666
///    lets later methods win ties; the brief fixes ties to Progressive).
/// 6. [`refine`] with `opts.refine_rounds`, `opts.refine_iters`,
///    `opts.seed` (upstream 3668). If the final SP is not above the chosen
///    builder's (and `refine_rounds > 0`), warning `refine_no_improvement`.
/// 7. Identity matrix of the final MSA, [`consensus`] and [`conservation`]
///    (progress stage [`STAGE_CONSENSUS`]).
///
/// `MsaResult.steps` holds only the chosen builder's merges; refinement
/// records none. [`SeqRecord`] carries no warnings, so `warnings` holds only
/// the driver's own: the matrix warnings of the inputs
/// ([`crate::matrix_warnings`]) first, then `gap_search` and
/// `refine_no_improvement`.
///
/// Errors: as above; errors of every stage propagate.
pub fn run_msa(
    seqs: Vec<SeqRecord>,
    opts: &MsaOptions,
    store_for: &(dyn Fn(&str) -> Result<Box<dyn CheckpointStore>> + Sync),
    progress: &dyn ProgressSink,
) -> Result<MsaResult> {
    let prep = prepare_msa(seqs, opts, progress)?;
    let run = |&b: &Builder| {
        build(
            b,
            &prep.seqs,
            &prep.tree,
            &opts.matrix,
            prep.gaps,
            prep.dp,
            store_for,
            opts.playback,
            progress,
        )
        .map(|(a, s)| (b, a, s))
    };
    #[cfg(feature = "native")]
    let results: Vec<Result<(Builder, Msa, Vec<MergeStep>)>> = {
        use rayon::prelude::*;
        prep.builders.par_iter().map(run).collect()
    };
    #[cfg(not(feature = "native"))]
    let results: Vec<Result<(Builder, Msa, Vec<MergeStep>)>> =
        prep.builders.iter().map(run).collect();
    let results = results.into_iter().collect::<Result<Vec<_>>>()?;
    finish_msa(prep, results, opts, progress)
}

/// Steps 1–3 of [`run_msa`] (validation, gaps, distances and tree), for a
/// caller that runs the builders itself (the browser drives every merge's
/// tiles through its worker pool, see [`super::StepwiseBuild`]).
/// [`finish_msa`] does the rest. Errors and progress as [`run_msa`].
#[derive(Debug, Clone, PartialEq)]
pub struct MsaPrepared {
    /// The input sequences (ids checked to be unique).
    pub seqs: Vec<SeqRecord>,
    /// `opts.builders` as a set, in [`Builder`] order.
    pub builders: Vec<Builder>,
    /// The gaps every builder must use.
    pub gaps: GapModel,
    /// The grid, when [`gap_search`] ran.
    pub grid: Option<GapGrid>,
    pub distances: Vec<Vec<f64>>,
    pub tree: Tree,
    /// Tile and resolved kernel of every merge (never `Auto`).
    pub dp: MsaDp,
    /// The driver's warnings so far.
    pub warnings: Vec<Warning>,
}

/// Steps 1–3 of [`run_msa`]; see [`MsaPrepared`].
pub fn prepare_msa(
    seqs: Vec<SeqRecord>,
    opts: &MsaOptions,
    progress: &dyn ProgressSink,
) -> Result<MsaPrepared> {
    if seqs.len() < 2 {
        return Err(AwError::InvalidInput(NEED_TWO.into()));
    }
    let mut builders = opts.builders.clone();
    builders.sort();
    builders.dedup();
    if builders.is_empty() {
        return Err(AwError::InvalidInput(
            "msa needs at least one builder".into(),
        ));
    }
    let mut seen = std::collections::HashSet::new();
    if let Some(dup) = seqs.iter().find(|s| !seen.insert(s.id.as_str())) {
        return Err(AwError::InvalidInput(format!(
            "duplicate sequence id '{}'",
            dup.id
        )));
    }
    let dp = MsaDp {
        tile: opts.tile,
        kernel: opts.kernel,
    };
    check_dp(dp)?;
    if opts.gaps.is_none() {
        resolve_ref_gaps(&opts.matrix, opts.ref_gaps)?;
    }
    let kernel = opts.kernel.resolve()?;
    let dp = MsaDp {
        tile: dp.tile,
        kernel,
    };
    let m = &opts.matrix;
    let refs: Vec<&SeqRecord> = seqs.iter().collect();
    let mut warnings = crate::matrix_warnings(&refs, m);

    let (gaps, grid) = match opts.gaps {
        Some(g) => (g, None),
        None => {
            let (g, grid) = gap_search(&seqs, opts.alphabet, m, opts.ref_gaps, dp, progress)?;
            warnings.push(Warning {
                code: "gap_search",
                message: format!(
                    "gap penalties chosen by grid search: open {}, extend {} \
                     (candidates scored under reference gaps open {}, extend {})",
                    from_units(g.open as i64),
                    from_units(g.extend as i64),
                    from_units(grid.ref_gaps.open as i64),
                    from_units(grid.ref_gaps.extend as i64)
                ),
            });
            (g, Some(grid))
        }
    };

    let distances = distance_matrix(&seqs, m, gaps, progress)?;
    progress.event(ProgressEvent::StageStart {
        id: STAGE_TREE.into(),
        label: "guide tree".into(),
        total: 1,
    });
    let tree = build_tree(&distances, opts.tree)?;
    progress.event(ProgressEvent::Advance {
        id: STAGE_TREE.into(),
        n: 1,
    });
    progress.event(ProgressEvent::StageEnd {
        id: STAGE_TREE.into(),
    });
    Ok(MsaPrepared {
        seqs,
        builders,
        gaps,
        grid,
        distances,
        tree,
        dp,
        warnings,
    })
}

/// Steps 5–7 of [`run_msa`] (best of the builders, refinement, identity,
/// consensus) on `prep` and the builders' results: one
/// `(builder, msa, steps)` per builder of `prep.builders`, as [`build`]
/// returns them (any order). `opts` must be the options `prep` was made
/// with. Errors: `InvalidInput` when `results` do not hold exactly one
/// result per prepared builder; refinement errors propagate.
pub fn finish_msa(
    prep: MsaPrepared,
    results: Vec<(Builder, Msa, Vec<MergeStep>)>,
    opts: &MsaOptions,
    progress: &dyn ProgressSink,
) -> Result<MsaResult> {
    let mut got: Vec<Builder> = results.iter().map(|r| r.0).collect();
    got.sort();
    if got != prep.builders {
        return Err(AwError::InvalidInput(format!(
            "msa finish needs one result per builder {:?}, got {:?}",
            prep.builders, got
        )));
    }
    let mut results = results;
    results.sort_by_key(|r| r.0);
    let MsaPrepared {
        seqs,
        gaps,
        grid,
        distances,
        tree,
        dp,
        mut warnings,
        ..
    } = prep;
    let m = &opts.matrix;
    let kernel = dp.kernel;
    let (chosen, msa, steps, builder_scores) = best_of(results, m, gaps);
    let start_sp = sp_score(&msa, m, gaps);

    let (msa, refine_trace) = refine(
        msa,
        opts.refine_rounds,
        opts.refine_iters,
        opts.seed,
        m,
        gaps,
        dp,
        progress,
    )?;
    if opts.refine_rounds > 0 && refine_trace.last().is_some_and(|&s| s <= start_sp) {
        warnings.push(Warning {
            code: "refine_no_improvement",
            message: format!(
                "refinement did not improve the SP score ({} after {} rounds)",
                from_units(start_sp),
                opts.refine_rounds
            ),
        });
    }

    progress.event(ProgressEvent::StageStart {
        id: STAGE_CONSENSUS.into(),
        label: "consensus and conservation".into(),
        total: 1,
    });
    let identity = identity_matrix(&msa);
    let cons = consensus(&msa);
    let cser = conservation(&msa);
    progress.event(ProgressEvent::Advance {
        id: STAGE_CONSENSUS.into(),
        n: 1,
    });
    progress.event(ProgressEvent::StageEnd {
        id: STAGE_CONSENSUS.into(),
    });

    let ids: Vec<String> = seqs.iter().map(|s| s.id.clone()).collect();
    Ok(MsaResult {
        newick: tree.to_newick(&ids),
        msa,
        tree,
        distances,
        identity,
        gaps,
        grid,
        builder_scores,
        chosen,
        refine_trace,
        steps,
        consensus: cons,
        conservation: cser,
        warnings,
        kernel,
    })
}
