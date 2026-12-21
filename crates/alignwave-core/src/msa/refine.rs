//! Iterative refinement by random bipartition and profile realignment.

use super::progressive::{check_dp, check_gaps};
use super::{merge_msas, sp_score, Msa, MsaDp, GAP};
use crate::progress::{NoProgress, ProgressEvent, ProgressSink};
use crate::{GapModel, MemStore, Result, SubstMatrix};

/// Progress stage id of [`refine`].
pub const STAGE_REFINE: &str = "msa.refine";

/// Workers per refinement round, fixed so that the result does not depend on
/// the thread pool.
pub const REFINE_WORKERS: usize = 4;

/// SplitMix64 (Steele, Lea and Flood 2014; the constants of Vigna's
/// reference `splitmix64.c`). The in-crate PRNG of refinement.
#[derive(Debug, Clone)]
pub(crate) struct SplitMix64(u64);

impl SplitMix64 {
    pub(crate) fn new(seed: u64) -> SplitMix64 {
        SplitMix64(seed)
    }

    pub(crate) fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// A value in `0..bound` (`bound > 0`): the high 64 bits of
    /// `next_u64() · bound` (Lemire's multiply-shift, without rejection; the
    /// bias is below `bound / 2^64`).
    fn below(&mut self, bound: usize) -> usize {
        ((self.next_u64() as u128 * bound as u128) >> 64) as usize
    }

    /// Fisher–Yates shuffle, from the last element down.
    fn shuffle<T>(&mut self, v: &mut [T]) {
        for i in (1..v.len()).rev() {
            let j = self.below(i + 1);
            v.swap(i, j);
        }
    }
}

/// The rows `idx` of `msa` (in that order) with their all-gap columns
/// removed.
fn sub_msa(msa: &Msa, idx: &[usize]) -> Msa {
    let keep: Vec<usize> = (0..msa.len())
        .filter(|&c| idx.iter().any(|&r| msa.rows[r][c] != GAP))
        .collect();
    Msa {
        ids: idx.iter().map(|&r| msa.ids[r].clone()).collect(),
        rows: idx
            .iter()
            .map(|&r| keep.iter().map(|&c| msa.rows[r][c]).collect())
            .collect(),
    }
}

/// One worker's hill climb from `start` (SP `start_sp`): `iters` random
/// bipartitions, each realigned and kept if its SP is strictly higher.
/// Upstream `refine_msa_worker` (`src/main.cpp` at c56be4d, lines
/// 2500–2575).
fn worker(
    start: &Msa,
    start_sp: i64,
    iters: usize,
    rng: &mut SplitMix64,
    m: &SubstMatrix,
    g: GapModel,
    dp: MsaDp,
) -> Result<(Msa, i64)> {
    let mut best = start.clone();
    let mut best_sp = start_sp;
    let n = best.nseq();
    for _ in 0..iters {
        let mut idx: Vec<usize> = (0..n).collect();
        rng.shuffle(&mut idx);
        let (ia, ib) = idx.split_at(n / 2);
        let a = sub_msa(&best, ia);
        let b = sub_msa(&best, ib);
        // Upstream skips a split whose consensus is empty (line 2546).
        if a.is_empty() || b.is_empty() {
            continue;
        }
        let (merged, _, _) = merge_msas(&a, &b, m, g, dp, &MemStore::new(), &NoProgress)?;
        let mut rows = vec![Vec::new(); n];
        for (row, &r) in merged.rows.into_iter().zip(ia.iter().chain(ib)) {
            rows[r] = row;
        }
        let cand = Msa {
            ids: best.ids.clone(),
            rows,
        };
        let sp = sp_score(&cand, m, g);
        if sp > best_sp {
            best = cand;
            best_sp = sp;
        }
    }
    Ok((best, best_sp))
}

/// Iterative refinement of `msa`: `rounds` rounds of [`REFINE_WORKERS`]
/// workers, each running `iters` random-bipartition realignments from the
/// current best MSA. Returns the refined MSA and the best [`sp_score`] after
/// each round (`rounds` entries, non-decreasing; the last one is the SP of
/// the returned MSA).
///
/// Follows upstream SequenceMSAligner's `refine_msa_worker` and
/// `refine_msa` (`src/main.cpp` at c56be4d, lines 2500–2625; SP via
/// `calculate_sp_score` at 2508 and 2563, the driver calls it with 3
/// rounds of 10 iterations at line 3668):
///
/// - Iteration: shuffle the row indices, split them at `nseq / 2` (the
///   first half is side A), realign the two sides and keep the result only
///   if its SP is strictly higher than the worker's current best (upstream
///   lines 2510–2571). With two rows or fewer the worker returns its input
///   unchanged (upstream line 2504), so the trace is flat.
/// - Realignment (deviation, controller ruling R40): upstream aligns the
///   two sides' consensus sequences and projects the gaps back; alignwave
///   drops each side's all-gap columns and merges the two sub-MSAs with the
///   progressive profile DP of [`merge_msas`] (tile and kernel from `dp`;
///   unbanded, so the tile does not change the result), each merge with a private
///   [`MemStore`] (no checkpoint store is ever requested, no
///   [`super::MergeStep`] is recorded). A side with no columns left skips
///   the iteration. Ids and row order stay as in the input.
/// - Round: every worker starts from the current best; the best worker is
///   the one with the highest SP, ties to the lowest worker id, and it
///   replaces the current best only if its SP is strictly higher (upstream
///   lines 2611–2620).
///
/// Randomness: SplitMix64-based, no external crate. Worker `w` owns one
/// generator seeded with `seed.wrapping_add(w)` for the whole run; its
/// state carries over from round to round (so rounds draw different
/// splits). Upstream seeds `std::mt19937` from `random_device` per round
/// and thread; alignwave is deterministic instead.
///
/// Parallelism: with feature `native` the workers of a round run on rayon,
/// otherwise one after another. The worker count is fixed and every worker
/// is independent, so the result depends only on the input and `seed`,
/// not on the thread count.
///
/// Progress: stage [`STAGE_REFINE`] with total = `rounds` and one
/// `Advance { n: 1 }` per round.
///
/// Errors: [`crate::AwError::InvalidInput`] for an invalid MSA, gaps
/// outside `open <= extend <= 0` or tile 0; [`crate::AwError::Unsupported`]
/// for a kernel that cannot run here; merge errors propagate.
#[allow(clippy::too_many_arguments)]
pub fn refine(
    msa: Msa,
    rounds: usize,
    iters: usize,
    seed: u64,
    m: &SubstMatrix,
    g: GapModel,
    dp: MsaDp,
    progress: &dyn ProgressSink,
) -> Result<(Msa, Vec<i64>)> {
    msa.validate()?;
    check_gaps(g)?;
    check_dp(dp)?;
    let mut best_sp = sp_score(&msa, m, g);
    let mut best = msa;
    let mut rngs: Vec<SplitMix64> = (0..REFINE_WORKERS)
        .map(|w| SplitMix64::new(seed.wrapping_add(w as u64)))
        .collect();
    let mut trace = Vec::with_capacity(rounds);
    progress.event(ProgressEvent::StageStart {
        id: STAGE_REFINE.into(),
        label: "MSA refinement".into(),
        total: rounds as u64,
    });
    for _ in 0..rounds {
        if best.nseq() > 2 {
            let start = &best;
            let run = |rng: &mut SplitMix64| worker(start, best_sp, iters, rng, m, g, dp);
            #[cfg(feature = "native")]
            let results: Vec<Result<(Msa, i64)>> = {
                use rayon::prelude::*;
                rngs.par_iter_mut().map(run).collect()
            };
            #[cfg(not(feature = "native"))]
            let results: Vec<Result<(Msa, i64)>> = rngs.iter_mut().map(run).collect();
            let mut round_best: Option<(Msa, i64)> = None;
            for r in results {
                let (cand, sp) = r?;
                let better = match &round_best {
                    None => true,
                    Some((_, b)) => sp > *b,
                };
                if better {
                    round_best = Some((cand, sp));
                }
            }
            if let Some((cand, sp)) = round_best {
                if sp > best_sp {
                    best = cand;
                    best_sp = sp;
                }
            }
        }
        trace.push(best_sp);
        progress.event(ProgressEvent::Advance {
            id: STAGE_REFINE.into(),
            n: 1,
        });
    }
    progress.event(ProgressEvent::StageEnd {
        id: STAGE_REFINE.into(),
    });
    Ok((best, trace))
}
