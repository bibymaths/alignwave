//! Pairwise distance matrix for guide trees.

use super::NEED_TWO;
use crate::{
    AnchorPolicy, AwError, CheckpointStore, GapModel, KernelKind, MemStore, Mode, NoProgress,
    PairwiseOptions, ProgressEvent, ProgressSink, Result, SeqRecord, SubstMatrix,
};

/// Progress stage id of [`distance_matrix`].
pub const STAGE_DISTANCES: &str = "distances";

/// Symmetric `n × n` distances, 0 on the diagonal: for each pair `i < j`,
/// `1 − identities / length` of the global alignment of `seqs[i]` with
/// `seqs[j]` under `m` and `g` ([`crate::AlignStats`]; length 0 gives 0).
///
/// Follows upstream SequenceMSAligner's `computeDistanceMatrix`
/// (`src/main.cpp` at c56be4d, lines 1535–1566, identity at 1545–1561):
/// identity = byte-equal non-gap columns / compared columns,
/// `D = 1 − identity`. A pairwise global alignment has no gap-gap columns,
/// so upstream's "compared" is the alignment length.
///
/// Each pair runs [`crate::align()`]'s DP in [`Mode::Global`] with
/// `playback = false`, always on linear-space Hirschberg (never the
/// in-memory tiled path `align` takes for small no-playback runs: pairs
/// run in parallel, inside parallel gap-search points), anchoring `Off` (so
/// every pair is a full Hirschberg run, never anchored) and the `Auto`
/// kernel. An empty sequence is not aligned: its alignment is all
/// gaps, so the distance is 1 against a non-empty sequence and 0 against an
/// empty one.
///
/// With feature `native` the upper-triangle pairs run in parallel (rayon);
/// every pair is computed independently, so the result does not depend on
/// the thread count. Without it they run sequentially.
///
/// Progress: stage [`STAGE_DISTANCES`] with total = number of pairs and one
/// `Advance { n: 1 }` per pair (the per-pair alignments report nothing).
///
/// Errors: fewer than 2 sequences is
/// `InvalidInput("msa needs at least 2 sequences")`; bad gaps and other
/// [`crate::align()`] errors propagate.
pub fn distance_matrix(
    seqs: &[SeqRecord],
    m: &SubstMatrix,
    g: GapModel,
    progress: &dyn ProgressSink,
) -> Result<Vec<Vec<f64>>> {
    let n = seqs.len();
    if n < 2 {
        return Err(AwError::InvalidInput(NEED_TWO.into()));
    }
    let opts = PairwiseOptions {
        mode: Mode::Global,
        matrix: m.clone(),
        gaps: g,
        tile: 256,
        kernel: KernelKind::Auto,
        playback: false,
        anchoring: AnchorPolicy::Off,
        local_hits: 1,
    };
    let pairs: Vec<(usize, usize)> = (0..n)
        .flat_map(|i| (i + 1..n).map(move |j| (i, j)))
        .collect();
    progress.event(ProgressEvent::StageStart {
        id: STAGE_DISTANCES.into(),
        label: "pairwise distances".into(),
        total: pairs.len() as u64,
    });
    let one = |&(i, j): &(usize, usize)| -> Result<f64> {
        let d = pair_distance(&seqs[i], &seqs[j], &opts)?;
        progress.event(ProgressEvent::Advance {
            id: STAGE_DISTANCES.into(),
            n: 1,
        });
        Ok(d)
    };
    #[cfg(feature = "native")]
    let dists: Vec<f64> = {
        use rayon::prelude::*;
        pairs.par_iter().map(one).collect::<Result<_>>()?
    };
    #[cfg(not(feature = "native"))]
    let dists: Vec<f64> = pairs.iter().map(one).collect::<Result<_>>()?;
    let mut d = vec![vec![0.0; n]; n];
    for (&(i, j), &x) in pairs.iter().zip(&dists) {
        d[i][j] = x;
        d[j][i] = x;
    }
    progress.event(ProgressEvent::StageEnd {
        id: STAGE_DISTANCES.into(),
    });
    Ok(d)
}

fn pair_distance(a: &SeqRecord, b: &SeqRecord, opts: &PairwiseOptions) -> Result<f64> {
    if a.seq.is_empty() || b.seq.is_empty() {
        return Ok(if a.seq.len().max(b.seq.len()) == 0 {
            0.0
        } else {
            1.0
        });
    }
    // Hirschberg (Global, playback off, anchoring off) never asks for a
    // store.
    let store_for = |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
    let r = crate::align::pairwise::align_linear(a, b, opts, &store_for, &NoProgress)?;
    let s = r.stats;
    Ok(if s.length == 0 {
        0.0
    } else {
        1.0 - s.identities as f64 / s.length as f64
    })
}
