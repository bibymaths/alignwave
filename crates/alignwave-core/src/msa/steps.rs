//! Builder ids, merge records and the choice between builder results.

use super::{sp_score, Msa};
use crate::{GapModel, Path, SubstMatrix};

/// The three MSA builders (see [`super::build`]). The declaration order is
/// the tie order of [`best_of`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Builder {
    /// Profile-profile Global DP at every merge.
    Progressive,
    /// The same DP restricted to an FFT-seeded diagonal band.
    FftBanded,
    /// The same DP with a consistency-library bonus per cell.
    Library,
}

impl Builder {
    /// Run-id prefix and display name: `"progressive"`, `"fft"` or
    /// `"library"`.
    pub fn name(self) -> &'static str {
        match self {
            Builder::Progressive => "progressive",
            Builder::FftBanded => "fft",
            Builder::Library => "library",
        }
    }

    /// Progress stage id of this builder's merges: `msa.<name>`.
    pub fn stage(self) -> &'static str {
        match self {
            Builder::Progressive => "msa.progressive",
            Builder::FftBanded => "msa.fft",
            Builder::Library => "msa.library",
        }
    }
}

/// One profile merge of a builder.
#[derive(Debug, Clone, PartialEq)]
pub struct MergeStep {
    /// Position in the tree's [`super::Tree::merge_order`], from 0.
    pub index: usize,
    /// Tree node ids of the two merged children (the merged node's
    /// `children`).
    pub left: usize,
    pub right: usize,
    /// Columns of the left and right profile (the DP's `m` and `n`).
    pub left_len: usize,
    pub right_len: usize,
    /// The merge's DP score in reported units (internal / 4). This is the
    /// profile-DP objective, not the SP score of the merged MSA.
    pub score: f64,
    /// `"<builder name>-m<index>"`, e.g. `"progressive-m0"`: the id the
    /// merge's checkpoint store was requested with (with playback).
    pub run_id: String,
    /// The merge's DP path as the traceback gave it: profile lattice
    /// coordinates, `(0, 0)` to `(left_len, right_len)` (Global).
    pub path: Path,
    /// The diagonal band `(lo, hi)` on `j − i` of an FFT-banded merge
    /// ([`super::fft_band`]; the DP computed the tiles of
    /// [`crate::TileMask::band`]`(grid, lo, hi)`), `None` for an unbanded
    /// merge.
    pub band: Option<(i64, i64)>,
}

/// Run id of merge `index` of `builder`.
pub(crate) fn merge_run_id(builder: Builder, index: usize) -> String {
    format!("{}-m{index}", builder.name())
}

/// Pick the result with the highest [`sp_score`] under `m` and `g`.
///
/// Returns the winner and every result's SP score (quarter units) in input
/// order. Ties go to [`Builder::Progressive`], then to the [`Builder`]
/// declaration order (FftBanded before Library), wherever the results sit
/// in the input; equal builders tie to the earlier input. (Upstream's
/// selection, `src/main.cpp` at c56be4d lines 3651–3665, lets later methods
/// win ties with `>=`; the brief fixes ties to Progressive.)
///
/// Panics if `results` is empty.
#[allow(clippy::type_complexity)]
pub fn best_of(
    results: Vec<(Builder, Msa, Vec<super::MergeStep>)>,
    m: &SubstMatrix,
    g: GapModel,
) -> (Builder, Msa, Vec<MergeStep>, Vec<(Builder, i64)>) {
    assert!(!results.is_empty(), "best_of needs at least one result");
    let scores: Vec<(Builder, i64)> = results
        .iter()
        .map(|(b, msa, _)| (*b, sp_score(msa, m, g)))
        .collect();
    let mut best = 0;
    for (k, &(b, s)) in scores.iter().enumerate() {
        let (bb, bs) = scores[best];
        if s > bs || (s == bs && b < bb) {
            best = k;
        }
    }
    let (b, msa, steps) = results.into_iter().nth(best).expect("index in range");
    (b, msa, steps, scores)
}
