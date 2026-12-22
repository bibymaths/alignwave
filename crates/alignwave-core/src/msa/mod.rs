//! Multiple sequence alignment foundations.
//!
//! - [`Msa`]: equal-length gapped rows (`-` is the gap).
//! - [`Profile`] and [`ProfileScorer`]: column frequencies and a
//!   [`crate::CellScorer`] for profile-profile DP through the tiled engine.
//! - [`distance_matrix`]: `1 − identity` of every pairwise global alignment.
//! - [`build_tree`]: UPGMA or neighbour-joining guide trees ([`Tree`]).
//! - [`build`] / [`build_all`]: progressive, FFT-banded and library MSA
//!   builders merging profiles along the tree ([`Builder`], [`MergeStep`]).
//! - [`sp_score`] and [`best_of`]: sum-of-pairs score and the choice
//!   between builder results.
//! - [`refine`]: iterative refinement by random bipartition.
//! - [`gap_search`]: the gap-penalty grid search ([`GapGrid`]).
//! - [`consensus`] and [`conservation`]: per-column summaries.
//! - [`run_msa`]: the whole pipeline ([`MsaOptions`], [`MsaResult`]).

mod consensus;
mod distance;
mod driver;
mod fft_banded;
mod gapsearch;
mod library;
mod profile;
mod progressive;
mod refine;
mod sp;
mod steps;
mod tree;

pub use consensus::{consensus, conservation};
pub use distance::{distance_matrix, STAGE_DISTANCES};
pub use driver::{
    finish_msa, prepare_msa, run_msa, MsaOptions, MsaPrepared, MsaResult, STAGE_CONSENSUS,
    STAGE_TREE,
};
pub use fft_banded::{fft_band, fft_diagonal, fft_half_width, residue_signal, FFT_HALF_WIDTH};
pub use gapsearch::{
    gap_search, gap_search_parallelism, point_memory_estimate, reference_gaps, GapGrid,
    GAP_SEARCH_MEMORY_BUDGET, STAGE_GAP_SEARCH,
};
pub use library::{
    library_memory_estimate, library_memory_expected, library_memory_worst_case,
    library_recommended, merge_store_bytes, MergeScorer, RowBonus, LIBRARY_DEFAULT_MAX_BYTES,
    LIBRARY_ESTIMATE_MARGIN, STAGE_LIBRARY_PAIRS,
};
pub use profile::{Profile, ProfileScorer, GAP_SLOT, PROFILE_SLOTS};
pub use progressive::{build, build_all, merge_msas, MergeTask, MsaDp, StepwiseBuild, MSA_TILE};
pub(crate) use progressive::{replay_merges, Replayed};
pub use refine::{refine, REFINE_WORKERS, STAGE_REFINE};
pub use sp::sp_score;
pub use steps::{best_of, Builder, MergeStep};
pub use tree::{build_tree, Tree, TreeMethod, TreeNode};

use crate::{AwError, Result};

/// The gap character of MSA rows.
pub const GAP: u8 = b'-';

/// Error message for MSA inputs with fewer than two sequences.
pub(crate) const NEED_TWO: &str = "msa needs at least 2 sequences";

/// A multiple sequence alignment: one gapped row per sequence, all of the
/// same length, `-` for gaps.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Msa {
    pub ids: Vec<String>,
    pub rows: Vec<Vec<u8>>,
}

impl Msa {
    /// Alignment length: the number of columns (0 with no rows).
    pub fn len(&self) -> usize {
        self.rows.first().map_or(0, Vec::len)
    }

    /// Whether the alignment has no columns.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Number of sequences (rows).
    pub fn nseq(&self) -> usize {
        self.rows.len()
    }

    /// [`AwError::InvalidInput`] unless there is one id per row and all rows
    /// have the same length.
    pub fn validate(&self) -> Result<()> {
        if self.ids.len() != self.rows.len() {
            return Err(AwError::InvalidInput(format!(
                "msa has {} ids for {} rows",
                self.ids.len(),
                self.rows.len()
            )));
        }
        let len = self.len();
        for (id, r) in self.ids.iter().zip(&self.rows) {
            if r.len() != len {
                return Err(AwError::InvalidInput(format!(
                    "msa row '{id}' has length {}, expected {len}",
                    r.len()
                )));
            }
        }
        Ok(())
    }

    /// Row `i` with the gaps removed. Panics if `i >= nseq()`.
    pub fn ungapped(&self, i: usize) -> Vec<u8> {
        self.rows[i].iter().copied().filter(|&c| c != GAP).collect()
    }
}
