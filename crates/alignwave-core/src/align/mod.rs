//! Pairwise alignment: the user-facing layer over the DP engine.
//!
//! - [`align`] runs one pair in any [`crate::Mode`] and returns a
//!   [`PairwiseResult`] (score, path, gapped rows, [`AlignStats`]).
//! - [`hirschberg`] is the linear-space global aligner used when
//!   `playback == false`; it returns exactly the tiled engine's path.
//! - Multi-hit local search (Waterman–Eggert) runs when
//!   [`PairwiseOptions::local_hits`] is above 1.
//! - [`anchored_align`] seeds with an FM-index ([`FmIndexSeed`]), chains the
//!   seeds ([`best_chain`]) and runs DP only between the anchors; [`align`]
//!   uses it per [`AnchorPolicy`].

mod anchor;
pub(crate) mod hirschberg;
mod multi_local;
pub(crate) mod pairwise;
mod seed_index;
mod stats;

pub use anchor::{
    anchored_align, best_chain, default_kmer, seeds, seeds_with_stats, Seed, SeedStats, WindowRun,
    AUTO_ANCHOR_CELLS, MAX_HITS_PER_KMER, MIN_CHAIN_COVERAGE_PCT,
};
#[cfg(any(test, feature = "testing"))]
#[doc(hidden)]
pub use hirschberg::hirschberg_leaf;
pub use hirschberg::{hirschberg, STAGE_HIRSCHBERG};
pub use multi_local::MAX_MULTI_HIT_CELLS;
#[cfg(any(test, feature = "testing"))]
#[doc(hidden)]
pub use pairwise::align_with_auto_threshold;
pub use pairwise::{
    align, check_full_range, mem_store_estimate, prepare, run_id as pairwise_run_id,
    PairwiseOptions, PairwiseResult, Prepared, NO_PLAYBACK_STORE_BUDGET,
};
#[cfg(all(not(target_arch = "wasm32"), feature = "awry"))]
pub use seed_index::AwrySeed;
pub use seed_index::{FmIndexSeed, SeedIndex};
pub use stats::AlignStats;

/// Whether [`align`] may anchor the DP on exact seed matches (see
/// [`anchored_align`]).
///
/// - `Auto` anchors Global and Lcs inputs when `m * n > 50_000_000_000`
///   ([`AUTO_ANCHOR_CELLS`]). It never anchors Local, which always runs the
///   full DP under `Auto`. In SemiGlobal mode above the threshold it runs
///   the full DP with warning `"anchoring_unsupported_mode"`.
/// - `Off` never anchors.
/// - `Force` always tries to anchor; it is the only policy that anchors
///   Local (SemiGlobal is [`crate::AwError::Unsupported`]).
///
/// When the anchor chain is too sparse, `Auto` and `Force` both fall back to
/// the full DP with warning `"anchoring_fallback"`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum AnchorPolicy {
    /// Anchor very large Global and Lcs inputs (above 5e10 cells).
    #[default]
    Auto,
    /// Never anchor.
    Off,
    /// Always try to anchor.
    Force,
}
