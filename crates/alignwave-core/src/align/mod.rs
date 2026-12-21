//! Pairwise alignment: the user-facing layer over the DP engine.
//!
//! - [`align`] runs one pair in any [`crate::Mode`] and returns a
//!   [`PairwiseResult`] (score, path, gapped rows, [`AlignStats`]).
//! - [`hirschberg`] is the linear-space global aligner used when
//!   `playback == false`; it returns exactly the tiled engine's path.
//! - Multi-hit local search (Waterman–Eggert) runs when
//!   [`PairwiseOptions::local_hits`] is above 1.

mod hirschberg;
mod multi_local;
mod pairwise;
mod stats;

#[cfg(any(test, feature = "testing"))]
#[doc(hidden)]
pub use hirschberg::hirschberg_leaf;
pub use hirschberg::{hirschberg, STAGE_HIRSCHBERG};
pub use multi_local::MAX_MULTI_HIT_CELLS;
pub use pairwise::{align, PairwiseOptions, PairwiseResult};
pub use stats::AlignStats;

/// Whether [`align`] may anchor the DP on exact seed matches.
///
/// Anchoring is not implemented yet (it arrives with the seed index), so
/// for now:
/// - `Auto` behaves exactly like `Off`: the full DP runs.
/// - `Off` never anchors.
/// - `Force` is refused with
///   [`crate::AwError::Unsupported`]`("anchoring not available yet")`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum AnchorPolicy {
    /// Anchor when it is expected to pay off (currently: never).
    #[default]
    Auto,
    /// Never anchor.
    Off,
    /// Always anchor (currently an error).
    Force,
}
