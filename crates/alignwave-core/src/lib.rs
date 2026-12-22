//! Core library for alignwave.

pub mod align;
pub mod alphabet;
pub mod analysis;
pub mod bundle;
pub mod dp;
pub mod error;
pub mod io;
pub mod msa;
pub mod plots;
pub mod progress;
pub mod scoring;

#[cfg(all(not(target_arch = "wasm32"), feature = "awry"))]
pub use align::AwrySeed;
pub use align::{
    align, anchored_align, best_chain, hirschberg, seeds, seeds_with_stats, AlignStats,
    AnchorPolicy, FmIndexSeed, PairwiseOptions, PairwiseResult, Seed, SeedIndex, SeedStats,
    WindowRun, MAX_MULTI_HIT_CELLS, STAGE_HIRSCHBERG,
};
pub use alphabet::{detect_alphabet, Alphabet};
pub use analysis::{
    compare_methods, conserved_blocks, residue_support, substitution_counts, Block, SupportReport,
    SupportRow,
};
pub use dp::{
    fill_tile, fill_tile_scalar, initial_left, initial_top, left_for, recompute_tile, run_forward,
    run_forward_masked, top_for, traceback, traceback_masked, Boundary, CellScorer,
    CheckpointStore, DirStore, DpProblem, ForwardSummary, FullMatrix, KernelKind, LcsScorer,
    MemStore, Mode, Op, Path, ResidueScorer, Resume, TileCells, TileCoords, TileGrid, TileMask,
    TileResult, TracebackWalk, NEG_INF,
};
pub use error::{AwError, Result, Warning, WARNING_CODES};
pub use io::{make_ids_unique, parse_fasta, read_fasta, SeqRecord};
pub use msa::{
    best_of, build_tree, distance_matrix, sp_score, Builder, MergeStep, Msa, Profile,
    ProfileScorer, Tree, TreeMethod, TreeNode, GAP_SLOT, PROFILE_SLOTS, STAGE_DISTANCES,
};
pub use progress::{NoProgress, ProgressEvent, ProgressSink};
pub use scoring::{
    check_score_range, default_matrix, from_units, matrix_warnings, to_units, GapModel, Lookup,
    SubstMatrix, MAX_GAP_UNITS, MAX_MATRIX_UNITS, MAX_SCORE_UNITS, SCALE,
};

/// Crate version, as recorded in result manifests.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
