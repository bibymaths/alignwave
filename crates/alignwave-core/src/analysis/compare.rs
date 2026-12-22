//! Method comparison.

use crate::align::{AlignStats, PairwiseResult};
use crate::dp::Mode;

/// Lower-case mode name: `"global" | "local" | "semiglobal" | "lcs"`.
fn mode_name(m: Mode) -> &'static str {
    match m {
        Mode::Global => "global",
        Mode::Local => "local",
        Mode::SemiGlobal => "semiglobal",
        Mode::Lcs => "lcs",
    }
}

/// One `(mode, stats, score)` row per result, in input order.
///
/// `comparison.py` compares residue participation across the global, local
/// and LCS alignments (`assign_participation_categories`, lines 21-85); the
/// per-method summary here is the part of that comparison a single result
/// can provide: its statistics and score.
pub fn compare_methods(results: &[PairwiseResult]) -> Vec<(String, AlignStats, f64)> {
    results
        .iter()
        .map(|r| (mode_name(r.mode).to_string(), r.stats.clone(), r.score))
        .collect()
}
