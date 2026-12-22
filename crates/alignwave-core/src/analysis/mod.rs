//! Post-alignment analyses of a [`PairwiseResult`], ported from the Python
//! `alignment_tool/` of bibymaths/SequenceAligner (pinned at `ea13aea`):
//!
//! - [`conserved_blocks`]: gap-free runs of high identity
//!   (`fasta_utils.py` `contiguous_blocks`, `block_detection.py`).
//! - [`substitution_counts`]: aligned residue-pair counts
//!   (`substitution_analysis.py`).
//! - [`residue_support`]: the per-residue profile of `residue_profiles.py`.
//! - [`compare_methods`]: one summary row per alignment method
//!   (`comparison.py`).
//!
//! Coordinates are 0-based residue indices into the ungapped sequences.

mod blocks;
mod compare;
mod substitution;
mod support;

pub use blocks::{conserved_blocks, Block};
pub use compare::compare_methods;
pub use substitution::substitution_counts;
pub use support::{residue_support, SupportReport, SupportRow, LOCAL_SUPPORT_EXACT_CELLS};
#[cfg(any(test, feature = "testing"))]
#[doc(hidden)]
pub use support::{residue_support_traced, residue_support_with_limit, SupportTrace};

use crate::align::PairwiseResult;
use crate::dp::Op;

/// One alignment column with the residues it consumes and their 0-based
/// positions in the ungapped sequences (`ai`/`bj` are the positions of the
/// residues in this column, or of the next residue when it has none).
pub(crate) struct Column {
    pub op: Op,
    pub a: u8,
    pub b: u8,
    pub ai: usize,
    pub bj: usize,
}

/// The columns of `r`'s aligned region, in order.
pub(crate) fn columns(r: &PairwiseResult) -> Vec<Column> {
    let (mut ai, mut bj) = r.path.start;
    let mut out = Vec::with_capacity(r.path.ops.len());
    for (k, &op) in r.path.ops.iter().enumerate() {
        out.push(Column {
            op,
            a: r.aligned_a[k],
            b: r.aligned_b[k],
            ai,
            bj,
        });
        match op {
            Op::Diag => {
                ai += 1;
                bj += 1;
            }
            Op::Up => ai += 1,
            Op::Left => bj += 1,
        }
    }
    out
}
