//! Conserved blocks.

use super::{columns, Column};
use crate::align::PairwiseResult;
use crate::dp::Op;
use crate::scoring::SubstMatrix;

/// Minimum length of a strong block in [`super::residue_support`].
pub(crate) const STRONG_MIN_LEN: usize = 5;
/// Identity fraction of a `high_identity` strong block: the default of
/// `identity_threshold` in `fasta_utils.py:230` (`contiguous_blocks`).
pub(crate) const STRONG_IDENTITY: f64 = 0.7;
/// Similarity fraction of a `conservative` strong block: the default of
/// `similarity_threshold`, `fasta_utils.py:231`.
pub(crate) const STRONG_SIMILARITY: f64 = 0.8;

/// A conserved block: a gap-free run of alignment columns.
///
/// `a_start` and `b_start` are 0-based residue indices into the ungapped
/// sequences. `len` counts alignment columns; a block has no gaps, so it is
/// also the number of residues in each sequence. `identity` is the fraction
/// of columns with equal residues.
#[derive(Debug, Clone, PartialEq)]
pub struct Block {
    pub a_start: usize,
    pub b_start: usize,
    pub len: usize,
    pub identity: f64,
}

/// A maximal gap-free run of columns.
pub(crate) struct Run {
    pub a_start: usize,
    pub b_start: usize,
    pub len: usize,
    pub identities: usize,
    /// Columns that are identical or score `>= 0` in the matrix.
    pub similar: usize,
}

/// Maximal runs of Diag columns, the blocks of `fasta_utils.contiguous_blocks`
/// (a run starts at the first column with no gap in either row and ends at
/// the next gap column or the end of the alignment; the length filter is the
/// caller's). Python's `_summarize_block` counts a column as similar when the
/// residues are equal or their substitution score is `>= 0` (a pair missing
/// from the matrix counts as 0, so as similar); `m = None` skips that.
pub(crate) fn runs(cols: &[Column], m: Option<&SubstMatrix>) -> Vec<Run> {
    let mut out: Vec<Run> = Vec::new();
    let mut open = false;
    for c in cols {
        if c.op != Op::Diag {
            open = false;
            continue;
        }
        if !open {
            out.push(Run {
                a_start: c.ai,
                b_start: c.bj,
                len: 0,
                identities: 0,
                similar: 0,
            });
            open = true;
        }
        let run = out.last_mut().expect("run just opened");
        run.len += 1;
        if c.a.eq_ignore_ascii_case(&c.b) {
            run.identities += 1;
            run.similar += 1;
        } else if m.is_some_and(|m| m.score(c.a, c.b) >= 0) {
            run.similar += 1;
        }
    }
    out
}

/// Conserved blocks of `r`: the maximal gap-free runs of columns that are at
/// least `min_len` long (default 5) and have an identity fraction of at least
/// `min_identity` (default 0.8), in alignment order.
///
/// Follows `fasta_utils.py:223` (`contiguous_blocks`: blocks are maximal
/// gap-free column runs, kept when `end - start >= min_block_length`) and
/// `fasta_utils.py:308` (`_summarize_block`: `frac_identity = identities /
/// length`, `high_identity` when `frac_identity >= identity_threshold`). Only
/// the `high_identity` class is returned here; the `conservative` class needs
/// a matrix and is used by [`super::residue_support`] for its strong-block
/// flag. The plan's 0.8 is used instead of Python's 0.7.
pub fn conserved_blocks(r: &PairwiseResult, min_len: usize, min_identity: f64) -> Vec<Block> {
    runs(&columns(r), None)
        .into_iter()
        .filter(|run| run.len >= min_len)
        .map(|run| Block {
            a_start: run.a_start,
            b_start: run.b_start,
            len: run.len,
            identity: run.identities as f64 / run.len as f64,
        })
        .filter(|b| b.identity >= min_identity)
        .collect()
}

/// `(a_start, len)` of every strong block: a run of at least
/// [`STRONG_MIN_LEN`] columns (`min_block_length=5`, `fasta_utils.py:229`)
/// that is `high_identity` (identity fraction `>= 0.7`) or `conservative`
/// (similarity fraction `>= 0.8`), the classes `residue_profiles.py:154-157`
/// accepts, classified as in `fasta_utils.py:_summarize_block` (lines
/// 308-380) with Python's default thresholds. These differ from the
/// [`conserved_blocks`] defaults (identity 0.8), so a residue can be in a
/// strong block without being in a conserved block.
pub(crate) fn strong_blocks(cols: &[Column], m: &SubstMatrix) -> Vec<(usize, usize)> {
    runs(cols, Some(m))
        .into_iter()
        .filter(|run| run.len >= STRONG_MIN_LEN)
        .filter(|run| {
            let len = run.len as f64;
            run.identities as f64 / len >= STRONG_IDENTITY
                || run.similar as f64 / len >= STRONG_SIMILARITY
        })
        .map(|run| (run.a_start, run.len))
        .collect()
}
