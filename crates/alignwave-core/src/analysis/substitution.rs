//! Substitution counts.

use super::columns;
use crate::align::PairwiseResult;
use crate::dp::Op;
use std::collections::BTreeMap;

/// Counts of aligned residue pairs `(a_res, b_res, count)`, sorted by
/// `(a_res, b_res)`. Only Diag columns count, identities included; gap
/// columns are excluded (`substitution_analysis.py:181-183` skips a pair when
/// either side is `-`, and `:180` upper-cases both rows, as done here).
///
/// Python then classifies pairs as identical / conservative / radical
/// (`:185-199`); that classification is left to the caller, who has the
/// matrix.
pub fn substitution_counts(r: &PairwiseResult) -> Vec<(u8, u8, usize)> {
    let mut counts: BTreeMap<(u8, u8), usize> = BTreeMap::new();
    for c in columns(r).iter().filter(|c| c.op == Op::Diag) {
        *counts
            .entry((c.a.to_ascii_uppercase(), c.b.to_ascii_uppercase()))
            .or_default() += 1;
    }
    counts.into_iter().map(|((a, b), n)| (a, b, n)).collect()
}
