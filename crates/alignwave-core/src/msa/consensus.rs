//! Column consensus and conservation of an MSA.

use super::{Msa, GAP};

/// Per column: (count of each residue byte, number of gaps).
fn column_counts(msa: &Msa, col: usize) -> ([u32; 256], usize) {
    let mut counts = [0u32; 256];
    let mut gaps = 0;
    for row in &msa.rows {
        match row[col] {
            GAP => gaps += 1,
            c => counts[c as usize] += 1,
        }
    }
    (counts, gaps)
}

/// The most frequent residue and its count (lowest byte on ties); `None`
/// for an all-gap column.
fn top_residue(counts: &[u32; 256]) -> Option<(u8, u32)> {
    let mut best: Option<(u8, u32)> = None;
    for (b, &c) in counts.iter().enumerate() {
        if c > best.map_or(0, |x| x.1) {
            best = Some((b as u8, c));
        }
    }
    best
}

/// Consensus row: per column the most frequent residue, or `-` when gaps are
/// a strict majority of the rows (`2 · gaps > nseq`).
///
/// Ties between residues go to the lowest byte value (so `A` beats `C`
/// whatever the row order). Bytes are compared as they are, without case
/// folding. Upstream SequenceMSAligner's `generate_consensus`
/// (`src/main.cpp` at c56be4d, lines 1256–1283) emits `-` only for all-gap
/// columns and breaks ties by first occurrence in row order; alignwave
/// follows the brief (gap majority) and the controller ruling (lowest byte)
/// instead.
///
/// Rows are read as they are; call [`Msa::validate`] first. An MSA with no
/// rows has no columns and an empty consensus.
pub fn consensus(msa: &Msa) -> Vec<u8> {
    let nseq = msa.nseq();
    (0..msa.len())
        .map(|col| {
            let (counts, gaps) = column_counts(msa, col);
            match top_residue(&counts) {
                Some((b, _)) if 2 * gaps <= nseq => b,
                _ => GAP,
            }
        })
        .collect()
}

/// Per column `(identity, gap)` fractions:
///
/// - identity = (count of the most frequent residue) / nseq, gaps excluded
///   from the count but included in nseq (0 for an all-gap column);
/// - gap = gaps / nseq.
///
/// An MSA with no rows gives an empty vector.
pub fn conservation(msa: &Msa) -> Vec<(f64, f64)> {
    let nseq = msa.nseq() as f64;
    (0..msa.len())
        .map(|col| {
            let (counts, gaps) = column_counts(msa, col);
            let top = top_residue(&counts).map_or(0, |x| x.1);
            (top as f64 / nseq, gaps as f64 / nseq)
        })
        .collect()
}
