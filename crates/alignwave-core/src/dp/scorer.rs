//! Per-cell substitution scores.

use crate::{SubstMatrix, SCALE};

/// Supplies match/mismatch scores for the DP. `i`, `j` are 0-based residue
/// indices into `a` (rows) and `b` (cols).
pub trait CellScorer: Send + Sync {
    /// Length of `a`.
    fn rows(&self) -> usize;
    /// Length of `b`.
    fn cols(&self) -> usize;
    /// `out[k] = score(a[i], b[j0 + k])` for `k < out.len()`.
    fn fill_row(&self, i: usize, j0: usize, out: &mut [i32]);
    /// Whether `a[i]` and `b[j]` are the same residue (used by the Lcs tie rule).
    fn is_match(&self, i: usize, j: usize) -> bool;
}

/// Scores from a substitution matrix, with a precomputed query profile:
/// `prof[x * n + j] = matrix score of index x against b[j]`.
pub struct ResidueScorer<'a> {
    a: &'a [u8],
    b: &'a [u8],
    m: &'a SubstMatrix,
    prof: Vec<i32>,
}

impl<'a> ResidueScorer<'a> {
    /// Builds the profile of `b`: `m.size() × b.len() × 4` bytes, about
    /// 100 bytes per residue of `b` for a protein matrix (0.5 GB for 5 Mb).
    /// That bounds the column length in wasm32 (docs/browser.md, "Memory
    /// limits"); a per-strip profile would lift it.
    pub fn new(a: &'a [u8], b: &'a [u8], m: &'a SubstMatrix) -> ResidueScorer<'a> {
        let n = b.len();
        let bidx: Vec<u8> = b.iter().map(|&c| m.index(c)).collect();
        let mut prof = Vec::with_capacity(m.size() * n);
        for x in 0..m.size() {
            prof.extend(bidx.iter().map(|&y| m.score_idx(x as u8, y)));
        }
        ResidueScorer { a, b, m, prof }
    }
}

impl CellScorer for ResidueScorer<'_> {
    fn rows(&self) -> usize {
        self.a.len()
    }
    fn cols(&self) -> usize {
        self.b.len()
    }
    #[inline]
    fn fill_row(&self, i: usize, j0: usize, out: &mut [i32]) {
        let start = self.m.index(self.a[i]) as usize * self.b.len() + j0;
        out.copy_from_slice(&self.prof[start..start + out.len()]);
    }
    #[inline]
    fn is_match(&self, i: usize, j: usize) -> bool {
        self.a[i] == self.b[j]
    }
}

/// LCS scoring: `SCALE` on a byte-equal match, 0 otherwise.
pub struct LcsScorer<'a> {
    a: &'a [u8],
    b: &'a [u8],
}

impl<'a> LcsScorer<'a> {
    pub fn new(a: &'a [u8], b: &'a [u8]) -> LcsScorer<'a> {
        LcsScorer { a, b }
    }
}

impl CellScorer for LcsScorer<'_> {
    fn rows(&self) -> usize {
        self.a.len()
    }
    fn cols(&self) -> usize {
        self.b.len()
    }
    #[inline]
    fn fill_row(&self, i: usize, j0: usize, out: &mut [i32]) {
        let x = self.a[i];
        let bs = &self.b[j0..j0 + out.len()];
        for (o, &y) in out.iter_mut().zip(bs) {
            *o = if x == y { SCALE } else { 0 };
        }
    }
    #[inline]
    fn is_match(&self, i: usize, j: usize) -> bool {
        self.a[i] == self.b[j]
    }
}
