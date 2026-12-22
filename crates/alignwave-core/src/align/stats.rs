//! Alignment statistics.

use crate::dp::{CellScorer, Op, Path};

/// Column statistics over the aligned region of a path (`start..end`; for
/// Local and SemiGlobal this excludes unaligned flanks and free end gaps).
#[derive(Debug, Clone, PartialEq)]
pub struct AlignStats {
    /// Alignment columns (`ops.len()`).
    pub length: usize,
    /// Diag columns with byte-equal residues.
    pub identities: usize,
    /// Diag columns whose substitution score is `> 0` (in Lcs mode: matches).
    pub similarities: usize,
    /// Gap columns (Up or Left).
    pub gaps: usize,
    /// Maximal gap runs, counted per sequence and summed: a run of Up
    /// columns is one gap in `b`, a run of Left columns one gap in `a`.
    pub gap_opens: usize,
    /// `100 * identities / length`, 0.0 for an empty alignment.
    pub identity_pct: f64,
    /// `100 * similarities / length`, 0.0 for an empty alignment.
    pub similarity_pct: f64,
}

impl AlignStats {
    /// Statistics of `path` with scores from `scorer` (the scorer the
    /// alignment was computed with).
    pub fn compute(path: &Path, scorer: &dyn CellScorer) -> AlignStats {
        let (mut i, mut j) = path.start;
        let (mut identities, mut similarities, mut gaps, mut gap_opens) = (0, 0, 0, 0);
        let mut prev: Option<Op> = None;
        let mut s = [0i32; 1];
        for &op in &path.ops {
            match op {
                Op::Diag => {
                    if scorer.is_match(i, j) {
                        identities += 1;
                    }
                    scorer.fill_row(i, j, &mut s);
                    if s[0] > 0 {
                        similarities += 1;
                    }
                    i += 1;
                    j += 1;
                }
                Op::Up | Op::Left => {
                    gaps += 1;
                    if prev != Some(op) {
                        gap_opens += 1;
                    }
                    if op == Op::Up {
                        i += 1;
                    } else {
                        j += 1;
                    }
                }
            }
            prev = Some(op);
        }
        let length = path.ops.len();
        let pct = |c: usize| {
            if length == 0 {
                0.0
            } else {
                100.0 * c as f64 / length as f64
            }
        };
        AlignStats {
            length,
            identities,
            similarities,
            gaps,
            gap_opens,
            identity_pct: pct(identities),
            similarity_pct: pct(similarities),
        }
    }
}
