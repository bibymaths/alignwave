//! Multi-hit local alignment (Waterman–Eggert style).
//!
//! The first hit is the ordinary local alignment from the tiled engine.
//! Every further hit comes from a full-matrix Smith–Waterman over the whole
//! of `a` x `b` in which the residues of all earlier hits are masked:
//!
//! - **Masking choice:** the full DP rows of every `a` residue and the full
//!   DP columns of every `b` residue an earlier hit consumed are masked (a
//!   superset of that hit's path cells). A masked cell has `H = 0` (the
//!   local floor) and `E = F = NEG_INF`, so no later path can consume a
//!   masked residue, either in a Diag or inside a gap. A later hit may
//!   *start* at a masked cell (a start consumes nothing).
//! - Hits are therefore residue-disjoint in both sequences, and so also
//!   disjoint in the cells their ops enter.
//! - Each search uses the same recurrences, tie rules
//!   ([`crate::dp::tiebreak`]) and end-cell order as the engine, so with no
//!   mask it returns exactly the engine's local path.
//! - The search stops early when no positive cell is left.
//!
//! Memory is `O(m n)`: one direction byte per cell plus a few rows. It is
//! refused above [`MAX_MULTI_HIT_CELLS`] cells. Performance is not a goal
//! here.

use crate::dp::tiebreak::{better_end, e_from_open, f_from_open, h_move, local_stop, sat_add};
use crate::dp::{CellScorer, Mode, Op, Path, NEG_INF};
use crate::GapModel;

/// Largest `m * n` for which `local_hits > 1` is accepted (25 M cells,
/// about 25 MB of direction bytes).
pub const MAX_MULTI_HIT_CELLS: usize = 25_000_000;

// Direction byte: bits 0-1 = H move, bit 2 = E from open, bit 3 = F from open.
const H_STOP: u8 = 0;
const H_DIAG: u8 = 1;
const H_UP: u8 = 2;
const H_LEFT: u8 = 3;
const E_OPEN: u8 = 4;
const F_OPEN: u8 = 8;

/// Up to `count` further hits after `first`, each with its score in
/// quarter units, in the order found (non-increasing score).
pub(crate) fn extra_hits(
    scorer: &dyn CellScorer,
    gaps: GapModel,
    first: &Path,
    count: usize,
) -> Vec<(i32, Path)> {
    let (m, n) = (scorer.rows(), scorer.cols());
    let mut mask_a = vec![false; m];
    let mut mask_b = vec![false; n];
    let mut hits = Vec::new();
    let mut last = first.clone();
    for _ in 0..count {
        if last.ops.is_empty() {
            break;
        }
        mask_a[last.start.0..last.end.0].fill(true);
        mask_b[last.start.1..last.end.1].fill(true);
        let (score, path) = masked_sw(scorer, gaps, &mask_a, &mask_b);
        if score <= 0 {
            break;
        }
        hits.push((score, path.clone()));
        last = path;
    }
    hits
}

/// Full-matrix Smith–Waterman with masked rows (`mask_a[i - 1]`) and
/// columns (`mask_b[j - 1]`). Returns the best score and its path; an empty
/// path at `(0, 0)` with score 0 if no cell is positive.
pub(crate) fn masked_sw(
    scorer: &dyn CellScorer,
    gaps: GapModel,
    mask_a: &[bool],
    mask_b: &[bool],
) -> (i32, Path) {
    let mode = Mode::Local;
    let (m, n) = (scorer.rows(), scorer.cols());
    debug_assert!(mask_a.len() == m && mask_b.len() == n);
    let mut dir = vec![H_STOP; m * n];
    let mut hp = vec![0i32; n + 1];
    let mut fp = vec![NEG_INF; n + 1];
    let mut hc = vec![0i32; n + 1];
    let mut ec = vec![NEG_INF; n + 1];
    let mut fc = vec![NEG_INF; n + 1];
    let mut srow = vec![0i32; n];
    let mut best = (0i32, 0usize, 0usize);
    for i in 1..=m {
        if n > 0 {
            scorer.fill_row(i - 1, 0, &mut srow);
        }
        hc[0] = 0;
        ec[0] = NEG_INF;
        fc[0] = NEG_INF;
        let row = &mut dir[(i - 1) * n..i * n];
        for j in 1..=n {
            if mask_a[i - 1] || mask_b[j - 1] {
                hc[j] = 0;
                ec[j] = NEG_INF;
                fc[j] = NEG_INF;
                row[j - 1] = H_STOP;
                continue;
            }
            let e = sat_add(hc[j - 1], gaps.open).max(sat_add(ec[j - 1], gaps.extend));
            let f = sat_add(hp[j], gaps.open).max(sat_add(fp[j], gaps.extend));
            let diag = sat_add(hp[j - 1], srow[j - 1]);
            let hv = diag.max(e).max(f).max(0);
            let mut d = if local_stop(mode, hv) {
                H_STOP
            } else {
                match h_move(mode, hv, diag, f, e, scorer.is_match(i - 1, j - 1)) {
                    Op::Diag => H_DIAG,
                    Op::Up => H_UP,
                    Op::Left => H_LEFT,
                }
            };
            if e_from_open(e, hc[j - 1], gaps) {
                d |= E_OPEN;
            }
            if f_from_open(f, hp[j], gaps) {
                d |= F_OPEN;
            }
            row[j - 1] = d;
            hc[j] = hv;
            ec[j] = e;
            fc[j] = f;
            if better_end((hv, i, j), best) {
                best = (hv, i, j);
            }
        }
        std::mem::swap(&mut hp, &mut hc);
        std::mem::swap(&mut fp, &mut fc);
    }

    let end = (best.1, best.2);
    let (mut i, mut j) = end;
    let mut layer = H_STOP; // H_STOP = H layer, H_UP = F layer, H_LEFT = E layer
    let mut ops = Vec::new();
    while i > 0 && j > 0 {
        let d = dir[(i - 1) * n + (j - 1)];
        match layer {
            H_UP => {
                ops.push(Op::Up);
                if d & F_OPEN != 0 {
                    layer = H_STOP;
                }
                i -= 1;
            }
            H_LEFT => {
                ops.push(Op::Left);
                if d & E_OPEN != 0 {
                    layer = H_STOP;
                }
                j -= 1;
            }
            _ => match d & 3 {
                H_STOP => break,
                H_DIAG => {
                    ops.push(Op::Diag);
                    i -= 1;
                    j -= 1;
                }
                other => layer = other,
            },
        }
    }
    ops.reverse();
    (
        best.0,
        Path {
            start: (i, j),
            end,
            ops,
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::reference;
    use crate::{ResidueScorer, SubstMatrix};

    fn lcg(alpha: &[u8], len: usize, mut x: u64) -> Vec<u8> {
        (0..len)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                alpha[((x >> 33) % alpha.len() as u64) as usize]
            })
            .collect()
    }

    #[test]
    fn unmasked_equals_reference_local() {
        let m = SubstMatrix::builtin("BLOSUM62").unwrap();
        let dna = SubstMatrix::simple(1.0, -1.0, b"ACGT").unwrap();
        for seed in 0..40u64 {
            let (alpha, mat): (&[u8], _) = if seed % 2 == 0 {
                (b"ARNDCQEGHILKMFPSTWYV", &m)
            } else {
                (b"ACGT", &dna)
            };
            let a = lcg(alpha, 1 + (seed as usize * 7) % 90, seed);
            let b = lcg(alpha, 1 + (seed as usize * 13) % 80, seed + 1000);
            let gaps = GapModel {
                open: -4 * (1 + (seed as i32 % 5)),
                extend: -4 * (seed as i32 % 2),
            };
            let s = ResidueScorer::new(&a, &b, mat);
            let (score, ops, start, end) = reference::full_dp(Mode::Local, gaps, &s);
            let (gs, gp) = masked_sw(&s, gaps, &vec![false; a.len()], &vec![false; b.len()]);
            assert_eq!(gs, score, "seed {seed}");
            assert_eq!((gp.start, gp.end, gp.ops), (start, end, ops), "seed {seed}");
        }
    }

    #[test]
    fn masked_rows_and_cols_are_never_consumed() {
        let m = SubstMatrix::builtin("BLOSUM62").unwrap();
        let a = b"WWWWCCCCWWWW";
        let b = b"WWWWCCCCWWWW";
        let s = ResidueScorer::new(a, b, &m);
        let mut ma = vec![false; a.len()];
        let mut mb = vec![false; b.len()];
        ma[4..8].fill(true);
        mb[0..4].fill(true);
        let (_, p) = masked_sw(
            &s,
            GapModel {
                open: -4,
                extend: -4,
            },
            &ma,
            &mb,
        );
        assert!(!p.ops.is_empty());
        assert!(p.start.0 >= 8 || p.end.0 <= 4, "{p:?}");
        assert!(p.start.1 >= 4, "{p:?}");
    }
}
