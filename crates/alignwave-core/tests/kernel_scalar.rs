//! Reference DP and scalar tile kernel.

use alignwave_core::dp::reference;
use alignwave_core::*;
use proptest::prelude::*;

const DNA: &[u8] = b"ACGT";
const AA: &[u8] = b"ARNDCQEGHILKMFPSTWYV";
const MODES: [Mode; 4] = [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs];

#[test]
fn nw_wikipedia() {
    // match 1, mismatch -1, linear gap -1
    let m = SubstMatrix::simple(1.0, -1.0, b"ACGTU").unwrap();
    let s = ResidueScorer::new(b"GATTACA", b"GCATGCU", &m);
    assert_eq!(
        reference::full_dp(Mode::Global, GapModel::linear(-1.0).unwrap(), &s).0,
        0
    );
}

#[test]
fn sw_wikipedia() {
    // match 3, mismatch -3, linear gap -2 -> 13
    let m = SubstMatrix::simple(3.0, -3.0, b"ACGT").unwrap();
    let s = ResidueScorer::new(b"TGTTACGG", b"GGTTGACTA", &m);
    assert_eq!(
        reference::full_dp(Mode::Local, GapModel::linear(-2.0).unwrap(), &s).0,
        13 * 4
    );
}

#[test]
fn lcs_length() {
    let s = LcsScorer::new(b"ABCBDAB", b"BDCABA");
    assert_eq!(
        reference::full_dp(Mode::Lcs, GapModel { open: 0, extend: 0 }, &s).0,
        4 * 4
    );
}

// ---------- tie-breaking on tiny hand cases ----------

#[test]
fn tie_global_aa_vs_a_prefers_diag_at_end() {
    // "AA" vs "A", global, linear gap -1: Diag+Up and Up+Diag both score 0.
    // Walking backwards from (2,1) prefers Diag, so Up comes first in the
    // forward path and Diag last.
    let m = SubstMatrix::simple(1.0, -1.0, b"ACGT").unwrap();
    let s = ResidueScorer::new(b"AA", b"A", &m);
    let (score, ops, start, end) =
        reference::full_dp(Mode::Global, GapModel::linear(-1.0).unwrap(), &s);
    assert_eq!(score, 0);
    assert_eq!(ops, vec![Op::Up, Op::Diag]);
    assert_eq!(start, (0, 0));
    assert_eq!(end, (2, 1));
}

#[test]
fn tie_up_beats_left() {
    // "A" vs "C", global, gaps 0/0: Diag (-4) loses to Up and Left (both 0).
    // Up beats Left, so backwards from (1,1) we take Up, then Left along row 0:
    // the forward path is Left, Up.
    let m = SubstMatrix::simple(1.0, -1.0, b"ACGT").unwrap();
    let s = ResidueScorer::new(b"A", b"C", &m);
    let (score, ops, _, _) = reference::full_dp(Mode::Global, GapModel { open: 0, extend: 0 }, &s);
    assert_eq!(score, 0);
    assert_eq!(ops, vec![Op::Left, Op::Up]);
}

#[test]
fn tie_diag_with_gaps_in_column_zero() {
    // "AAA" vs "A", global linear -1: Diag at (3,1) ties Up; Diag wins, then
    // forced Up moves along column 0.
    let m = SubstMatrix::simple(1.0, -1.0, b"ACGT").unwrap();
    let s = ResidueScorer::new(b"AAA", b"A", &m);
    let (score, ops, _, _) = reference::full_dp(Mode::Global, GapModel::linear(-1.0).unwrap(), &s);
    assert_eq!(score, 4 - 8);
    assert_eq!(ops, vec![Op::Up, Op::Up, Op::Diag]);
}

#[test]
fn tiebreak_functions() {
    use alignwave_core::dp::tiebreak::*;
    let lin = GapModel {
        open: -4,
        extend: -4,
    };
    // open (from H) beats extend on ties
    assert!(e_from_open(-8, -4, lin));
    assert!(f_from_open(-8, -4, lin));
    assert!(!f_from_open(-8, 0, lin));
    // H layer: Diag > Up > Left
    assert_eq!(h_move(Mode::Global, 5, 5, 5, 5, false), Op::Diag);
    assert_eq!(h_move(Mode::Global, 5, 4, 5, 5, false), Op::Up);
    assert_eq!(h_move(Mode::Global, 5, 4, 4, 5, false), Op::Left);
    // LCS: Diag only on a match
    assert_eq!(h_move(Mode::Lcs, 4, 4, 4, 4, false), Op::Up);
    assert_eq!(h_move(Mode::Lcs, 4, 4, 4, 4, true), Op::Diag);
    assert_eq!(h_move(Mode::Lcs, 4, 4, 0, 4, false), Op::Left);
    // end-cell rule: larger score, then smaller (i, j)
    assert!(better_end((3, 9, 9), (2, 0, 0)));
    assert!(better_end((3, 1, 9), (3, 2, 0)));
    assert!(better_end((3, 1, 1), (3, 1, 2)));
    assert!(!better_end((3, 1, 2), (3, 1, 2)));
    // saturation
    assert_eq!(sat_add(NEG_INF, -5), NEG_INF);
    assert_eq!(sat_add(i32::MIN, i32::MIN), NEG_INF);
}

#[test]
fn tie_lcs_diag_only_on_match() {
    // LCS of "AB" vs "BA" is 1. Backwards from (2,2): mismatch, Up beats Left.
    let s = LcsScorer::new(b"AB", b"BA");
    let (score, ops, start, end) =
        reference::full_dp(Mode::Lcs, GapModel { open: 0, extend: 0 }, &s);
    assert_eq!(score, SCALE);
    assert_eq!((start, end), ((0, 0), (2, 2)));
    let diags: Vec<_> = ops.iter().filter(|o| **o == Op::Diag).collect();
    assert_eq!(diags.len(), 1);
    // (2,2) B/A mismatch -> Up to (1,2); (1,2) A/A match -> Diag to (0,1);
    // row 0 -> Left.
    assert_eq!(ops, vec![Op::Left, Op::Diag, Op::Up]);
}

#[test]
fn local_end_tie_smallest_cell() {
    // "ACAC" vs "AC", local: H = 2 matches at (2,2) and (4,2). Smallest wins.
    let m = SubstMatrix::simple(1.0, -1.0, b"ACGT").unwrap();
    let s = ResidueScorer::new(b"ACAC", b"AC", &m);
    let (score, ops, start, end) =
        reference::full_dp(Mode::Local, GapModel::linear(-2.0).unwrap(), &s);
    assert_eq!(score, 8);
    assert_eq!(end, (2, 2));
    assert_eq!(start, (0, 0));
    assert_eq!(ops, vec![Op::Diag, Op::Diag]);
}

#[test]
fn semiglobal_free_end_gaps() {
    // "ACGT" contains "CG": semiglobal score = 2 matches, no gap cost.
    let m = SubstMatrix::simple(1.0, -1.0, b"ACGT").unwrap();
    let s = ResidueScorer::new(b"ACGT", b"CG", &m);
    let (score, ops, start, end) =
        reference::full_dp(Mode::SemiGlobal, GapModel::new(-5.0, -1.0).unwrap(), &s);
    assert_eq!(score, 8);
    assert_eq!(ops, vec![Op::Diag, Op::Diag]);
    assert_eq!(start, (1, 0));
    assert_eq!(end, (3, 2));
}

#[test]
fn initial_boundaries() {
    let g = GapModel {
        open: -20,
        extend: -4,
    };
    let t = initial_top(Mode::Global, g, 2, 5);
    assert_eq!(t.h, vec![-20, -24, -28, -32]);
    assert_eq!(t.e, t.h);
    assert_eq!(t.f, vec![NEG_INF; 4]);
    let c = initial_top(Mode::Global, g, 1, 3);
    assert_eq!(c.h, vec![0, -20, -24]);
    assert_eq!(c.e, vec![NEG_INF, -20, -24]);
    let l = initial_left(Mode::Global, g, 1, 3);
    assert_eq!(l.h, vec![-20, -24]);
    assert_eq!(l.f, l.h);
    assert_eq!(l.e, vec![NEG_INF; 2]);
    for mode in [Mode::Local, Mode::SemiGlobal] {
        let t = initial_top(mode, g, 1, 4);
        assert_eq!(t.h, vec![0; 4]);
        assert_eq!(t.e, vec![NEG_INF; 4]);
        assert_eq!(t.f, vec![NEG_INF; 4]);
    }
    // Saturation: never wraps, clamps at NEG_INF.
    let big = GapModel {
        open: i32::MIN / 2,
        extend: i32::MIN / 2,
    };
    let t = initial_top(Mode::Global, big, 1, 10);
    assert!(t.h[1..].iter().all(|&v| v == NEG_INF));
}

#[test]
fn lod_and_best_shape() {
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    let a: Vec<u8> = (0..40).map(|k| DNA[k * 7 % 4]).collect();
    let b: Vec<u8> = (0..9).map(|k| DNA[k * 3 % 4]).collect();
    let s = ResidueScorer::new(&a, &b, &m);
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let (r, _) = single_tile(Mode::Local, g, &s, true);
    assert_eq!(r.lod.len(), 16 * 9);
    assert_eq!(r.bottom.h.len(), 10);
    assert_eq!(r.right.h.len(), 40);
}

// ---------- helpers ----------

fn single_tile(
    mode: Mode,
    gaps: GapModel,
    s: &dyn CellScorer,
    keep: bool,
) -> (TileResult, Option<TileCells>) {
    let (m, n) = (s.rows(), s.cols());
    let t = TileCoords {
        ti: 0,
        tj: 0,
        r0: 1,
        r1: m + 1,
        c0: 1,
        c1: n + 1,
    };
    let top = initial_top(mode, gaps, 1, n + 1);
    let left = initial_left(mode, gaps, 1, m + 1);
    let mut cells = keep.then(TileCells::default);
    let r = fill_tile_scalar(mode, gaps, s, t, &top, &left, cells.as_mut());
    (r, cells)
}

/// Re-score an op path from `start` (affine, runs of the same gap op form one gap).
fn rescore(gaps: GapModel, s: &dyn CellScorer, ops: &[Op], start: (usize, usize)) -> i32 {
    let (mut i, mut j) = start;
    let mut total = 0i32;
    let mut prev: Option<Op> = None;
    let mut row = vec![0i32; 1];
    for &op in ops {
        match op {
            Op::Diag => {
                s.fill_row(i, j, &mut row);
                total += row[0];
                i += 1;
                j += 1;
            }
            Op::Up => {
                total += if prev == Some(Op::Up) {
                    gaps.extend
                } else {
                    gaps.open
                };
                i += 1;
            }
            Op::Left => {
                total += if prev == Some(Op::Left) {
                    gaps.extend
                } else {
                    gaps.open
                };
                j += 1;
            }
        }
        prev = Some(op);
    }
    total
}

fn seq(alpha: &'static [u8], max: usize) -> impl Strategy<Value = Vec<u8>> {
    prop::collection::vec(prop::sample::select(alpha), 1..=max)
}

fn case() -> impl Strategy<Value = (Vec<u8>, Vec<u8>, usize, GapModel)> {
    let gaps = prop_oneof![
        3 => (-4i32..=0)
            .prop_flat_map(|extend| (-12i32..=extend, Just(extend)))
            .prop_map(|(open, extend)| GapModel { open, extend }),
        1 => (-8i32..=0).prop_map(|g| GapModel { open: g, extend: g }),
    ];
    // matrix: 0 = EDNAFULL (DNA), 1 = BLOSUM62 (AA), 2 = simple (DNA), 3 = simple (AA)
    (0usize..4, gaps).prop_flat_map(|(mi, g)| {
        let alpha = if mi % 2 == 0 { DNA } else { AA };
        (seq(alpha, 64), seq(alpha, 64), Just(mi), Just(g))
    })
}

fn matrix(mi: usize) -> SubstMatrix {
    match mi {
        0 => SubstMatrix::builtin("EDNAFULL").unwrap(),
        1 => SubstMatrix::builtin("BLOSUM62").unwrap(),
        2 => SubstMatrix::simple(2.0, -3.0, DNA).unwrap(),
        _ => SubstMatrix::simple(1.5, -1.25, AA).unwrap(),
    }
}

fn check_tile_vs_reference(mode: Mode, gaps: GapModel, s: &dyn CellScorer) {
    let (m, n) = (s.rows(), s.cols());
    let (score, ops, start, end) = reference::full_dp(mode, gaps, s);
    let (rh, re, rf) = reference::full_matrices(mode, gaps, s);
    let (r, cells) = single_tile(mode, gaps, s, true);
    let cells = cells.unwrap();
    let w = n + 1;

    // keep cells == reference matrices, cell for cell
    for i in 1..=m {
        for j in 1..=n {
            let k = (i - 1) * n + (j - 1);
            assert_eq!(cells.h[k], rh[i * w + j], "H at ({i},{j}) {mode:?}");
            assert_eq!(cells.e[k], re[i * w + j], "E at ({i},{j}) {mode:?}");
            assert_eq!(cells.f[k], rf[i * w + j], "F at ({i},{j}) {mode:?}");
        }
    }
    // boundaries
    assert_eq!(r.bottom.h.len(), n + 1);
    assert_eq!(r.right.h.len(), m);
    for j in 0..=n {
        assert_eq!(r.bottom.h[j], rh[m * w + j]);
        assert_eq!(r.bottom.e[j], re[m * w + j]);
        assert_eq!(r.bottom.f[j], rf[m * w + j]);
    }
    for i in 1..=m {
        assert_eq!(r.right.h[i - 1], rh[i * w + n]);
        assert_eq!(r.right.e[i - 1], re[i * w + n]);
        assert_eq!(r.right.f[i - 1], rf[i * w + n]);
    }
    // best = max H over the tile, ties to smallest (i, j)
    let mut best = (i32::MIN, 0, 0);
    for i in 1..=m {
        for j in 1..=n {
            if rh[i * w + j] > best.0 {
                best = (rh[i * w + j], i, j);
            }
        }
    }
    assert_eq!(r.best, best);
    // lod
    let (gh, gw) = (m.min(16), n.min(16));
    let mut lod = vec![i32::MIN; gh * gw];
    for i in 1..=m {
        for j in 1..=n {
            let k = ((i - 1) * gh / m) * gw + (j - 1) * gw / n;
            lod[k] = lod[k].max(rh[i * w + j]);
        }
    }
    assert_eq!(r.lod, lod);

    // scores
    match mode {
        Mode::Global | Mode::Lcs => {
            assert_eq!(r.bottom.h[n], score);
            assert_eq!(end, (m, n));
            assert_eq!(start, (0, 0));
        }
        Mode::Local => {
            assert_eq!(r.best.0.max(0), score);
            if score > 0 {
                assert_eq!((r.best.1, r.best.2), end);
            } else {
                assert_eq!(end, (0, 0));
            }
        }
        Mode::SemiGlobal => {
            let mut sg = (0, 0, n); // (0, n) is H = 0, the smallest candidate
            for (i, j) in (0..=m).map(|i| (i, n)).chain((0..=n).map(|j| (m, j))) {
                let v = rh[i * w + j];
                if v > sg.0 || (v == sg.0 && (i, j) < (sg.1, sg.2)) {
                    sg = (v, i, j);
                }
            }
            assert_eq!(sg.0, score);
            assert_eq!((sg.1, sg.2), end);
        }
    }
    // the path re-scores to the score (affine; every model has open <= extend)
    assert_eq!(rescore(gaps, s, &ops, start), score, "{mode:?} {gaps:?}");
    // path consumes exactly start..end
    let ups = ops.iter().filter(|o| **o != Op::Left).count();
    let lefts = ops.iter().filter(|o| **o != Op::Up).count();
    assert_eq!((start.0 + ups, start.1 + lefts), end);
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(192))]

    #[test]
    fn single_tile_equals_reference((a, b, mi, gaps) in case()) {
        let mat = matrix(mi);
        let rs = ResidueScorer::new(&a, &b, &mat);
        for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal] {
            check_tile_vs_reference(mode, gaps, &rs);
        }
        let ls = LcsScorer::new(&a, &b);
        check_tile_vs_reference(Mode::Lcs, GapModel { open: 0, extend: 0 }, &ls);
    }

    /// A grid of tiles stitched by hand (bottom -> top of tile below,
    /// right -> left of tile to the right) reproduces the reference matrices.
    #[test]
    fn stitched_tiles_equal_reference(
        (a, b, mi, gaps) in case(),
        th in 1usize..=13,
        tw in 1usize..=13,
        mode_i in 0usize..4,
    ) {
        let mode = MODES[mode_i];
        let mat = matrix(mi);
        let rs = ResidueScorer::new(&a, &b, &mat);
        let ls = LcsScorer::new(&a, &b);
        let (s, gaps): (&dyn CellScorer, GapModel) = if mode == Mode::Lcs {
            (&ls, GapModel { open: 0, extend: 0 })
        } else {
            (&rs, gaps)
        };
        let (m, n) = (a.len(), b.len());
        let (rh, re, rf) = reference::full_matrices(mode, gaps, s);
        let w = n + 1;
        let row_starts: Vec<usize> = (1..=m).step_by(th).collect();
        let col_starts: Vec<usize> = (1..=n).step_by(tw).collect();
        let mut tops: Vec<Boundary> = col_starts
            .iter()
            .map(|&c0| initial_top(mode, gaps, c0, (c0 + tw).min(n + 1)))
            .collect();
        for (ti, &r0) in row_starts.iter().enumerate() {
            let r1 = (r0 + th).min(m + 1);
            let mut left = initial_left(mode, gaps, r0, r1);
            for (tj, &c0) in col_starts.iter().enumerate() {
                let c1 = (c0 + tw).min(n + 1);
                let t = TileCoords { ti, tj, r0, r1, c0, c1 };
                let mut cells = TileCells::default();
                let r = fill_tile_scalar(mode, gaps, s, t, &tops[tj], &left, Some(&mut cells));
                prop_assert_eq!(cells.coords, t);
                for i in r0..r1 {
                    for j in c0..c1 {
                        let k = (i - r0) * (c1 - c0) + (j - c0);
                        prop_assert_eq!(cells.h[k], rh[i * w + j]);
                        prop_assert_eq!(cells.e[k], re[i * w + j]);
                        prop_assert_eq!(cells.f[k], rf[i * w + j]);
                    }
                }
                tops[tj] = r.bottom;
                left = r.right;
            }
        }
    }
}
