//! Tile recompute and cross-tile traceback against the full-matrix
//! reference: ops, start and end must match exactly, ties included.

use std::collections::HashSet;
use std::sync::Mutex;

use alignwave_core::dp::reference;
use alignwave_core::*;
use proptest::prelude::*;

const DNA: &[u8] = b"ACGT";
const AA: &[u8] = b"ARNDCQEGHILKMFPSTWYV";
const LCS_GAPS: GapModel = GapModel { open: 0, extend: 0 };

// ---------- helpers ----------

fn matrix(protein: bool) -> SubstMatrix {
    if protein {
        SubstMatrix::builtin("BLOSUM62").unwrap()
    } else {
        SubstMatrix::builtin("EDNAFULL").unwrap()
    }
}

fn problem<'a>(mode: Mode, gaps: GapModel, s: &'a dyn CellScorer) -> DpProblem<'a> {
    DpProblem {
        mode,
        gaps,
        scorer: s,
        kernel: KernelKind::Auto,
    }
}

/// Forward + traceback with `store`, once per available explicit kernel
/// (Scalar and every SIMD kernel this machine has), each compared with the
/// reference. Returns the (identical) path.
fn check_with_store(
    mode: Mode,
    gaps: GapModel,
    s: &dyn CellScorer,
    tile: usize,
    store: &dyn CheckpointStore,
) -> Path {
    let (m, n) = (s.rows(), s.cols());
    let grid = TileGrid { m, n, tile };
    let (score, ops, start, end) = reference::full_dp(mode, gaps, s);
    let mut path = None;
    for kernel in KernelKind::available() {
        let p = DpProblem {
            kernel,
            ..problem(mode, gaps, s)
        };
        let sum = run_forward(&p, grid, store, &NoProgress).unwrap();
        let ctx = format!("{kernel:?} {mode:?} m={m} n={n} tile={tile} {gaps:?}");
        assert_eq!(sum.kernel, kernel, "kernel {ctx}");
        let got = traceback(&p, &sum, store).unwrap();
        assert_eq!(sum.score, score, "score {ctx}");
        assert_eq!(got.end, end, "end {ctx}");
        assert_eq!(got.start, start, "start {ctx}");
        assert_eq!(got.ops, ops, "ops {ctx}");
        path = Some(got);
    }
    path.expect("Scalar is always available")
}

fn check(mode: Mode, gaps: GapModel, s: &dyn CellScorer, tile: usize) -> Path {
    check_with_store(mode, gaps, s, tile, &MemStore::new())
}

fn check_all_modes(a: &[u8], b: &[u8], protein: bool, gaps: GapModel, tile: usize) {
    let mat = matrix(protein);
    let rs = ResidueScorer::new(a, b, &mat);
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal] {
        check(mode, gaps, &rs, tile);
    }
    let ls = LcsScorer::new(a, b);
    let path = check(Mode::Lcs, LCS_GAPS, &ls, tile);
    assert_lcs_diags_match(&path, a, b);
}

/// Every Diag op of an Lcs path is a byte-equal match.
fn assert_lcs_diags_match(path: &Path, a: &[u8], b: &[u8]) {
    let (mut i, mut j) = path.start;
    for op in &path.ops {
        match op {
            Op::Diag => {
                assert_eq!(a[i], b[j], "Lcs Diag on a mismatch at ({i},{j})");
                i += 1;
                j += 1;
            }
            Op::Up => i += 1,
            Op::Left => j += 1,
        }
    }
    assert_eq!((i, j), path.end);
}

fn pseudo_seq(alpha: &[u8], len: usize, seed: usize) -> Vec<u8> {
    (0..len)
        .map(|k| alpha[(k * 7 + seed * 13 + (k * k) % 5) % alpha.len()])
        .collect()
}

// ---------- strategies (same as engine_forward) ----------

fn gaps_strategy() -> impl Strategy<Value = GapModel> {
    (-8i32..=0)
        .prop_flat_map(|extend| (-24i32..=extend, Just(extend)))
        .prop_map(|(open, extend)| GapModel { open, extend })
}

fn case() -> impl Strategy<Value = (Vec<u8>, Vec<u8>, bool, GapModel, usize)> {
    (
        prop::sample::select(vec![1usize, 2, 7, 64, 256]),
        any::<bool>(),
    )
        .prop_flat_map(|(tile, protein)| {
            let max = match tile {
                1 => 60,
                2 => 150,
                _ => 300,
            };
            let alpha = if protein { AA } else { DNA };
            let seq = move || prop::collection::vec(prop::sample::select(alpha), 1..=max);
            (seq(), seq(), Just(protein), gaps_strategy(), Just(tile))
        })
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(48))]

    #[test]
    fn traceback_equals_reference((a, b, protein, gaps, tile) in case()) {
        check_all_modes(&a, &b, protein, gaps, tile);
    }

    #[test]
    fn recompute_tile_equals_reference_slices(
        (a, b, protein, gaps, tile) in case(),
        pick in any::<(u32, u32)>(),
        mode_idx in 0usize..4,
    ) {
        let mode = [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs][mode_idx];
        let mat = matrix(protein);
        let rs = ResidueScorer::new(&a, &b, &mat);
        let ls = LcsScorer::new(&a, &b);
        let (s, g): (&dyn CellScorer, GapModel) = if mode == Mode::Lcs {
            (&ls, LCS_GAPS)
        } else {
            (&rs, gaps)
        };
        let (m, n) = (a.len(), b.len());
        let grid = TileGrid { m, n, tile };
        let (rh, re, rf) = reference::full_matrices(mode, g, s);
        // Prefer an interior tile when the grid has one.
        let (tr, tc) = (grid.tiles_r(), grid.tiles_c());
        let pick_in = |k: u32, len: usize| {
            if len >= 3 { 1 + k as usize % (len - 2) } else { k as usize % len }
        };
        let (ti, tj) = (pick_in(pick.0, tr), pick_in(pick.1, tc));
        let t = grid.coords(ti, tj);
        for kernel in KernelKind::available() {
            let p = DpProblem { kernel, ..problem(mode, g, s) };
            let store = MemStore::new();
            let sum = run_forward(&p, grid, &store, &NoProgress).unwrap();
            prop_assert_eq!(sum.kernel, kernel);
            let cells = recompute_tile(&p, &sum, &store, ti, tj).unwrap();
            prop_assert_eq!(cells.coords, t);
            let w = n + 1;
            let tw = t.width();
            for i in t.r0..t.r1 {
                for j in t.c0..t.c1 {
                    let k = (i - t.r0) * tw + (j - t.c0);
                    prop_assert_eq!(cells.h[k], rh[i * w + j], "{:?} H ({},{})", kernel, i, j);
                    prop_assert_eq!(cells.e[k], re[i * w + j], "{:?} E ({},{})", kernel, i, j);
                    prop_assert_eq!(cells.f[k], rf[i * w + j], "{:?} F ({},{})", kernel, i, j);
                }
            }
            prop_assert_eq!(cells.h.len(), t.height() * tw);
        }
    }
}

// ---------- explicit shapes ----------

#[test]
fn one_by_one() {
    let g = GapModel::new(-5.0, -1.0).unwrap();
    for tile in [1, 2, 7, 64, 256] {
        for (a, b) in [(&b"A"[..], &b"A"[..]), (b"A", b"C")] {
            check_all_modes(a, b, false, g, tile);
            check_all_modes(a, b, true, g, tile);
        }
    }
}

#[test]
fn one_by_n_and_n_by_one() {
    let g = GapModel::new(-3.0, -0.5).unwrap();
    for tile in [1, 2, 7, 64, 256] {
        for len in [2, 9, 70, 300] {
            let long = pseudo_seq(DNA, len, 1);
            check_all_modes(b"G", &long, false, g, tile);
            check_all_modes(&long, b"G", false, g, tile);
            let longp = pseudo_seq(AA, len, 2);
            check_all_modes(b"W", &longp, true, g, tile);
            check_all_modes(&longp, b"W", true, g, tile);
        }
    }
}

#[test]
fn lengths_around_tile_size() {
    let g = GapModel::new(-5.0, -1.0).unwrap();
    for tile in [7usize, 64] {
        let lens = [tile - 1, tile, tile + 1];
        for &m in &lens {
            for &n in &lens {
                check_all_modes(
                    &pseudo_seq(DNA, m, 3),
                    &pseudo_seq(DNA, n, 4),
                    false,
                    g,
                    tile,
                );
                check_all_modes(&pseudo_seq(AA, m, 5), &pseudo_seq(AA, n, 6), true, g, tile);
            }
        }
    }
}

#[test]
fn identical_sequences_are_all_diag() {
    let g = GapModel::new(-5.0, -1.0).unwrap();
    for (protein, alpha) in [(false, DNA), (true, AA)] {
        let mat = matrix(protein);
        let a = pseudo_seq(alpha, 150, 9);
        let self_sum: i32 = a.iter().map(|&c| mat.score(c, c)).sum();
        let s = ResidueScorer::new(&a, &a, &mat);
        for tile in [1, 2, 7, 64, 256] {
            let path = check(Mode::Global, g, &s, tile);
            assert!(path.ops.iter().all(|&op| op == Op::Diag), "tile {tile}");
            assert_eq!(path.ops.len(), a.len());
            let sum = run_forward(
                &problem(Mode::Global, g, &s),
                TileGrid {
                    m: a.len(),
                    n: a.len(),
                    tile,
                },
                &MemStore::new(),
                &NoProgress,
            )
            .unwrap();
            assert_eq!(sum.score, self_sum, "tile {tile}");
            let (x, y) = path.aligned(&a, &a);
            assert_eq!(x, a);
            assert_eq!(y, a);
        }
    }
}

#[test]
fn lcs_mismatch_tie_takes_up() {
    // At (2,2) B vs C mismatches; Diag, Up and Left all give H = 1 match.
    // The Lcs rule refuses Diag on a mismatch and prefers Up.
    let (a, b) = (b"AB", b"AC");
    let s = LcsScorer::new(a, b);
    for tile in [1, 2, 7] {
        let path = check(Mode::Lcs, LCS_GAPS, &s, tile);
        assert_eq!(path.ops, vec![Op::Diag, Op::Left, Op::Up], "tile {tile}");
        assert_eq!(path.start, (0, 0));
        assert_eq!(path.end, (2, 2));
        let (x, y) = path.aligned(a, b);
        assert_eq!(x, b"A-B".to_vec());
        assert_eq!(y, b"AC-".to_vec());
    }
}

#[test]
fn local_all_mismatch_is_empty_path_at_origin() {
    let mat = SubstMatrix::simple(1.0, -1.0, DNA).unwrap();
    let (a, b) = (b"AAAAAAAAAAAA", b"CCCCCCCCC");
    let s = ResidueScorer::new(a, b, &mat);
    let g = GapModel::new(-2.0, -1.0).unwrap();
    for tile in [1, 2, 7, 64] {
        let path = check(Mode::Local, g, &s, tile);
        assert!(path.ops.is_empty());
        assert_eq!((path.start, path.end), ((0, 0), (0, 0)));
        assert_eq!(path.aligned(a, b), (vec![], vec![]));
    }
}

#[test]
fn local_and_semiglobal_aligned_is_the_subsequence_region() {
    let mat = SubstMatrix::simple(2.0, -3.0, DNA).unwrap();
    let g = GapModel::new(-5.0, -2.0).unwrap();
    let (a, b) = (b"TTTTACGTACGTTTTT", b"GGACGTACGGG");
    let s = ResidueScorer::new(a, b, &mat);
    for tile in [1, 3, 64] {
        let path = check(Mode::Local, g, &s, tile);
        let (x, y) = path.aligned(a, b);
        assert_eq!(x, b"ACGTACG".to_vec(), "tile {tile}");
        assert_eq!(y, b"ACGTACG".to_vec(), "tile {tile}");
        assert_eq!(path.start, (4, 2));
        let p2 = check(Mode::SemiGlobal, g, &s, tile);
        let (x2, y2) = p2.aligned(a, b);
        assert_eq!(x2.len(), y2.len());
        let strip = |v: &[u8]| v.iter().copied().filter(|&c| c != b'-').collect::<Vec<_>>();
        assert_eq!(strip(&x2), a[p2.start.0..p2.end.0].to_vec());
        assert_eq!(strip(&y2), b[p2.start.1..p2.end.1].to_vec());
    }
}

#[test]
fn empty_sequences_match_reference() {
    let mat = matrix(false);
    let g = GapModel::new(-5.0, -1.0).unwrap();
    for (a, b) in [(&b""[..], &b"ACGT"[..]), (b"ACG", b""), (b"", b"")] {
        let s = ResidueScorer::new(a, b, &mat);
        for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal] {
            check(mode, g, &s, 3);
        }
        let ls = LcsScorer::new(a, b);
        check(Mode::Lcs, LCS_GAPS, &ls, 3);
    }
}

#[test]
fn dir_store_traceback_matches_reference() {
    let tmp = tempfile::tempdir().unwrap();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let mat = matrix(true);
    let (a, b) = (pseudo_seq(AA, 140, 1), pseudo_seq(AA, 120, 2));
    let s = ResidueScorer::new(&a, &b, &mat);
    for (k, mode) in [Mode::Global, Mode::Local, Mode::SemiGlobal]
        .into_iter()
        .enumerate()
    {
        let dir = DirStore::new(tmp.path().join(format!("run{k}"))).unwrap();
        check_with_store(mode, g, &s, 16, &dir);
    }
}

// ---------- store behaviour ----------

/// Records every boundary read; delegates to a MemStore.
struct Recording {
    inner: MemStore,
    reads: Mutex<Vec<(&'static str, usize, usize)>>,
}

impl CheckpointStore for Recording {
    fn put(&self, t: TileCoords, r: &TileResult) -> Result<()> {
        self.inner.put(t, r)
    }
    fn bottom(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.reads.lock().unwrap().push(("bottom", ti, tj));
        self.inner.bottom(ti, tj)
    }
    fn right(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.reads.lock().unwrap().push(("right", ti, tj));
        self.inner.right(ti, tj)
    }
    fn lod(&self, ti: usize, tj: usize) -> Result<Vec<i32>> {
        self.reads.lock().unwrap().push(("lod", ti, tj));
        self.inner.lod(ti, tj)
    }
    fn best(&self, ti: usize, tj: usize) -> Result<(i32, usize, usize)> {
        self.reads.lock().unwrap().push(("best", ti, tj));
        self.inner.best(ti, tj)
    }
}

#[test]
fn traceback_reads_only_entered_tiles_and_neighbours() {
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let mat = matrix(false);
    let (a, b) = (pseudo_seq(DNA, 200, 3), pseudo_seq(DNA, 180, 4));
    let s = ResidueScorer::new(&a, &b, &mat);
    let tile = 8;
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal] {
        let store = Recording {
            inner: MemStore::new(),
            reads: Mutex::new(Vec::new()),
        };
        let grid = TileGrid {
            m: a.len(),
            n: b.len(),
            tile,
        };
        let p = problem(mode, g, &s);
        let sum = run_forward(&p, grid, &store, &NoProgress).unwrap();
        store.reads.lock().unwrap().clear();
        let path = traceback(&p, &sum, &store).unwrap();

        // Tiles holding a cell where the walk made a decision.
        let mut entered = HashSet::new();
        let (mut i, mut j) = path.end;
        let mut cells = vec![(i, j)];
        for op in path.ops.iter().rev() {
            match op {
                Op::Diag => {
                    i -= 1;
                    j -= 1
                }
                Op::Up => i -= 1,
                Op::Left => j -= 1,
            }
            cells.push((i, j));
        }
        for &(i, j) in &cells {
            if i >= 1 && j >= 1 {
                entered.insert(((i - 1) / tile, (j - 1) / tile));
            }
        }
        let reads = store.reads.lock().unwrap();
        let mut bottoms = 0;
        for &(kind, ti, tj) in reads.iter() {
            assert!(kind == "bottom" || kind == "right", "{mode:?}: read {kind}");
            let ok = entered.contains(&(ti + 1, tj))
                || entered.contains(&(ti, tj + 1))
                || entered.contains(&(ti + 1, tj + 1));
            assert!(
                ok,
                "{mode:?}: read {kind} ({ti},{tj}) not next to an entered tile"
            );
            if kind == "bottom" {
                bottoms += 1;
            }
        }
        // One top boundary per entered tile below row 0 of the grid.
        let want = entered.iter().filter(|(ti, _)| *ti > 0).count();
        assert_eq!(bottoms, want, "{mode:?}: each tile recomputed once");
    }
}

#[test]
fn missing_tile_store_error_is_returned_unchanged() {
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let mat = matrix(false);
    let (a, b) = (pseudo_seq(DNA, 40, 3), pseudo_seq(DNA, 40, 4));
    let s = ResidueScorer::new(&a, &b, &mat);
    let grid = TileGrid {
        m: 40,
        n: 40,
        tile: 8,
    };
    let p = problem(Mode::Global, g, &s);
    let sum = run_forward(&p, grid, &MemStore::new(), &NoProgress).unwrap();
    // A fresh store has none of the tiles; the last tile needs (3,4).
    let empty = MemStore::new();
    let want = match empty.bottom(3, 4) {
        Err(AwError::Store(m)) => m,
        other => panic!("expected Store error, got {other:?}"),
    };
    match traceback(&p, &sum, &empty) {
        Err(AwError::Store(msg)) => assert_eq!(msg, want),
        other => panic!("expected Store error, got {other:?}"),
    }
    match recompute_tile(&p, &sum, &empty, 4, 4) {
        Err(AwError::Store(msg)) => assert_eq!(msg, want),
        other => panic!("expected Store error, got {other:?}"),
    }
}

#[test]
fn unavailable_kernel_is_unsupported() {
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let mat = matrix(false);
    let s = ResidueScorer::new(b"ACGT", b"ACGA", &mat);
    let grid = TileGrid {
        m: 4,
        n: 4,
        tile: 2,
    };
    let store = MemStore::new();
    let p = problem(Mode::Global, g, &s);
    let sum = run_forward(&p, grid, &store, &NoProgress).unwrap();
    // Recompute and traceback run the summary's kernel; one this machine
    // cannot run is Unsupported.
    for k in [KernelKind::Avx2, KernelKind::Neon, KernelKind::Simd128] {
        if k.is_available() {
            continue;
        }
        let sk = ForwardSummary { kernel: k, ..sum };
        assert!(matches!(
            recompute_tile(&p, &sk, &store, 1, 1),
            Err(AwError::Unsupported(_))
        ));
        assert!(matches!(
            traceback(&p, &sk, &store),
            Err(AwError::Unsupported(_))
        ));
    }
}

/// A store that copies tiles out of `full` only when the walk asks for them.
struct Lazy<'a> {
    full: &'a MemStore,
    have: MemStore,
}

fn resumed(
    p: &DpProblem,
    sum: &ForwardSummary,
    full: &MemStore,
    mask: Option<&TileMask>,
) -> (Path, usize) {
    let lazy = Lazy {
        full,
        have: MemStore::new(),
    };
    let mut walk = TracebackWalk::new(p, sum, mask).unwrap();
    let mut rounds = 0;
    loop {
        match walk.resume(p, sum, &lazy.have, mask).unwrap() {
            Resume::Done(path) => {
                assert!(walk.resume(p, sum, &lazy.have, mask).is_err());
                return (path, rounds);
            }
            Resume::Need(need) => {
                assert!(!need.is_empty());
                rounds += 1;
                for (ti, tj) in need {
                    assert!(!lazy.have.contains(ti, tj), "asked twice for ({ti},{tj})");
                    if let Some(mk) = mask {
                        assert!(mk.computed(ti, tj), "asked for skipped ({ti},{tj})");
                    }
                    let t = sum.grid.coords(ti, tj);
                    let r = TileResult {
                        bottom: lazy.full.bottom(ti, tj).unwrap(),
                        right: lazy.full.right(ti, tj).unwrap(),
                        best: (0, 0, 0),
                        lod: Vec::new(),
                    };
                    lazy.have.put(t, &r).unwrap();
                }
            }
        }
    }
}

#[test]
fn resumable_walk_equals_traceback() {
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let mat = matrix(true);
    let (a, b) = (pseudo_seq(AA, 53, 11), pseudo_seq(AA, 47, 12));
    let s = ResidueScorer::new(&a, &b, &mat);
    let grid = TileGrid {
        m: 53,
        n: 47,
        tile: 8,
    };
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal] {
        for mask in [None, Some(TileMask::band(grid, -12, 12))] {
            let p = problem(mode, g, &s);
            let full = MemStore::new();
            let sum = run_forward_masked(&p, grid, &full, &NoProgress, mask.as_ref()).unwrap();
            let want = traceback_masked(&p, &sum, &full, mask.as_ref()).unwrap();
            let (got, rounds) = resumed(&p, &sum, &full, mask.as_ref());
            assert_eq!(got, want, "{mode:?} banded={}", mask.is_some());
            assert!(rounds > 0 || want.ops.is_empty());
        }
    }
}

/// Corrupt stored boundaries (NEG_INF where the forward pass stored finite
/// values) can steer the walk into a skipped tile: that is a Store error,
/// not a panic. LCS on all-mismatch sequences, band [-15, 0] on a 2x2 grid
/// of 8-tiles: tile (0,1) is skipped. With the left boundary of (1,1) and
/// the corner of its top set to NEG_INF, every cell of (1,1) is NEG_INF,
/// Up wins the tie at (16,16) and the walk climbs into (0,1).
#[test]
fn corrupt_boundaries_entering_a_skipped_tile_are_a_store_error() {
    let (a, b) = (vec![b'A'; 16], vec![b'C'; 16]);
    let s = LcsScorer::new(&a, &b);
    let grid = TileGrid {
        m: 16,
        n: 16,
        tile: 8,
    };
    let mask = TileMask::band(grid, -15, 0);
    assert!(!mask.computed(0, 1) && mask.computed(1, 0) && mask.computed(1, 1));
    let p = problem(Mode::Lcs, LCS_GAPS, &s);
    let full = MemStore::new();
    let sum = run_forward_masked(&p, grid, &full, &NoProgress, Some(&mask)).unwrap();
    traceback_masked(&p, &sum, &full, Some(&mask)).unwrap();

    let bad = MemStore::new();
    for (ti, tj) in [(0, 0), (1, 0), (1, 1)] {
        let mut right = full.right(ti, tj).unwrap();
        if tj == 0 {
            right = Boundary::filled(right.len(), NEG_INF, NEG_INF, NEG_INF);
        }
        let r = TileResult {
            bottom: full.bottom(ti, tj).unwrap(),
            right,
            best: (0, 0, 0),
            lod: Vec::new(),
        };
        bad.put(grid.coords(ti, tj), &r).unwrap();
    }
    match traceback_masked(&p, &sum, &bad, Some(&mask)) {
        Err(AwError::Store(msg)) => {
            assert!(msg.contains("skipped tile (0,1)"), "{msg}")
        }
        other => panic!("expected Store error, got {other:?}"),
    }
}
