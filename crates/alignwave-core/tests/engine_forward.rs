//! Tiled forward wavefront: grid, checkpoint stores and `run_forward`
//! against the full-matrix reference.

use std::collections::HashSet;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use alignwave_core::dp::reference;
use alignwave_core::*;
use proptest::prelude::*;

const DNA: &[u8] = b"ACGT";
const AA: &[u8] = b"ARNDCQEGHILKMFPSTWYV";
const MODES: [Mode; 4] = [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs];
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

/// Run the engine with `store` once per available explicit kernel (Scalar
/// and every SIMD kernel this machine has) and check each run against the
/// reference: score, end cell, recorded kernel, every tile's `best` and
/// `lod`, and the corner rule.
fn check_with_store(
    mode: Mode,
    gaps: GapModel,
    s: &dyn CellScorer,
    tile: usize,
    store: &dyn CheckpointStore,
) {
    let (score, _ops, _start, end) = reference::full_dp(mode, gaps, s);
    let (rh, _, _) = reference::full_matrices(mode, gaps, s);
    for kernel in KernelKind::available() {
        check_kernel_with_store(mode, gaps, s, tile, store, kernel, (score, end), &rh);
    }
}

#[allow(clippy::too_many_arguments)]
fn check_kernel_with_store(
    mode: Mode,
    gaps: GapModel,
    s: &dyn CellScorer,
    tile: usize,
    store: &dyn CheckpointStore,
    kernel: KernelKind,
    (score, end): (i32, (usize, usize)),
    rh: &[i32],
) {
    let (m, n) = (s.rows(), s.cols());
    let grid = TileGrid { m, n, tile };
    let p = DpProblem {
        kernel,
        ..problem(mode, gaps, s)
    };
    let sum = run_forward(&p, grid, store, &NoProgress).unwrap();
    let ctx = format!("{kernel:?} {mode:?} m={m} n={n} tile={tile} {gaps:?}");
    assert_eq!(sum.kernel, kernel, "kernel {ctx}");
    assert_eq!(sum.score, score, "score {ctx}");
    assert_eq!(sum.end, end, "end {ctx}");
    assert_eq!(sum.grid, grid, "grid {ctx}");

    let w = n + 1;
    for ti in 0..grid.tiles_r() {
        for tj in 0..grid.tiles_c() {
            let t = grid.coords(ti, tj);
            // best: max H over the tile, ties to the smallest (i, j)
            let mut best = (i32::MIN, 0, 0);
            for i in t.r0..t.r1 {
                for j in t.c0..t.c1 {
                    if rh[i * w + j] > best.0 {
                        best = (rh[i * w + j], i, j);
                    }
                }
            }
            assert_eq!(store.best(ti, tj).unwrap(), best, "best ({ti},{tj}) {ctx}");
            // lod
            let (h, wd) = (t.height(), t.width());
            let (gh, gw) = (h.min(16), wd.min(16));
            let mut lod = vec![i32::MIN; gh * gw];
            for i in t.r0..t.r1 {
                for j in t.c0..t.c1 {
                    let k = ((i - t.r0) * gh / h) * gw + (j - t.c0) * gw / wd;
                    lod[k] = lod[k].max(rh[i * w + j]);
                }
            }
            assert_eq!(store.lod(ti, tj).unwrap(), lod, "lod ({ti},{tj}) {ctx}");
            // bottom / right are the reference's last row / col of the tile
            let bottom = store.bottom(ti, tj).unwrap();
            assert_eq!(bottom.h.len(), wd + 1);
            for k in 0..=wd {
                assert_eq!(bottom.h[k], rh[(t.r1 - 1) * w + t.c0 - 1 + k]);
            }
            let right = store.right(ti, tj).unwrap();
            assert_eq!(right.h.len(), h);
            for k in 0..h {
                assert_eq!(right.h[k], rh[(t.r0 + k) * w + t.c1 - 1]);
            }
            // corner rule: bottom(ti-1, tj)[0] == right(ti-1, tj-1)[last]
            if ti > 0 && tj > 0 {
                let above = store.bottom(ti - 1, tj).unwrap();
                let diag = store.right(ti - 1, tj - 1).unwrap();
                let last = diag.h.len() - 1;
                assert_eq!(above.h[0], diag.h[last], "corner H ({ti},{tj}) {ctx}");
                assert_eq!(above.e[0], diag.e[last], "corner E ({ti},{tj}) {ctx}");
                assert_eq!(above.f[0], diag.f[last], "corner F ({ti},{tj}) {ctx}");
            }
            // top_for / left_for agree with the reference
            let top = top_for(&p, grid, store, ti, tj).unwrap();
            assert_eq!(top.h.len(), wd + 1);
            for k in 0..=wd {
                assert_eq!(top.h[k], rh[(t.r0 - 1) * w + t.c0 - 1 + k]);
            }
            let left = left_for(&p, grid, store, ti, tj).unwrap();
            assert_eq!(left.h.len(), h);
            for k in 0..h {
                assert_eq!(left.h[k], rh[(t.r0 + k) * w + t.c0 - 1]);
            }
        }
    }
}

fn check(mode: Mode, gaps: GapModel, s: &dyn CellScorer, tile: usize) {
    check_with_store(mode, gaps, s, tile, &MemStore::new());
}

fn check_all_modes(a: &[u8], b: &[u8], protein: bool, gaps: GapModel, tile: usize) {
    let mat = matrix(protein);
    let rs = ResidueScorer::new(a, b, &mat);
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal] {
        check(mode, gaps, &rs, tile);
    }
    let ls = LcsScorer::new(a, b);
    check(Mode::Lcs, LCS_GAPS, &ls, tile);
}

fn pseudo_seq(alpha: &[u8], len: usize, seed: usize) -> Vec<u8> {
    (0..len)
        .map(|k| alpha[(k * 7 + seed * 13 + (k * k) % 5) % alpha.len()])
        .collect()
}

// ---------- strategies ----------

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
    fn forward_equals_reference((a, b, protein, gaps, tile) in case()) {
        check_all_modes(&a, &b, protein, gaps, tile);
    }

    #[test]
    fn wavefronts_cover_every_tile_once(m in 1usize..=300, n in 1usize..=300, tile in 1usize..=40) {
        let g = TileGrid { m, n, tile };
        prop_assert_eq!(g.tiles_r(), m.div_ceil(tile));
        prop_assert_eq!(g.tiles_c(), n.div_ceil(tile));
        let wfs = g.wavefronts();
        prop_assert_eq!(wfs.len(), g.tiles_r() + g.tiles_c() - 1);
        let mut seen = HashSet::new();
        for (d, wf) in wfs.iter().enumerate() {
            prop_assert!(!wf.is_empty());
            for (k, t) in wf.iter().enumerate() {
                prop_assert_eq!(t.ti + t.tj, d, "ti+tj constant and ordered");
                if k > 0 {
                    prop_assert!(wf[k - 1].ti < t.ti, "ordered by ti");
                }
                prop_assert_eq!(*t, g.coords(t.ti, t.tj));
                prop_assert!(seen.insert((t.ti, t.tj)), "tile seen twice");
            }
        }
        prop_assert_eq!(seen.len(), g.tiles_r() * g.tiles_c());
        // coords partition 1..=m x 1..=n
        let mut rows = 1;
        for ti in 0..g.tiles_r() {
            let t = g.coords(ti, 0);
            prop_assert_eq!(t.r0, rows);
            prop_assert!(t.height() >= 1 && t.height() <= tile);
            rows = t.r1;
        }
        prop_assert_eq!(rows, m + 1);
        let mut cols = 1;
        for tj in 0..g.tiles_c() {
            let t = g.coords(0, tj);
            prop_assert_eq!(t.c0, cols);
            prop_assert!(t.width() >= 1 && t.width() <= tile);
            cols = t.c1;
        }
        prop_assert_eq!(cols, n + 1);
    }
}

// ---------- explicit shapes ----------

#[test]
fn one_by_one() {
    let g = GapModel::new(-5.0, -1.0).unwrap();
    for tile in [1, 2, 7, 64, 256] {
        for (a, b) in [(&b"A"[..], &b"A"[..]), (b"A", b"C")] {
            check_all_modes(a, b, false, g, tile);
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
fn local_all_nonpositive_ends_at_origin() {
    // Every pair mismatches: local score 0 at (0, 0).
    let mat = SubstMatrix::simple(1.0, -1.0, DNA).unwrap();
    let a = b"AAAAAAAAAAAA";
    let b = b"CCCCCCCCC";
    let s = ResidueScorer::new(a, b, &mat);
    let g = GapModel::new(-2.0, -1.0).unwrap();
    for tile in [1, 2, 7, 64] {
        let sum = run_forward(
            &problem(Mode::Local, g, &s),
            TileGrid { m: 12, n: 9, tile },
            &MemStore::new(),
            &NoProgress,
        )
        .unwrap();
        assert_eq!((sum.score, sum.end), (0, (0, 0)));
        check(Mode::Local, g, &s, tile);
    }
}

#[test]
fn semiglobal_edge_end_cells() {
    // All mismatches with harsh gaps: the best semiglobal end is an H = 0
    // edge cell, (0, n) being the smallest.
    let mat = SubstMatrix::simple(1.0, -4.0, DNA).unwrap();
    let s = ResidueScorer::new(b"AAAAAAA", b"CCCCC", &mat);
    let g = GapModel::new(-10.0, -10.0).unwrap();
    for tile in [1, 2, 3, 64] {
        check(Mode::SemiGlobal, g, &s, tile);
    }
}

// ---------- stores ----------

#[test]
fn dir_store_round_trip_matches_mem_store() {
    let a = pseudo_seq(AA, 211, 7);
    let b = pseudo_seq(AA, 173, 8);
    let mat = matrix(true);
    let s = ResidueScorer::new(&a, &b, &mat);
    let g = GapModel::new(-11.0, -1.0).unwrap();
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal] {
        let tmp = tempfile::tempdir().unwrap();
        let run = tmp.path().join("dp").join("run1");
        let dir = DirStore::new(run.clone()).unwrap();
        check_with_store(mode, g, &s, 37, &dir);
        let grid = TileGrid {
            m: a.len(),
            n: b.len(),
            tile: 37,
        };
        assert!(run.join("t_0_0.awdp").is_file());
        assert!(run.join("t_5_4.awdp").is_file());
        let mem = MemStore::new();
        let p = problem(mode, g, &s);
        let s_mem = run_forward(&p, grid, &mem, &NoProgress).unwrap();
        let s_dir = run_forward(&p, grid, &dir, &NoProgress).unwrap();
        assert_eq!(s_mem, s_dir);
        for ti in 0..grid.tiles_r() {
            for tj in 0..grid.tiles_c() {
                assert_eq!(mem.bottom(ti, tj).unwrap(), dir.bottom(ti, tj).unwrap());
                assert_eq!(mem.right(ti, tj).unwrap(), dir.right(ti, tj).unwrap());
                assert_eq!(mem.best(ti, tj).unwrap(), dir.best(ti, tj).unwrap());
                assert_eq!(mem.lod(ti, tj).unwrap(), dir.lod(ti, tj).unwrap());
            }
        }
    }
}

#[test]
fn missing_tile_is_store_error() {
    let mem = MemStore::new();
    match mem.bottom(3, 4) {
        Err(AwError::Store(msg)) => assert!(msg.contains("tile (3,4) not found"), "{msg}"),
        other => panic!("expected Store error, got {other:?}"),
    }
    let tmp = tempfile::tempdir().unwrap();
    let dir = DirStore::new(tmp.path().join("run")).unwrap();
    for r in [
        dir.bottom(3, 4).map(|_| ()),
        dir.right(3, 4).map(|_| ()),
        dir.lod(3, 4).map(|_| ()),
        dir.best(3, 4).map(|_| ()),
    ] {
        match r {
            Err(AwError::Store(msg)) => assert!(msg.contains("tile (3,4) not found"), "{msg}"),
            other => panic!("expected Store error, got {other:?}"),
        }
    }
}

#[test]
fn corrupt_tile_file_is_store_error() {
    let tmp = tempfile::tempdir().unwrap();
    let run = tmp.path().join("run");
    let dir = DirStore::new(run.clone()).unwrap();
    let mat = matrix(false);
    let s = ResidueScorer::new(b"ACGTACGT", b"ACGGT", &mat);
    let g = GapModel::new(-5.0, -1.0).unwrap();
    run_forward(
        &problem(Mode::Global, g, &s),
        TileGrid {
            m: 8,
            n: 5,
            tile: 3,
        },
        &dir,
        &NoProgress,
    )
    .unwrap();
    let path = run.join("t_1_1.awdp");
    // truncated
    let bytes = std::fs::read(&path).unwrap();
    std::fs::write(&path, &bytes[..bytes.len() / 2]).unwrap();
    match dir.bottom(1, 1) {
        Err(AwError::Store(msg)) => assert!(msg.contains("t_1_1.awdp"), "{msg}"),
        other => panic!("expected Store error, got {other:?}"),
    }
    // garbage
    std::fs::write(&path, b"not a tile").unwrap();
    assert!(matches!(dir.right(1, 1), Err(AwError::Store(_))));
    // a valid file for another tile under the wrong name
    std::fs::copy(run.join("t_0_0.awdp"), &path).unwrap();
    assert!(matches!(dir.best(1, 1), Err(AwError::Store(_))));
}

#[cfg(unix)]
#[test]
fn dir_store_in_read_only_dir_is_store_error() {
    use std::os::unix::fs::PermissionsExt;
    let tmp = tempfile::tempdir().unwrap();
    let ro = tmp.path().join("ro");
    std::fs::create_dir(&ro).unwrap();
    std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o555)).unwrap();
    // Root ignores permissions: skip if we can still write.
    let probe = ro.join("probe");
    if std::fs::write(&probe, b"x").is_ok() {
        let _ = std::fs::remove_file(&probe);
        std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o755)).unwrap();
        eprintln!("skipping: running with permission override (root?)");
        return;
    }
    let result = (|| {
        let dir = DirStore::new(ro.join("run"))?;
        let mat = matrix(false);
        let s = ResidueScorer::new(b"ACGT", b"ACG", &mat);
        run_forward(
            &problem(Mode::Global, GapModel::new(-5.0, -1.0).unwrap(), &s),
            TileGrid {
                m: 4,
                n: 3,
                tile: 2,
            },
            &dir,
            &NoProgress,
        )
        .map(|_| ())
    })();
    std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o755)).unwrap();
    match result {
        Err(AwError::Store(msg)) => assert!(msg.contains("ro"), "{msg}"),
        other => panic!("expected Store error, got {other:?}"),
    }
}

fn tiny_tile() -> (TileCoords, TileResult) {
    (
        TileCoords {
            ti: 0,
            tj: 0,
            r0: 0,
            r1: 2,
            c0: 0,
            c1: 2,
        },
        TileResult {
            bottom: Boundary::filled(3, 1, 2, 3),
            right: Boundary::filled(2, 4, 5, 6),
            best: (7, 1, 1),
            lod: vec![1, 2, 3, 4],
        },
    )
}

fn names(dir: &std::path::Path) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    v.sort();
    v
}

#[test]
fn dir_store_put_leaves_no_tmp_files() {
    let tmp = tempfile::tempdir().unwrap();
    let run = tmp.path().join("run");
    let dir = DirStore::new(run.clone()).unwrap();
    let (t, r) = tiny_tile();
    dir.set_meta(alignwave_core::io::TileMeta {
        mode: Mode::Global,
        gaps: GapModel {
            open: -20,
            extend: -4,
        },
    });
    dir.put(t, &r).unwrap();
    assert_eq!(names(&run), vec!["t_0_0.awdp".to_string()]);
    assert_eq!(dir.best(0, 0).unwrap(), (7, 1, 1));
}

#[test]
fn dir_store_failed_write_leaves_no_tmp_or_partial_tile() {
    let tmp = tempfile::tempdir().unwrap();
    let run = tmp.path().join("run");
    let dir = DirStore::new(run.clone()).unwrap();
    // A directory squats on the tile's final name, so the rename fails
    // deterministically (also as root) after the .tmp file was written.
    let squat = run.join("t_0_0.awdp");
    std::fs::create_dir(&squat).unwrap();
    let (t, r) = tiny_tile();
    dir.set_meta(alignwave_core::io::TileMeta {
        mode: Mode::Global,
        gaps: GapModel {
            open: -20,
            extend: -4,
        },
    });
    match dir.put(t, &r) {
        Err(AwError::Store(msg)) => assert!(msg.contains("t_0_0.awdp"), "{msg}"),
        other => panic!("expected Store error, got {other:?}"),
    }
    assert_eq!(names(&run), vec!["t_0_0.awdp".to_string()]);
    assert!(squat.is_dir(), "no tile file may replace the squatter");
    assert_eq!(std::fs::read_dir(&squat).unwrap().count(), 0);
}

#[test]
fn dir_store_failed_tmp_create_writes_no_tile() {
    let tmp = tempfile::tempdir().unwrap();
    let run = tmp.path().join("run");
    let dir = DirStore::new(run.clone()).unwrap();
    // A directory squats on the temp name, so creating the temp file fails
    // (also as root). Nothing may be written under the final tile name.
    std::fs::create_dir(run.join("t_0_0.awdp.tmp")).unwrap();
    let (t, r) = tiny_tile();
    dir.set_meta(alignwave_core::io::TileMeta {
        mode: Mode::Global,
        gaps: GapModel {
            open: -20,
            extend: -4,
        },
    });
    match dir.put(t, &r) {
        Err(AwError::Store(msg)) => assert!(msg.contains("t_0_0.awdp"), "{msg}"),
        other => panic!("expected Store error, got {other:?}"),
    }
    assert!(!run.join("t_0_0.awdp").exists());
}

/// A store whose `put` fails on one tile, and that records every put.
struct FailingStore {
    inner: MemStore,
    fail_at: (usize, usize),
    puts: Mutex<Vec<(usize, usize)>>,
}

impl CheckpointStore for FailingStore {
    fn put(&self, t: TileCoords, r: &TileResult) -> Result<()> {
        self.puts.lock().unwrap().push((t.ti, t.tj));
        if (t.ti, t.tj) == self.fail_at {
            return Err(AwError::Store(format!(
                "injected failure at {:?}",
                self.fail_at
            )));
        }
        self.inner.put(t, r)
    }
    fn bottom(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.inner.bottom(ti, tj)
    }
    fn right(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.inner.right(ti, tj)
    }
    fn lod(&self, ti: usize, tj: usize) -> Result<Vec<i32>> {
        self.inner.lod(ti, tj)
    }
    fn best(&self, ti: usize, tj: usize) -> Result<(i32, usize, usize)> {
        self.inner.best(ti, tj)
    }
}

#[test]
fn store_put_failure_aborts_run() {
    let a = pseudo_seq(DNA, 50, 1);
    let b = pseudo_seq(DNA, 40, 2);
    let mat = matrix(false);
    let s = ResidueScorer::new(&a, &b, &mat);
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let store = FailingStore {
        inner: MemStore::new(),
        fail_at: (2, 1),
        puts: Mutex::new(Vec::new()),
    };
    let r = run_forward(
        &problem(Mode::Global, g, &s),
        TileGrid {
            m: 50,
            n: 40,
            tile: 10,
        },
        &store,
        &NoProgress,
    );
    match r {
        Err(AwError::Store(msg)) => assert_eq!(msg, "injected failure at (2, 1)"),
        other => panic!("expected the injected Store error, got {other:?}"),
    }
    let puts = store.puts.lock().unwrap();
    assert!(puts.contains(&(2, 1)));
    assert!(
        puts.iter().all(|&(ti, tj)| ti + tj <= 3),
        "a later wavefront ran: {puts:?}"
    );
}

// ---------- kernels, progress, sequential path ----------

#[test]
fn unavailable_kernels_are_unsupported() {
    let mat = matrix(false);
    let s = ResidueScorer::new(b"ACGT", b"ACGT", &mat);
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let grid = TileGrid {
        m: 4,
        n: 4,
        tile: 2,
    };
    let unavailable: Vec<_> = [KernelKind::Avx2, KernelKind::Neon, KernelKind::Simd128]
        .into_iter()
        .filter(|k| !k.is_available())
        .collect();
    assert!(!unavailable.is_empty(), "no target has every SIMD kernel");
    for kind in unavailable {
        let p = DpProblem {
            mode: Mode::Global,
            gaps: g,
            scorer: &s,
            kernel: kind,
        };
        let store = MemStore::new();
        match run_forward(&p, grid, &store, &NoProgress) {
            Err(AwError::Unsupported(msg)) => assert_eq!(
                msg,
                format!(
                    "{} kernel is not available on this machine or build",
                    kind.name()
                )
            ),
            other => panic!("expected Unsupported, got {other:?}"),
        }
        assert!(store.bottom(0, 0).is_err(), "no tile may run");
    }
    for kind in [KernelKind::Auto, KernelKind::Scalar] {
        let p = DpProblem {
            mode: Mode::Global,
            gaps: g,
            scorer: &s,
            kernel: kind,
        };
        let sum = run_forward(&p, grid, &MemStore::new(), &NoProgress).unwrap();
        assert_eq!(sum.score, reference::full_dp(Mode::Global, g, &s).0);
        assert_eq!(sum.kernel, kind.resolve().unwrap());
    }
}

#[test]
fn zero_tile_size_is_invalid_input() {
    let mat = matrix(false);
    let s = ResidueScorer::new(b"ACGT", b"ACGT", &mat);
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let r = run_forward(
        &problem(Mode::Global, g, &s),
        TileGrid {
            m: 4,
            n: 4,
            tile: 0,
        },
        &MemStore::new(),
        &NoProgress,
    );
    assert!(matches!(r, Err(AwError::InvalidInput(_))));
}

#[derive(Default)]
struct Recorder(Mutex<Vec<ProgressEvent>>);

impl ProgressSink for Recorder {
    fn event(&self, e: ProgressEvent) {
        self.0.lock().unwrap().push(e);
    }
}

#[test]
fn progress_events_per_wavefront() {
    let a = pseudo_seq(DNA, 23, 1);
    let b = pseudo_seq(DNA, 15, 2);
    let mat = matrix(false);
    let s = ResidueScorer::new(&a, &b, &mat);
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let grid = TileGrid {
        m: 23,
        n: 15,
        tile: 5,
    }; // 5 x 3 tiles
    let rec = Recorder::default();
    run_forward(&problem(Mode::Local, g, &s), grid, &MemStore::new(), &rec).unwrap();
    let ev = rec.0.into_inner().unwrap();
    let id = "dp.forward".to_string();
    let mut want = vec![ProgressEvent::StageStart {
        id: id.clone(),
        label: "DP forward".into(),
        total: 15,
    }];
    for wf in grid.wavefronts() {
        want.push(ProgressEvent::Advance {
            id: id.clone(),
            n: wf.len() as u64,
        });
    }
    want.push(ProgressEvent::StageEnd { id });
    assert_eq!(ev, want);
}

#[test]
fn sequential_and_parallel_agree() {
    let a = pseudo_seq(AA, 190, 3);
    let b = pseudo_seq(AA, 260, 4);
    let mat = matrix(true);
    let s = ResidueScorer::new(&a, &b, &mat);
    let g = GapModel::new(-11.0, -1.0).unwrap();
    let grid = TileGrid {
        m: a.len(),
        n: b.len(),
        tile: 16,
    };
    let ls = LcsScorer::new(&a, &b);
    for mode in MODES {
        let p = if mode == Mode::Lcs {
            problem(mode, LCS_GAPS, &ls)
        } else {
            problem(mode, g, &s)
        };
        let (par, seq) = (MemStore::new(), MemStore::new());
        let s1 = run_forward(&p, grid, &par, &NoProgress).unwrap();
        let s2 = alignwave_core::dp::engine::run_forward_sequential(&p, grid, &seq, &NoProgress)
            .unwrap();
        assert_eq!(s1, s2);
        for ti in 0..grid.tiles_r() {
            for tj in 0..grid.tiles_c() {
                assert_eq!(par.bottom(ti, tj).unwrap(), seq.bottom(ti, tj).unwrap());
                assert_eq!(par.right(ti, tj).unwrap(), seq.right(ti, tj).unwrap());
                assert_eq!(par.best(ti, tj).unwrap(), seq.best(ti, tj).unwrap());
                assert_eq!(par.lod(ti, tj).unwrap(), seq.lod(ti, tj).unwrap());
            }
        }
    }
}

#[test]
fn puts_counted_once_per_tile() {
    static PUTS: AtomicUsize = AtomicUsize::new(0);
    struct Counting(MemStore);
    impl CheckpointStore for Counting {
        fn put(&self, t: TileCoords, r: &TileResult) -> Result<()> {
            PUTS.fetch_add(1, Ordering::SeqCst);
            self.0.put(t, r)
        }
        fn bottom(&self, ti: usize, tj: usize) -> Result<Boundary> {
            self.0.bottom(ti, tj)
        }
        fn right(&self, ti: usize, tj: usize) -> Result<Boundary> {
            self.0.right(ti, tj)
        }
        fn lod(&self, ti: usize, tj: usize) -> Result<Vec<i32>> {
            self.0.lod(ti, tj)
        }
        fn best(&self, ti: usize, tj: usize) -> Result<(i32, usize, usize)> {
            self.0.best(ti, tj)
        }
    }
    let mat = matrix(false);
    let a = pseudo_seq(DNA, 33, 1);
    let b = pseudo_seq(DNA, 29, 2);
    let s = ResidueScorer::new(&a, &b, &mat);
    let grid = TileGrid {
        m: 33,
        n: 29,
        tile: 4,
    };
    run_forward(
        &problem(Mode::Global, GapModel::new(-5.0, -1.0).unwrap(), &s),
        grid,
        &Counting(MemStore::new()),
        &NoProgress,
    )
    .unwrap();
    assert_eq!(PUTS.load(Ordering::SeqCst), grid.tiles_r() * grid.tiles_c());
}

#[test]
fn empty_sequences_match_reference() {
    let mat = matrix(false);
    let g = GapModel::new(-5.0, -1.0).unwrap();
    for (a, b) in [(&b""[..], &b"ACGT"[..]), (b"ACG", b""), (b"", b"")] {
        let s = ResidueScorer::new(a, b, &mat);
        for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal] {
            let sum = run_forward(
                &problem(mode, g, &s),
                TileGrid {
                    m: a.len(),
                    n: b.len(),
                    tile: 3,
                },
                &MemStore::new(),
                &NoProgress,
            )
            .unwrap();
            let (score, _, _, end) = reference::full_dp(mode, g, &s);
            assert_eq!((sum.score, sum.end), (score, end), "{mode:?} {a:?} {b:?}");
        }
    }
}

// ---------- EndTracker and driving tiles one by one ----------

/// Filling tiles one by one in any wavefront-respecting order (here the
/// wavefronts reversed within each anti-diagonal), with boundaries from
/// `top_for_masked` / `left_for_masked` and the end cell from
/// [`EndTracker`], gives exactly `run_forward`'s summary and tiles, also
/// under a band mask. This is how the browser's worker pool drives tiles.
#[test]
fn end_tracker_and_tile_by_tile_equal_run_forward() {
    use alignwave_core::dp::{left_for_masked, top_for_masked, EndTracker};
    let a = pseudo_seq(AA, 37, 3);
    let b = pseudo_seq(AA, 29, 11);
    let m = matrix(true);
    let rs = ResidueScorer::new(&a, &b, &m);
    let ls = LcsScorer::new(&a, &b);
    let g = GapModel::new(-5.0, -1.0).unwrap();
    for mode in MODES {
        let (gaps, scorer): (GapModel, &dyn CellScorer) = if mode == Mode::Lcs {
            (LCS_GAPS, &ls)
        } else {
            (g, &rs)
        };
        let p = problem(mode, gaps, scorer);
        let grid = TileGrid {
            m: a.len(),
            n: b.len(),
            tile: 8,
        };
        for mask in [None, Some(TileMask::band(grid, -10, 4))] {
            let want_store = MemStore::new();
            let want =
                run_forward_masked(&p, grid, &want_store, &NoProgress, mask.as_ref()).unwrap();
            let store = MemStore::new();
            let mut end = EndTracker::new(mode, gaps, grid);
            let kernel = KernelKind::Auto.resolve().unwrap();
            for wf in grid.wavefronts() {
                for t in wf.iter().rev() {
                    if mask.as_ref().is_some_and(|mk| !mk.computed(t.ti, t.tj)) {
                        continue;
                    }
                    let top = top_for_masked(&p, grid, &store, mask.as_ref(), t.ti, t.tj).unwrap();
                    let left =
                        left_for_masked(&p, grid, &store, mask.as_ref(), t.ti, t.tj).unwrap();
                    let r = fill_tile(kernel, mode, gaps, scorer, *t, &top, &left, None);
                    end.add(t, &r);
                    // Offering a tile twice changes nothing.
                    end.add(t, &r);
                    store.put(*t, &r).unwrap();
                }
            }
            let (score, i, j) = end.finish();
            assert_eq!((score, (i, j)), (want.score, want.end), "{mode:?} {mask:?}");
            for wf in grid.wavefronts() {
                for t in wf {
                    assert_eq!(store.contains(t.ti, t.tj), want_store.contains(t.ti, t.tj));
                    if store.contains(t.ti, t.tj) {
                        assert_eq!(
                            store.bottom(t.ti, t.tj).unwrap(),
                            want_store.bottom(t.ti, t.tj).unwrap()
                        );
                        assert_eq!(
                            store.right(t.ti, t.tj).unwrap(),
                            want_store.right(t.ti, t.tj).unwrap()
                        );
                        assert_eq!(
                            store.lod(t.ti, t.tj).unwrap(),
                            want_store.lod(t.ti, t.tj).unwrap()
                        );
                    }
                }
            }
        }
    }
}
