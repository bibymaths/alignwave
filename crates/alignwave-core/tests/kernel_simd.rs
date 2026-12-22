//! SIMD tile kernels and kernel dispatch.
//!
//! Every available SIMD kernel must reproduce `fill_tile_scalar` bit for
//! bit: bottom, right, best, lod and (with `keep`) every H/E/F cell, ties and
//! `NEG_INF` clamping included. Tiles are taken at random positions inside a
//! random DP, with their boundaries read from the full-matrix reference, and
//! also with arbitrary boundaries.
//!
//! On wasm32 this file runs under `wasm-bindgen-test` in Node (proptest does
//! not build there); the seeded tests cover the same cases with a
//! deterministic PRNG.

use alignwave_core::dp::reference;
use alignwave_core::*;
#[cfg(target_arch = "wasm32")]
use wasm_bindgen_test::wasm_bindgen_test as test;

const DNA: &[u8] = b"ACGT";
const AA: &[u8] = b"ARNDCQEGHILKMFPSTWYV";
const MODES: [Mode; 4] = [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs];
const LCS_GAPS: GapModel = GapModel { open: 0, extend: 0 };
const ALL_KINDS: [KernelKind; 5] = [
    KernelKind::Auto,
    KernelKind::Scalar,
    KernelKind::Avx2,
    KernelKind::Neon,
    KernelKind::Simd128,
];

// ---------- helpers ----------

/// SplitMix64: a tiny deterministic PRNG for the seeded tests.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform in `lo..=hi`.
    fn range(&mut self, lo: i64, hi: i64) -> i64 {
        lo + (self.next() % (hi - lo + 1) as u64) as i64
    }
}

fn seq(alpha: &[u8], len: usize, rng: &mut Rng) -> Vec<u8> {
    (0..len)
        .map(|_| alpha[rng.range(0, alpha.len() as i64 - 1) as usize])
        .collect()
}

fn matrix(protein: bool) -> SubstMatrix {
    if protein {
        SubstMatrix::builtin("BLOSUM62").unwrap()
    } else {
        SubstMatrix::builtin("EDNAFULL").unwrap()
    }
}

/// The SIMD kernels available on this machine/build.
fn simd_kinds() -> Vec<KernelKind> {
    KernelKind::available()
        .into_iter()
        .filter(|&k| k != KernelKind::Scalar)
        .collect()
}

/// `kind` must match the scalar kernel on this tile, with and without
/// `keep`.
#[allow(clippy::too_many_arguments)]
fn assert_matches_scalar(
    kind: KernelKind,
    mode: Mode,
    gaps: GapModel,
    s: &dyn CellScorer,
    t: TileCoords,
    top: &Boundary,
    left: &Boundary,
    ctx: &str,
) {
    let want = fill_tile_scalar(mode, gaps, s, t, top, left, None);
    let got = fill_tile(kind, mode, gaps, s, t, top, left, None);
    let ctx = format!("{kind:?} {mode:?} {gaps:?} {t:?} {ctx}");
    assert_eq!(got.bottom, want.bottom, "bottom {ctx}");
    assert_eq!(got.right, want.right, "right {ctx}");
    assert_eq!(got.best, want.best, "best {ctx}");
    assert_eq!(got.lod, want.lod, "lod {ctx}");

    let mut kw = TileCells::default();
    let want_k = fill_tile_scalar(mode, gaps, s, t, top, left, Some(&mut kw));
    // Stale contents must be replaced, not appended to.
    let mut kg = TileCells {
        coords: TileCoords::default(),
        h: vec![7; 3],
        e: vec![7; 3],
        f: vec![7; 3],
    };
    let got_k = fill_tile(kind, mode, gaps, s, t, top, left, Some(&mut kg));
    assert_eq!(got_k, want_k, "TileResult with keep {ctx}");
    assert_eq!(got_k, got, "keep changes the result {ctx}");
    assert_eq!(kg.coords, kw.coords, "keep coords {ctx}");
    assert_eq!(kg.h, kw.h, "kept H {ctx}");
    assert_eq!(kg.e, kw.e, "kept E {ctx}");
    assert_eq!(kg.f, kw.f, "kept F {ctx}");
}

/// In-range inputs must be computed by the vector path itself, not handed
/// to the scalar fallback (otherwise the equivalence tests prove nothing).
#[allow(clippy::too_many_arguments)]
fn assert_vector_path(
    kind: KernelKind,
    mode: Mode,
    gaps: GapModel,
    s: &dyn CellScorer,
    t: TileCoords,
    top: &Boundary,
    left: &Boundary,
    ctx: &str,
) {
    let r = dp::kernel::fill_tile_simd_only(kind, mode, gaps, s, t, top, left, None);
    assert!(r.is_some(), "{kind:?} fell back to scalar: {ctx}");
}

/// One random tile case.
#[derive(Debug, Clone, Copy)]
struct Case {
    mode: Mode,
    protein: bool,
    gaps: GapModel,
    h: usize,
    w: usize,
    /// Rows / cols of the DP above / left of the tile.
    off_r: usize,
    off_c: usize,
    /// Rows / cols of the DP below / right of the tile.
    extra_r: usize,
    extra_c: usize,
    seed: u64,
}

/// Tile at `(off_r + 1, off_c + 1)` inside a random DP, boundaries from the
/// full-matrix reference, so the tile sees reachable states (including
/// non-origin tiles with real E/F values on their edges).
fn check_reference_tile(c: Case) {
    let mut rng = Rng(c.seed);
    let alpha = if c.protein { AA } else { DNA };
    let a = seq(alpha, c.off_r + c.h + c.extra_r, &mut rng);
    let b = seq(alpha, c.off_c + c.w + c.extra_c, &mut rng);
    let mat = matrix(c.protein);
    let rs = ResidueScorer::new(&a, &b, &mat);
    let ls = LcsScorer::new(&a, &b);
    let (s, gaps): (&dyn CellScorer, GapModel) = if c.mode == Mode::Lcs {
        (&ls, LCS_GAPS)
    } else {
        (&rs, c.gaps)
    };
    let (rh, re, rf) = reference::full_matrices(c.mode, gaps, s);
    let wd = b.len() + 1;
    let (r0, c0) = (c.off_r + 1, c.off_c + 1);
    let t = TileCoords {
        ti: 0,
        tj: 0,
        r0,
        r1: r0 + c.h,
        c0,
        c1: c0 + c.w,
    };
    let at = |i: usize, j: usize| (rh[i * wd + j], re[i * wd + j], rf[i * wd + j]);
    let mut top = Boundary::filled(c.w + 1, 0, 0, 0);
    for k in 0..=c.w {
        (top.h[k], top.e[k], top.f[k]) = at(r0 - 1, c0 - 1 + k);
    }
    let mut left = Boundary::filled(c.h, 0, 0, 0);
    for k in 0..c.h {
        (left.h[k], left.e[k], left.f[k]) = at(r0 + k, c0 - 1);
    }
    let ctx = format!("{c:?}");
    for kind in simd_kinds() {
        assert_vector_path(kind, c.mode, gaps, s, t, &top, &left, &ctx);
        assert_matches_scalar(kind, c.mode, gaps, s, t, &top, &left, &ctx);
    }
}

/// A boundary value: often `NEG_INF`, otherwise anything in a wide range.
fn edge_value(rng: &mut Rng) -> i32 {
    match rng.range(0, 3) {
        0 => NEG_INF,
        1 => rng.range(-40, 40) as i32,
        _ => rng.range(-5000, 5000) as i32,
    }
}

/// Tile with arbitrary boundaries (not reachable states): exactness must
/// not depend on any invariant of the edges.
fn check_random_boundary_tile(c: Case) {
    let mut rng = Rng(c.seed);
    let alpha = if c.protein { AA } else { DNA };
    let a = seq(alpha, c.off_r + c.h + c.extra_r, &mut rng);
    let b = seq(alpha, c.off_c + c.w + c.extra_c, &mut rng);
    let mat = matrix(c.protein);
    let rs = ResidueScorer::new(&a, &b, &mat);
    let ls = LcsScorer::new(&a, &b);
    let (s, gaps): (&dyn CellScorer, GapModel) = if c.mode == Mode::Lcs {
        (&ls, LCS_GAPS)
    } else {
        (&rs, c.gaps)
    };
    let (r0, c0) = (c.off_r + 1, c.off_c + 1);
    let t = TileCoords {
        ti: 0,
        tj: 0,
        r0,
        r1: r0 + c.h,
        c0,
        c1: c0 + c.w,
    };
    let mut top = Boundary::filled(c.w + 1, 0, 0, 0);
    for k in 0..=c.w {
        top.h[k] = edge_value(&mut rng);
        top.e[k] = edge_value(&mut rng);
        top.f[k] = edge_value(&mut rng);
    }
    let mut left = Boundary::filled(c.h, 0, 0, 0);
    for k in 0..c.h {
        left.h[k] = edge_value(&mut rng);
        left.e[k] = edge_value(&mut rng);
        left.f[k] = edge_value(&mut rng);
    }
    let ctx = format!("random edges {c:?}");
    for kind in simd_kinds() {
        assert_vector_path(kind, c.mode, gaps, s, t, &top, &left, &ctx);
        assert_matches_scalar(kind, c.mode, gaps, s, t, &top, &left, &ctx);
    }
}

/// Affine (`open < extend`) or linear (`open == extend`) gaps, `<= 0`.
fn random_gaps(rng: &mut Rng) -> GapModel {
    let extend = rng.range(-8, 0) as i32;
    let open = if rng.range(0, 1) == 0 {
        extend
    } else {
        rng.range(-24, extend as i64) as i32
    };
    GapModel { open, extend }
}

fn random_case(rng: &mut Rng) -> Case {
    // Bias towards small tiles and widths around the lane counts.
    let dim = |rng: &mut Rng| match rng.range(0, 2) {
        0 => rng.range(1, 20) as usize,
        1 => rng.range(1, 80) as usize,
        _ => rng.range(1, 300) as usize,
    };
    Case {
        mode: MODES[rng.range(0, 3) as usize],
        protein: rng.range(0, 1) == 1,
        gaps: random_gaps(rng),
        h: dim(rng),
        w: dim(rng),
        off_r: rng.range(0, 40) as usize,
        off_c: rng.range(0, 40) as usize,
        extra_r: rng.range(0, 3) as usize,
        extra_c: rng.range(0, 3) as usize,
        seed: rng.next(),
    }
}

// ---------- equivalence: seeded (all targets, including wasm32) ----------

#[test]
fn kernels_match_scalar_seeded() {
    let mut rng = Rng(42);
    for _ in 0..24 {
        check_reference_tile(random_case(&mut rng));
    }
}

#[test]
fn kernels_match_scalar_random_boundaries_seeded() {
    let mut rng = Rng(43);
    for _ in 0..24 {
        check_random_boundary_tile(random_case(&mut rng));
    }
}

#[test]
fn kernels_match_scalar_every_small_shape() {
    // Every h, w in 1..=19 (all lane remainders for 4 and 8 lanes), every
    // mode, one affine and one linear gap model, DNA and protein.
    let mut rng = Rng(44);
    for h in 1..=19 {
        for w in 1..=19 {
            for (k, mode) in MODES.iter().enumerate() {
                let gaps = if (h + w + k) % 2 == 0 {
                    GapModel {
                        open: -11,
                        extend: -3,
                    }
                } else {
                    GapModel {
                        open: -4,
                        extend: -4,
                    }
                };
                check_reference_tile(Case {
                    mode: *mode,
                    protein: (h * w + k) % 2 == 0,
                    gaps,
                    h,
                    w,
                    off_r: rng.range(0, 9) as usize,
                    off_c: rng.range(0, 9) as usize,
                    extra_r: 0,
                    extra_c: 1,
                    seed: rng.next(),
                });
            }
        }
    }
}

// ---------- equivalence: proptest (native) ----------

#[cfg(not(target_arch = "wasm32"))]
mod props {
    use super::*;
    use proptest::prelude::*;

    fn gaps_strategy() -> impl Strategy<Value = GapModel> {
        prop_oneof![
            // affine: open <= extend <= 0
            (-8i32..=0)
                .prop_flat_map(|extend| (-24i32..=extend, Just(extend)))
                .prop_map(|(open, extend)| GapModel { open, extend }),
            // linear
            (-8i32..=0).prop_map(|g| GapModel { open: g, extend: g }),
        ]
    }

    prop_compose! {
        fn case()(
            mode in prop::sample::select(MODES.to_vec()),
            protein in any::<bool>(),
            gaps in gaps_strategy(),
            h in 1usize..=300,
            w in 1usize..=300,
            off_r in 0usize..=40,
            off_c in 0usize..=40,
            extra_r in 0usize..=3,
            extra_c in 0usize..=3,
            seed in any::<u64>(),
        ) -> Case {
            Case { mode, protein, gaps, h, w, off_r, off_c, extra_r, extra_c, seed }
        }
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(64))]

        #[test]
        fn kernels_match_scalar(c in case()) {
            check_reference_tile(c);
        }

        #[test]
        fn kernels_match_scalar_random_boundaries(c in case()) {
            check_random_boundary_tile(c);
        }
    }
}

// ---------- values outside the SIMD-safe range ----------

/// Every cell scores `v`.
struct ConstScorer {
    m: usize,
    n: usize,
    v: i32,
}

impl CellScorer for ConstScorer {
    fn rows(&self) -> usize {
        self.m
    }
    fn cols(&self) -> usize {
        self.n
    }
    fn fill_row(&self, _i: usize, _j0: usize, out: &mut [i32]) {
        out.fill(self.v);
    }
    fn is_match(&self, _i: usize, _j: usize) -> bool {
        self.v > 0
    }
}

#[test]
fn extreme_values_still_match_scalar() {
    let t = TileCoords {
        ti: 0,
        tj: 0,
        r0: 1,
        r1: 51,
        c0: 1,
        c1: 38,
    };
    let base = GapModel {
        open: -20,
        extend: -4,
    };
    let scores = [
        i32::MAX / 8, // saturates at i32::MAX within the tile
        i32::MAX,
        i32::MIN + 10, // below the wrap-free range
        -(1 << 30),
        4,
    ];
    let gap_models = [
        base,
        GapModel {
            open: i32::MIN / 2,
            extend: i32::MIN / 2,
        },
        GapModel {
            open: -(1 << 28),
            extend: -(1 << 27),
        },
        // positive extend: scalar semantics still apply
        GapModel {
            open: -4,
            extend: 2,
        },
    ];
    for kind in simd_kinds() {
        let s = ConstScorer { m: 60, n: 40, v: 4 };
        let (top, left) = (
            initial_top(Mode::Global, base, 1, 38),
            initial_left(Mode::Global, base, 1, 51),
        );
        assert_vector_path(kind, Mode::Global, base, &s, t, &top, &left, "in range");
        let s = ConstScorer {
            m: 60,
            n: 40,
            v: i32::MAX / 8,
        };
        let r = dp::kernel::fill_tile_simd_only(kind, Mode::Global, base, &s, t, &top, &left, None);
        assert!(
            r.is_none(),
            "{kind:?}: scores that saturate must use the scalar kernel"
        );
    }
    for &v in &scores {
        let s = ConstScorer { m: 60, n: 40, v };
        for &gaps in &gap_models {
            for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal] {
                let top = initial_top(mode, gaps, t.c0, t.c1);
                let left = initial_left(mode, gaps, t.r0, t.r1);
                for kind in simd_kinds() {
                    assert_matches_scalar(kind, mode, gaps, &s, t, &top, &left, "extreme");
                }
                // Boundaries below NEG_INF and near i32::MAX.
                let mut top2 = top.clone();
                let mut left2 = left.clone();
                top2.h[3] = i32::MIN;
                top2.f[5] = i32::MIN + 1;
                left2.e[2] = i32::MIN;
                left2.h[7] = i32::MAX - 3;
                top2.h[9] = i32::MAX;
                for kind in simd_kinds() {
                    assert_matches_scalar(kind, mode, gaps, &s, t, &top2, &left2, "extreme edges");
                }
            }
        }
    }
}

// ---------- resolve ----------

#[test]
fn auto_resolves_to_the_best_available_kernel() {
    let r = KernelKind::Auto.resolve().unwrap();
    assert_ne!(r, KernelKind::Auto, "resolved kind is never Auto");
    assert!(r.is_available());
    assert_eq!(r.resolve().unwrap(), r, "resolve is idempotent");
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") {
        assert_eq!(r, KernelKind::Avx2, "x86_64 with AVX2 must not run Scalar");
    }
    #[cfg(target_arch = "aarch64")]
    assert_eq!(r, KernelKind::Neon);
    #[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
    assert_eq!(r, KernelKind::Simd128);
}

#[test]
fn explicit_kinds_resolve_to_themselves_or_unsupported() {
    assert_eq!(KernelKind::Scalar.resolve().unwrap(), KernelKind::Scalar);
    let mut unavailable = Vec::new();
    #[cfg(target_arch = "x86_64")]
    unavailable.extend([KernelKind::Neon, KernelKind::Simd128]);
    #[cfg(target_arch = "aarch64")]
    unavailable.extend([KernelKind::Avx2, KernelKind::Simd128]);
    #[cfg(target_arch = "wasm32")]
    unavailable.extend([KernelKind::Avx2, KernelKind::Neon]);
    for k in unavailable {
        assert!(!k.is_available(), "{k:?}");
        match k.resolve() {
            Err(AwError::Unsupported(msg)) => assert!(msg.contains(k.name()), "{msg}"),
            other => panic!("{k:?}: expected Unsupported, got {other:?}"),
        }
    }
    for k in ALL_KINDS {
        match k.resolve() {
            Ok(r) if k == KernelKind::Auto => assert!(r.is_available()),
            Ok(r) => assert_eq!(r, k),
            Err(AwError::Unsupported(_)) => assert!(!KernelKind::available().contains(&k)),
            Err(e) => panic!("{k:?}: unexpected error {e}"),
        }
    }
    let av = KernelKind::available();
    assert_eq!(av[0], KernelKind::Scalar);
    assert!(!av.contains(&KernelKind::Auto));
}

// ---------- engine: the resolved kernel is recorded and reused ----------

fn small_problem_data() -> (Vec<u8>, Vec<u8>, SubstMatrix) {
    let mut rng = Rng(7);
    (seq(AA, 53, &mut rng), seq(AA, 47, &mut rng), matrix(true))
}

#[test]
fn run_forward_records_the_resolved_kernel() {
    let (a, b, mat) = small_problem_data();
    let s = ResidueScorer::new(&a, &b, &mat);
    let gaps = GapModel {
        open: -20,
        extend: -4,
    };
    let grid = TileGrid {
        m: a.len(),
        n: b.len(),
        tile: 16,
    };
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal] {
        let (score, _, _, end) = reference::full_dp(mode, gaps, &s);
        for kind in ALL_KINDS {
            let p = DpProblem {
                mode,
                gaps,
                scorer: &s,
                kernel: kind,
            };
            let store = MemStore::new();
            match kind.resolve() {
                Ok(r) => {
                    let sum = run_forward(&p, grid, &store, &NoProgress).unwrap();
                    assert_eq!(sum.kernel, r, "{kind:?}");
                    assert_ne!(sum.kernel, KernelKind::Auto);
                    assert_eq!((sum.score, sum.end), (score, end), "{kind:?} {mode:?}");
                }
                Err(_) => {
                    assert!(matches!(
                        run_forward(&p, grid, &store, &NoProgress),
                        Err(AwError::Unsupported(_))
                    ));
                    assert!(store.bottom(0, 0).is_err(), "no tile may run");
                }
            }
        }
    }
}

#[test]
fn recompute_and_traceback_use_the_summary_kernel() {
    let (a, b, mat) = small_problem_data();
    let s = ResidueScorer::new(&a, &b, &mat);
    let gaps = GapModel {
        open: -20,
        extend: -4,
    };
    let grid = TileGrid {
        m: a.len(),
        n: b.len(),
        tile: 16,
    };
    let p = DpProblem {
        mode: Mode::Local,
        gaps,
        scorer: &s,
        kernel: KernelKind::Scalar,
    };
    let store = MemStore::new();
    let sum = run_forward(&p, grid, &store, &NoProgress).unwrap();
    assert_eq!(sum.kernel, KernelKind::Scalar);
    let want_cells = recompute_tile(&p, &sum, &store, 1, 2).unwrap();
    let want_path = traceback(&p, &sum, &store).unwrap();
    let (_, ops, start, end) = reference::full_dp(Mode::Local, gaps, &s);
    assert_eq!(
        (want_path.ops.clone(), want_path.start, want_path.end),
        (ops, start, end)
    );
    for k in KernelKind::available() {
        let sk = ForwardSummary { kernel: k, ..sum };
        // The problem's requested kind is irrelevant after the forward pass.
        let pk = DpProblem {
            kernel: KernelKind::Auto,
            ..p
        };
        assert_eq!(
            recompute_tile(&pk, &sk, &store, 1, 2).unwrap(),
            want_cells,
            "{k:?}"
        );
        assert_eq!(traceback(&pk, &sk, &store).unwrap(), want_path, "{k:?}");
    }
    // An unresolved summary kernel is rejected, never re-resolved.
    let auto = ForwardSummary {
        kernel: KernelKind::Auto,
        ..sum
    };
    assert!(matches!(
        recompute_tile(&p, &auto, &store, 1, 2),
        Err(AwError::InvalidInput(_))
    ));
    assert!(matches!(
        traceback(&p, &auto, &store),
        Err(AwError::InvalidInput(_))
    ));
    for k in ALL_KINDS {
        if k == KernelKind::Auto || k.is_available() {
            continue;
        }
        let sk = ForwardSummary { kernel: k, ..sum };
        assert!(matches!(
            recompute_tile(&p, &sk, &store, 1, 2),
            Err(AwError::Unsupported(_))
        ));
        assert!(matches!(
            traceback(&p, &sk, &store),
            Err(AwError::Unsupported(_))
        ));
    }
}

// ---------- fill_tile contract ----------

#[cfg(all(debug_assertions, not(target_arch = "wasm32")))]
#[test]
#[should_panic(expected = "resolve")]
fn fill_tile_with_auto_panics_in_debug() {
    let s = LcsScorer::new(b"ACGT", b"ACGT");
    let t = TileCoords {
        ti: 0,
        tj: 0,
        r0: 1,
        r1: 5,
        c0: 1,
        c1: 5,
    };
    let top = initial_top(Mode::Lcs, LCS_GAPS, 1, 5);
    let left = initial_left(Mode::Lcs, LCS_GAPS, 1, 5);
    fill_tile(
        KernelKind::Auto,
        Mode::Lcs,
        LCS_GAPS,
        &s,
        t,
        &top,
        &left,
        None,
    );
}
