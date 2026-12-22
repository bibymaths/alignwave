//! Library builder memory: `library_memory_estimate` (the expected-case
//! model times the 2x margin, capped by the worst-case bound) and
//! `library_memory_worst_case` cover the peak of `build(Builder::Library,
//! ..)` measured here (counting global allocator, one-thread pool as in the
//! browser), including long pairs where the merge checkpoint store
//! dominates; the worst case is at least `merge_store_bytes` of the largest
//! merge; and `library_recommended` applies `LIBRARY_DEFAULT_MAX_BYTES`.
//! The recorded table (docs/benchmarks.md) is checked in
//! `tests/library_estimate.rs`.
//!
//! This binary has one test so no other test allocates while it measures.

use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

use alignwave_core::msa::{
    build, library_memory_estimate, library_memory_expected, library_memory_worst_case,
    library_recommended, merge_store_bytes, Builder, MsaDp, LIBRARY_DEFAULT_MAX_BYTES, MSA_TILE,
};
use alignwave_core::*;

struct Counting;

static LIVE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);

fn grow(by: usize) {
    let now = LIVE.fetch_add(by, Relaxed) + by;
    PEAK.fetch_max(now, Relaxed);
}

// SAFETY: every call forwards to `System` with the caller's arguments.
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc(l) };
        if !p.is_null() {
            grow(l.size());
        }
        p
    }
    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc_zeroed(l) };
        if !p.is_null() {
            grow(l.size());
        }
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        unsafe { System.dealloc(p, l) };
        LIVE.fetch_sub(l.size(), Relaxed);
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, new: usize) -> *mut u8 {
        let q = unsafe { System.realloc(p, l, new) };
        if !q.is_null() {
            if new >= l.size() {
                grow(new - l.size());
            } else {
                LIVE.fetch_sub(l.size() - new, Relaxed);
            }
        }
        q
    }
}

#[global_allocator]
static ALLOC: Counting = Counting;

fn rec(id: String, seq: Vec<u8>) -> SeqRecord {
    SeqRecord {
        original_header: id.clone(),
        id,
        description: String::new(),
        seq,
        source_file: String::new(),
    }
}

/// `n` sequences of `len` residues; `related` copies one ancestor with
/// about 15 % substitutions, otherwise they are unrelated.
fn seqs(n: usize, len: usize, related: bool, seed: u64) -> Vec<SeqRecord> {
    const AA: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
    let mut s = seed;
    let mut next = move || {
        s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (s >> 33) as usize
    };
    let anc: Vec<u8> = (0..len).map(|_| AA[next() % 20]).collect();
    (0..n)
        .map(|k| {
            let seq = (0..len)
                .map(|x| {
                    if related && next() % 100 >= 15 {
                        anc[x]
                    } else {
                        AA[next() % 20]
                    }
                })
                .collect();
            rec(format!("s{k}"), seq)
        })
        .collect()
}

fn peak_of_library_build(s: &[SeqRecord]) -> u64 {
    let m = SubstMatrix::builtin("BLOSUM62").unwrap();
    let g = GapModel::new(-11.0, -1.0).unwrap();
    let d = distance_matrix(s, &m, g, &NoProgress).unwrap();
    let tree = build_tree(&d, TreeMethod::Upgma).unwrap();
    let store_for = |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
    let base = LIVE.load(Relaxed);
    PEAK.store(base, Relaxed);
    let out = build(
        Builder::Library,
        s,
        &tree,
        &m,
        g,
        MsaDp::default(),
        &store_for,
        false,
        &NoProgress,
    )
    .unwrap();
    let peak = (PEAK.load(Relaxed) - base) as u64;
    drop(out);
    peak
}

#[test]
fn library_memory_estimate_bounds_peak_and_sets_the_default() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    for (n, len) in [(2, 50), (4, 120), (8, 120), (12, 80), (2, 1000), (3, 600)] {
        for related in [true, false] {
            let s = seqs(n, len, related, 7 + n as u64);
            let peak = pool.install(|| peak_of_library_build(&s));
            let est = library_memory_estimate(n, n * len, MSA_TILE);
            assert!(
                peak <= est,
                "n {n}, len {len}, related {related}: peak {peak} > estimate {est}"
            );
            assert!(peak <= library_memory_worst_case(n, n * len, MSA_TILE));
        }
    }

    // Monotone in both arguments.
    for f in [
        library_memory_estimate,
        library_memory_worst_case,
        library_memory_expected,
    ] {
        let mut prev = 0;
        for n in [0, 1, 2, 3, 8, 64, 512, 4096] {
            let e = f(n, n * 300, MSA_TILE);
            assert!(e >= prev, "n {n}");
            assert!(f(n, n * 301, MSA_TILE) >= e);
            prev = e;
        }
        // No overflow for absurd inputs: saturates.
        assert_eq!(f(usize::MAX, usize::MAX, MSA_TILE), u64::MAX);
    }

    // The default threshold is a browser tab's budget.
    assert_eq!(LIBRARY_DEFAULT_MAX_BYTES, 1 << 30);
    assert!(library_recommended(&seqs(8, 300, true, 1), MSA_TILE));
    let big: Vec<SeqRecord> = (0..400)
        .map(|k| rec(format!("b{k}"), vec![b'A'; 1000]))
        .collect();
    assert!(!library_recommended(&big, MSA_TILE));
    let total: usize = big.iter().map(|s| s.seq.len()).sum();
    assert!(library_memory_estimate(big.len(), total, MSA_TILE) > LIBRARY_DEFAULT_MAX_BYTES);

    // Long inputs: the merge's checkpoint store (every TileResult until the
    // merge ends) dominates, and the estimate covers it at any tile.
    for tile in [16, 64, 256] {
        assert!(library_memory_worst_case(2, 6000, tile) >= merge_store_bytes(3000, 3000, tile));
        // The dna3 + dna4 fixtures: 51 473 and 65 794 residues.
        let (a, b) = (51_473, 65_794);
        let store = merge_store_bytes(a, b, tile);
        assert!(library_memory_worst_case(2, a + b, tile) >= store);
        if tile <= 64 {
            assert!(store > LIBRARY_DEFAULT_MAX_BYTES, "tile {tile}: {store}");
        }
    }
    // Store bytes: at least the TileResult payload of every tile
    // (bottom and right H/E/F i32 boundaries plus the LOD grid).
    let tiles = 3000usize.div_ceil(64).pow(2) as u64;
    assert!(merge_store_bytes(3000, 3000, 64) >= tiles * (12 * 65 + 12 * 64 + 4 * 256));
    let long = vec![
        rec("x".into(), vec![b'A'; 51_473]),
        rec("y".into(), vec![b'C'; 65_794]),
    ];
    assert!(!library_recommended(&long, MSA_TILE));
    // The tile matters: a larger tile has fewer, bigger tiles but the
    // per-cell cost falls.
    assert!(merge_store_bytes(3000, 3000, 16) > merge_store_bytes(3000, 3000, 256));
}
