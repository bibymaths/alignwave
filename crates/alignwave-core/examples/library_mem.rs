//! Peak heap of the Library MSA builder against sequence count.
//!
//! Run: `cargo run --release -p alignwave-core --example library_mem`
//! (optional arguments: the sequence counts, default 4 8 16 32 64 128 256).
//!
//! A counting `#[global_allocator]` tracks live heap bytes. For each N it
//! builds N sequences of 300 residues from `tests/data/prot3.fasta`
//! (residues 1–300, each copy with about 15 % substitutions drawn by a
//! seeded SplitMix64, so the length stays 300), computes the distance
//! matrix and UPGMA tree, then resets the peak and runs
//! `build(Builder::Library, ..)` alone on a one-thread rayon pool (the
//! browser runs single-threaded). It prints N, total length, peak bytes
//! above the live bytes at the start of the build, the estimate of
//! `library_memory_estimate` and the build time.
//!
//! Two sets per N: `family` (the copies above) and `random` (unrelated
//! uniform random sequences of 300 residues), the worst case for the
//! consistency library's extension.

use std::alloc::{GlobalAlloc, Layout, System};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::time::Instant;

use alignwave_core::msa::{build, library_memory_estimate, Builder, MsaDp};
use alignwave_core::*;

struct Counting;

static LIVE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);

fn grow(by: usize) {
    let now = LIVE.fetch_add(by, Relaxed) + by;
    PEAK.fetch_max(now, Relaxed);
}

// SAFETY: every call forwards to `System` with the caller's arguments; the
// counters do not affect the allocation.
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

/// SplitMix64 (the constants of Vigna's `splitmix64.c`), as the crate's
/// refinement PRNG.
struct SplitMix64(u64);
impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
}

const LEN: usize = 300;
const AA: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";

fn record(id: String, seq: Vec<u8>) -> SeqRecord {
    SeqRecord {
        original_header: id.clone(),
        id,
        description: String::new(),
        seq,
        source_file: String::new(),
    }
}

fn family(anc: &[u8], n: usize, rng: &mut SplitMix64) -> Vec<SeqRecord> {
    (0..n)
        .map(|k| {
            let seq = anc
                .iter()
                .map(|&c| {
                    if rng.next() % 100 < 15 {
                        AA[(rng.next() % 20) as usize]
                    } else {
                        c
                    }
                })
                .collect();
            record(format!("f{k}"), seq)
        })
        .collect()
}

fn random(n: usize, rng: &mut SplitMix64) -> Vec<SeqRecord> {
    (0..n)
        .map(|k| {
            let seq = (0..LEN).map(|_| AA[(rng.next() % 20) as usize]).collect();
            record(format!("r{k}"), seq)
        })
        .collect()
}

fn measure(seqs: &[SeqRecord]) -> (usize, f64) {
    let m = SubstMatrix::builtin("BLOSUM62").unwrap();
    let g = GapModel::new(-11.0, -1.0).unwrap();
    let d = distance_matrix(seqs, &m, g, &NoProgress).unwrap();
    let tree = build_tree(&d, TreeMethod::Upgma).unwrap();
    let store_for = |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
    let base = LIVE.load(Relaxed);
    PEAK.store(base, Relaxed);
    let t = Instant::now();
    let out = build(
        Builder::Library,
        seqs,
        &tree,
        &m,
        g,
        MsaDp::default(),
        &store_for,
        false,
        &NoProgress,
    )
    .unwrap();
    let secs = t.elapsed().as_secs_f64();
    let peak = PEAK.load(Relaxed) - base;
    drop(out);
    (peak, secs)
}

fn main() {
    let counts: Vec<usize> = std::env::args()
        .skip(1)
        .map(|a| a.parse().expect("sequence count"))
        .collect();
    let counts = if counts.is_empty() {
        vec![4, 8, 16, 32, 64, 128, 256]
    } else {
        counts
    };
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/prot3.fasta");
    let (recs, _) = read_fasta(&p).unwrap();
    let anc = recs[0].seq[..LEN].to_vec();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    println!("set\tN\ttotal_len\tpeak_bytes\testimate_bytes\tseconds");
    for &n in &counts {
        for set in ["family", "random"] {
            let mut rng = SplitMix64(42);
            let seqs = match set {
                "family" => family(&anc, n, &mut rng),
                _ => random(n, &mut rng),
            };
            let total: usize = seqs.iter().map(|s| s.seq.len()).sum();
            let (peak, secs) = pool.install(|| measure(&seqs));
            println!(
                "{set}\t{n}\t{total}\t{peak}\t{}\t{secs:.2}",
                library_memory_estimate(n, total)
            );
        }
    }
}
