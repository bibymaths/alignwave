//! Peak heap of the Library MSA builder against sequence count.
//!
//! Run: `cargo run --release -p alignwave-core --example library_mem`
//! (optional arguments: `--len L`, the short-set sequence length, default
//! 300, then the short-set sequence counts, default 4 8 16 32 64 128 256;
//! with any argument the long set is left out).
//!
//! A counting `#[global_allocator]` tracks live heap bytes. For each N it
//! builds N sequences of 300 residues from `tests/data/prot3.fasta`
//! (residues 1–300, each copy with about 15 % substitutions drawn by a
//! seeded SplitMix64, so the length stays 300), computes the distance
//! matrix and UPGMA tree, then resets the peak and runs
//! `build(Builder::Library, ..)` alone on a one-thread rayon pool (the
//! browser runs single-threaded). It prints N, total length, peak bytes
//! above the live bytes at the start of the build, `library_memory_estimate`
//! (the expected-case model x 2), `library_memory_worst_case` and the build
//! time.
//!
//! Two short sets per N: `family` (the copies above) and `random`
//! (unrelated uniform random sequences of 300 residues), the worst case for
//! the consistency library's extension. One long set, `long`: N = 2, 3, 4
//! copies (15 % substitutions) of a 2 000, 5 000 or 10 000 residue
//! ancestor made by repeating prot1–prot4 end to end, where the merges'
//! checkpoint stores dominate. Merge tile: `MSA_TILE` (64).

use std::alloc::{GlobalAlloc, Layout, System};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::time::Instant;

use alignwave_core::msa::{
    build, library_memory_estimate, library_memory_worst_case, Builder, MsaDp, MSA_TILE,
};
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

fn random(n: usize, len: usize, rng: &mut SplitMix64) -> Vec<SeqRecord> {
    (0..n)
        .map(|k| {
            let seq = (0..len).map(|_| AA[(rng.next() % 20) as usize]).collect();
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

fn fixture(name: &str) -> Vec<u8> {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data")
        .join(format!("{name}.fasta"));
    read_fasta(&p).unwrap().0.remove(0).seq
}

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let long = args.is_empty();
    let mut len = 300;
    if args.first().map(String::as_str) == Some("--len") {
        len = args.get(1).and_then(|a| a.parse().ok()).expect("--len L");
        args.drain(..2);
    }
    let counts: Vec<usize> = args
        .iter()
        .map(|a| a.parse().expect("sequence count"))
        .collect();
    let counts = if counts.is_empty() {
        vec![4, 8, 16, 32, 64, 128, 256]
    } else {
        counts
    };
    let joined: Vec<u8> = ["prot1", "prot2", "prot3", "prot4"]
        .iter()
        .flat_map(|f| fixture(f))
        .collect();
    // 300 residues: residues 1-300 of prot3 (the recorded rows); other
    // lengths: prot1-prot4 joined and repeated, as the long set.
    let anc: Vec<u8> = if len == 300 {
        fixture("prot3")[..300].to_vec()
    } else {
        joined.iter().cycle().take(len).copied().collect()
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    println!("set\tN\ttotal_len\tpeak_bytes\testimate_bytes\tworst_case_bytes\tseconds");
    let row = |set: &str, seqs: &[SeqRecord]| {
        let n = seqs.len();
        let total: usize = seqs.iter().map(|s| s.seq.len()).sum();
        let (peak, secs) = pool.install(|| measure(seqs));
        println!(
            "{set}\t{n}\t{total}\t{peak}\t{}\t{}\t{secs:.2}",
            library_memory_estimate(n, total, MSA_TILE),
            library_memory_worst_case(n, total, MSA_TILE)
        );
    };
    for &n in &counts {
        for set in ["family", "random"] {
            let mut rng = SplitMix64(42);
            let seqs = match set {
                "family" => family(&anc, n, &mut rng),
                _ => random(n, len, &mut rng),
            };
            row(set, &seqs);
        }
    }
    if long {
        for len in [2_000, 5_000, 10_000] {
            let big: Vec<u8> = joined.iter().cycle().take(len).copied().collect();
            for n in [2, 3, 4] {
                let mut rng = SplitMix64(42);
                row(&format!("long{len}"), &family(&big, n, &mut rng));
            }
        }
    }
}
