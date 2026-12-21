//! FM-index seed-and-chain anchoring: seed indexes against naive search,
//! seeding and chaining rules, anchored alignment in every mode, the
//! fallback, the policies and the per-window stores.

use std::sync::Mutex;

use alignwave_core::align::{default_kmer, seeds_with_stats, SeedStats, MAX_HITS_PER_KMER};
use alignwave_core::*;

// ---------- helpers ----------

/// Tiny deterministic PRNG (64-bit LCG, top bits).
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn seq(&mut self, alpha: &[u8], len: usize) -> Vec<u8> {
        (0..len).map(|_| alpha[self.below(alpha.len())]).collect()
    }
}

const DNA: &[u8] = b"ACGT";
const AA: &[u8] = b"ARNDCQEGHILKMFPSTWYV";

fn rec(id: &str, seq: &[u8]) -> SeqRecord {
    SeqRecord {
        id: id.into(),
        description: String::new(),
        original_header: id.into(),
        seq: seq.to_vec(),
        source_file: "test".into(),
    }
}

fn mem_stores() -> impl Fn(&str) -> Result<Box<dyn CheckpointStore>> {
    |_: &str| Ok(Box::new(MemStore::new()) as Box<dyn CheckpointStore>)
}

/// A `store_for` that records every id it is asked for.
#[derive(Default)]
struct Recording(Mutex<Vec<String>>);

impl Recording {
    fn store_for(&self) -> impl Fn(&str) -> Result<Box<dyn CheckpointStore>> + '_ {
        move |id: &str| {
            self.0.lock().unwrap().push(id.to_string());
            Ok(Box::new(MemStore::new()) as Box<dyn CheckpointStore>)
        }
    }
    fn ids(&self) -> Vec<String> {
        self.0.lock().unwrap().clone()
    }
}

fn no_store(id: &str) -> Result<Box<dyn CheckpointStore>> {
    panic!("store_for must not be called (asked for {id})")
}

fn opts(alpha: Alphabet, mode: Mode, anchoring: AnchorPolicy) -> PairwiseOptions {
    let mut o = PairwiseOptions::defaults(alpha, mode);
    o.anchoring = anchoring;
    o
}

fn run(a: &SeqRecord, b: &SeqRecord, o: &PairwiseOptions) -> PairwiseResult {
    align(a, b, o, &mem_stores(), &NoProgress).unwrap()
}

fn has_warning(r: &PairwiseResult, code: &str) -> bool {
    r.warnings.iter().any(|w| w.code == code)
}

/// Affine re-score of a path, independent of the library.
fn rescore(a: &[u8], b: &[u8], p: &Path, mode: Mode, m: &SubstMatrix, g: GapModel) -> f64 {
    let (mut i, mut j) = p.start;
    let mut prev = None;
    let mut s = 0i64;
    for &op in &p.ops {
        match op {
            Op::Diag => {
                s += if mode == Mode::Lcs {
                    if a[i] == b[j] {
                        4
                    } else {
                        0
                    }
                } else {
                    m.score(a[i], b[j]) as i64
                };
                i += 1;
                j += 1;
            }
            Op::Up | Op::Left => {
                s += if prev == Some(op) { g.extend } else { g.open } as i64;
                if op == Op::Up {
                    i += 1;
                } else {
                    j += 1;
                }
            }
        }
        prev = Some(op);
    }
    assert_eq!((i, j), p.end, "ops do not lead from start to end");
    from_units(s)
}

fn assert_consumes_both(r: &PairwiseResult, m: usize, n: usize) {
    assert_eq!(r.path.start, (0, 0));
    assert_eq!(r.path.end, (m, n));
    let diag = r.path.ops.iter().filter(|&&o| o == Op::Diag).count();
    let up = r.path.ops.iter().filter(|&&o| o == Op::Up).count();
    let left = r.path.ops.iter().filter(|&&o| o == Op::Left).count();
    assert_eq!(diag + up, m, "path must consume all of a");
    assert_eq!(diag + left, n, "path must consume all of b");
}

/// A shared 2 kb core cut into 5 pieces; each sequence gets random 200 bp
/// insertions between different pieces (and at different ends). With
/// `snp_every = Some(d)`, `b`'s copy of the core also gets a substitution
/// about every `d` bases, so some windows have residues on both sides and
/// need a DP (without, every window is empty or a pure gap run).
fn core_with_insertions(seed: u64, snp_every: Option<usize>) -> (SeqRecord, SeqRecord) {
    let mut g = Lcg(seed);
    let core = g.seq(DNA, 2000);
    let mut core_b = core.clone();
    if let Some(d) = snp_every {
        let mut i = g.below(d);
        while i < core_b.len() {
            core_b[i] = match core_b[i] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
            i += 1 + g.below(2 * d);
        }
    }
    let build = |g: &mut Lcg, core: &[u8], after: &[usize]| {
        let mut s = Vec::new();
        if after.contains(&usize::MAX) {
            s.extend(g.seq(DNA, 200));
        }
        for (p, piece) in core.chunks(400).enumerate() {
            s.extend_from_slice(piece);
            if after.contains(&p) {
                s.extend(g.seq(DNA, 200));
            }
        }
        s
    };
    let a = build(&mut g, &core, &[0, 2]);
    let b = build(&mut g, &core_b, &[usize::MAX, 1, 3, 4]);
    (rec("ins_a", &a), rec("ins_b", &b))
}

fn check_windows(r: &PairwiseResult, rec: &Recording) {
    let ids = rec.ids();
    assert_eq!(ids.len(), r.windows.len(), "one store per tiled window");
    for (k, (w, id)) in r.windows.iter().zip(&ids).enumerate() {
        assert_eq!(&w.run_id, id);
        assert_eq!(w.run_id, format!("{}-w{k}", r.run_id));
        assert_eq!(w.grid.m, w.a_range.1 - w.a_range.0);
        assert_eq!(w.grid.n, w.b_range.1 - w.b_range.0);
        assert!(w.grid.m > 0 && w.grid.n > 0);
        assert_eq!(w.kernel, r.kernel);
        assert_ne!(w.kernel, KernelKind::Auto);
    }
    for pair in r.windows.windows(2) {
        assert!(pair[0].a_range.1 <= pair[1].a_range.0, "path order");
        assert!(pair[0].b_range.1 <= pair[1].b_range.0, "path order");
    }
}

// ---------- seed indexes ----------

fn naive(text: &[u8], p: &[u8]) -> Vec<usize> {
    if p.is_empty() || p.len() > text.len() {
        return Vec::new();
    }
    (0..=text.len() - p.len())
        .filter(|&i| &text[i..i + p.len()] == p)
        .collect()
}

fn locate_matches_naive<I: SeedIndex>(alphabets: &[(&[u8], Alphabet)], seed: u64) {
    let mut g = Lcg(seed);
    for &(alpha, kind) in alphabets {
        for len in [1usize, 2, 7, 100, 3000] {
            let text = g.seq(alpha, len);
            let idx = I::build(&text, kind).unwrap();
            for _ in 0..60 {
                let plen = 1 + g.below(12);
                let p = if g.below(2) == 0 && plen <= text.len() {
                    let s = g.below(text.len() - plen + 1);
                    text[s..s + plen].to_vec()
                } else {
                    g.seq(alpha, plen)
                };
                let want = naive(&text, &p);
                assert_eq!(
                    idx.locate(&p),
                    want,
                    "{} len {len} pattern {}",
                    String::from_utf8_lossy(alpha),
                    String::from_utf8_lossy(&p)
                );
                assert_eq!(idx.count(&p), want.len(), "count");
            }
            assert!(idx.locate(b"").is_empty());
            assert_eq!(idx.count(b""), 0);
        }
    }
}

#[test]
fn fm_index_locate_matches_naive() {
    locate_matches_naive::<FmIndexSeed>(
        &[
            (b"AB", Alphabet::Dna),
            (b"ACGTN", Alphabet::Dna),
            (b"ACGU", Alphabet::Rna),
            (b"ARNDCQEGHILKMFPSTWYVBZX*", Alphabet::Protein),
        ],
        1,
    );
}

#[test]
fn fm_index_edge_cases() {
    let idx = FmIndexSeed::build(b"", Alphabet::Dna).unwrap();
    assert!(idx.locate(b"A").is_empty());
    let idx = FmIndexSeed::build(b"A", Alphabet::Dna).unwrap();
    assert_eq!(idx.locate(b"A"), vec![0]);
    assert!(idx.locate(b"AA").is_empty());
    assert!(idx.locate(b"C").is_empty(), "byte absent from the text");
    let idx = FmIndexSeed::build(b"AAAAAA", Alphabet::Dna).unwrap();
    assert_eq!(idx.locate(b"AAA"), vec![0, 1, 2, 3]);
    // Bytes FASTA never produces are still accepted.
    let text = [0u8, 255, 0, 1, 255];
    let idx = FmIndexSeed::build(&text, Alphabet::Protein).unwrap();
    assert_eq!(idx.locate(&[255]), vec![1, 4]);
    assert_eq!(idx.locate(&[0]), vec![0, 2]);
}

#[cfg(feature = "awry")]
#[test]
fn awry_locate_matches_naive() {
    // awry only knows the core alphabets, and a pattern outside them has no
    // occurrences (documented on AwrySeed).
    locate_matches_naive::<AwrySeed>(&[(b"ACGT", Alphabet::Dna), (AA, Alphabet::Protein)], 2);
    let text = b"ACGTNNACGTXACGT";
    let idx = AwrySeed::build(text, Alphabet::Dna).unwrap();
    assert_eq!(idx.locate(b"ACGT"), vec![0, 6, 11]);
    assert_eq!(idx.count(b"ACGT"), 3);
    let long: Vec<u8> = b"ACGT".iter().cycle().take(400).copied().collect();
    let idx = AwrySeed::build(&long, Alphabet::Dna).unwrap();
    assert_eq!(idx.count(b"ACGTA"), naive(&long, b"ACGTA").len());
    assert!(idx.locate(b"TN").is_empty());
}

// ---------- seeds and chains ----------

#[test]
fn seeds_step_half_k_and_cap() {
    let text = b"ACGTACGTTTTT";
    let idx = FmIndexSeed::build(text, Alphabet::Dna).unwrap();
    // k = 4, step 2: query k-mers at 0, 2, 4.
    let s = seeds(&idx, b"ACGTACGT", 4);
    let q: Vec<(usize, usize)> = s.iter().map(|x| (x.qpos, x.tpos)).collect();
    assert_eq!(q, vec![(0, 0), (0, 4), (2, 2), (4, 0), (4, 4)]);
    assert!(s.iter().all(|x| x.len == 4));
    // k = 1: step 1.
    assert_eq!(seeds(&idx, b"GG", 1).len(), 4);
    assert!(seeds(&idx, b"ACG", 4).is_empty());
    assert!(seeds(&idx, b"ACG", 0).is_empty());
    // Repeat masking: a k-mer with more than MAX_HITS_PER_KMER
    // occurrences is skipped entirely; one with exactly that many is kept.
    let poly = vec![b'A'; 500];
    let idx = FmIndexSeed::build(&poly, Alphabet::Dna).unwrap();
    assert_eq!(idx.count(b"AAAA"), 497);
    assert!(seeds(&idx, b"AAAA", 4).is_empty());
    let poly = vec![b'A'; MAX_HITS_PER_KMER + 3];
    let idx = FmIndexSeed::build(&poly, Alphabet::Dna).unwrap();
    assert_eq!(seeds(&idx, b"AAAA", 4).len(), MAX_HITS_PER_KMER);
    // k-mers with the ambiguity code (N for DNA, X for protein) or `*` are
    // skipped, even when they occur in the text.
    let idx = FmIndexSeed::build(b"ACGTNACGT*", Alphabet::Dna).unwrap();
    let q: Vec<usize> = seeds(&idx, b"ACGTNACGT*", 2)
        .iter()
        .map(|x| x.qpos)
        .collect();
    assert_eq!(q, vec![0, 0, 1, 1, 2, 2, 5, 5, 6, 6, 7, 7]);
    let idx = FmIndexSeed::build(b"MKXNNW", Alphabet::Protein).unwrap();
    let q: Vec<usize> = seeds(&idx, b"MKXNNW", 2).iter().map(|x| x.qpos).collect();
    assert_eq!(q, vec![0, 3, 4], "N is asparagine in a protein");
}

#[test]
fn seed_stats_count_dropped_kmers() {
    // k = 2, step 1 over "ACGTNACGT*": k-mers at 3, 4 contain N and the one
    // at 8 contains `*`.
    let idx = FmIndexSeed::build(b"ACGTNACGT*", Alphabet::Dna).unwrap();
    let (s, st) = seeds_with_stats(&idx, b"ACGTNACGT*", 2);
    assert_eq!(s, seeds(&idx, b"ACGTNACGT*", 2));
    assert_eq!(
        st,
        SeedStats {
            repeat_masked: 0,
            ambiguous: 3
        }
    );
    // Repeat mask: "AAAA" occurs 497 times in poly-A 500; k = 4, step 2 over
    // a 10-residue poly-A query gives k-mers at 0, 2, 4, 6.
    let poly = vec![b'A'; 500];
    let idx = FmIndexSeed::build(&poly, Alphabet::Dna).unwrap();
    let (s, st) = seeds_with_stats(&idx, &[b'A'; 10], 4);
    assert!(s.is_empty());
    assert_eq!(
        st,
        SeedStats {
            repeat_masked: 4,
            ambiguous: 0
        }
    );
    // An ambiguous k-mer is not also counted as a repeat.
    let (_, st) = seeds_with_stats(&idx, b"AANA", 2);
    assert_eq!((st.repeat_masked, st.ambiguous), (1, 2));
    // Nothing dropped on a clean query.
    let idx = FmIndexSeed::build(b"ACGTACGTTTTT", Alphabet::Dna).unwrap();
    assert_eq!(
        seeds_with_stats(&idx, b"ACGTACGT", 4).1,
        SeedStats::default()
    );
}

fn seed_warning(r: &PairwiseResult) -> Option<&Warning> {
    r.warnings.iter().find(|w| w.code == "seed_kmers_filtered")
}

/// Anchoring over N and poly-A runs: the result says how many k-mers the
/// seed filter dropped, with both counts.
#[test]
fn seed_filter_warning_on_anchored_result() {
    let mut g = Lcg(41);
    let (c1, c2) = (g.seq(DNA, 1500), g.seq(DNA, 1500));
    let mut a = c1.clone();
    a.extend_from_slice(&[b'N'; 300]);
    a.extend_from_slice(&[b'A'; 300]);
    a.extend_from_slice(&c2);
    let mut b = c1.clone();
    b.extend_from_slice(&[b'A'; 300]);
    b.extend_from_slice(&[b'N'; 200]);
    b.extend_from_slice(&c2);
    let (ra, rb) = (rec("sa", &a), rec("sb", &b));
    let k = default_kmer(Mode::Global, a.len(), b.len());
    let idx = FmIndexSeed::build(&b, Alphabet::Dna).unwrap();
    let (_, st) = seeds_with_stats(&idx, &a, k);
    assert!(st.repeat_masked > 0 && st.ambiguous > 0, "{st:?}");

    for playback in [true, false] {
        let mut o = opts(Alphabet::Dna, Mode::Global, AnchorPolicy::Force);
        o.playback = playback;
        let r = run(&ra, &rb, &o);
        assert!(has_warning(&r, "anchored_alignment"));
        let w = seed_warning(&r).expect("seed_kmers_filtered warning");
        assert_eq!(
            w.message,
            format!(
                "seeding skipped {} k-mers occurring more than {MAX_HITS_PER_KMER} times and \
                 {} k-mers containing ambiguous residues (N or *)",
                st.repeat_masked, st.ambiguous
            )
        );
    }
}

/// The warning is also there when anchoring falls back to the full DP:
/// seeding ran either way.
#[test]
fn seed_filter_warning_on_fallback() {
    let mut g = Lcg(43);
    let mut a = g.seq(AA, 400);
    a.extend_from_slice(&[b'X'; 40]);
    a.extend(g.seq(AA, 400));
    let b = g.seq(AA, 900);
    let (ra, rb) = (rec("fa", &a), rec("fb", &b));
    let o = opts(Alphabet::Protein, Mode::Global, AnchorPolicy::Force);
    let r = run(&ra, &rb, &o);
    assert!(has_warning(&r, "anchoring_fallback"), "{:?}", r.warnings);
    let w = seed_warning(&r).expect("seed_kmers_filtered warning");
    assert!(
        w.message.contains("0 k-mers occurring more than 64 times"),
        "{}",
        w.message
    );
    assert!(w.message.contains("(X or *)"), "{}", w.message);
    assert!(!w.message.contains(" 0 k-mers containing"), "{}", w.message);
}

/// A clean random pair drops nothing and gets no such warning; neither does
/// a run that never seeds (Off, or Auto below the threshold).
#[test]
fn no_seed_filter_warning_when_nothing_dropped() {
    let (a, b) = core_with_insertions(11, None);
    for policy in [AnchorPolicy::Force, AnchorPolicy::Off, AnchorPolicy::Auto] {
        let r = run(&a, &b, &opts(Alphabet::Dna, Mode::Global, policy));
        assert!(seed_warning(&r).is_none(), "{policy:?}: {:?}", r.warnings);
    }
    let mut n = a.seq.clone();
    n[100] = b'N';
    let r = run(
        &rec("n", &n),
        &b,
        &opts(Alphabet::Dna, Mode::Global, AnchorPolicy::Off),
    );
    assert!(seed_warning(&r).is_none(), "Off never seeds");
}

/// Two ~200 kb DNA sequences sharing a 120 kb core (two co-linear halves),
/// each with a 50 kb N run and a 20 kb poly-A run in different places.
/// Seeding must not pay for the repeats, and the chain must still anchor
/// the core.
#[test]
fn repeats_and_n_runs_are_masked_quickly() {
    let mut g = Lcg(31);
    let (c1, c2) = (g.seq(DNA, 60_000), g.seq(DNA, 60_000));
    let (ns, pa) = (vec![b'N'; 50_000], vec![b'A'; 20_000]);
    let mut a = c1.clone();
    a.extend_from_slice(&ns);
    a.extend_from_slice(&pa);
    a.extend_from_slice(&c2);
    a.extend(g.seq(DNA, 10_000));
    let mut b = g.seq(DNA, 10_000);
    b.extend_from_slice(&c1);
    b.extend_from_slice(&pa);
    b.extend_from_slice(&ns);
    b.extend_from_slice(&c2);
    assert_eq!((a.len(), b.len()), (200_000, 200_000));

    let t = std::time::Instant::now();
    let idx = FmIndexSeed::build(&b, Alphabet::Dna).unwrap();
    let k = default_kmer(Mode::Global, a.len(), b.len());
    let (s, stats) = seeds_with_stats(&idx, &a, k);
    let chain = best_chain(&s);
    let took = t.elapsed();
    assert!(took.as_secs_f64() < 5.0, "seeding + chaining took {took:?}");
    // The N run gives ambiguous k-mers, the poly-A run repeat-masked ones.
    assert!(stats.ambiguous > 0, "{stats:?}");
    assert!(stats.repeat_masked > 0, "{stats:?}");
    assert_eq!(s, seeds(&idx, &a, k), "seeds() is seeds_with_stats().0");

    for x in &s {
        let ka = &a[x.qpos..x.qpos + x.len];
        assert!(!ka.contains(&b'N'), "N k-mer seeded");
        assert_ne!(ka, &vec![b'A'; x.len][..], "poly-A k-mer seeded");
    }
    let covered: usize = chain.iter().map(|x| x.len).sum();
    assert!(
        covered >= 110_000,
        "chain covers {covered} of the 120 kb core"
    );
    // Core 1 is at a 0.., b 10_000..; core 2 at a 130_000.., b 140_000..:
    // both on diagonal tpos - qpos = 10_000. A few chance 8-mer hits in the
    // random flanks may join the ends of the chain.
    let on_core: usize = chain
        .iter()
        .filter(|x| x.tpos == x.qpos + 10_000)
        .map(|x| x.len)
        .sum();
    assert!(
        on_core * 100 >= covered * 99,
        "{on_core} of {covered} on the core"
    );
}

fn sd(qpos: usize, tpos: usize, len: usize) -> Seed {
    Seed { qpos, tpos, len }
}

#[test]
fn best_chain_basic_rules() {
    assert!(best_chain(&[]).is_empty());
    // Co-linear beats crossing; overlap is not allowed.
    let s = [
        sd(0, 0, 4),
        sd(4, 4, 4),
        sd(8, 8, 4),
        sd(5, 1, 4),
        sd(2, 12, 4),
    ];
    assert_eq!(best_chain(&s), vec![sd(0, 0, 4), sd(4, 4, 4), sd(8, 8, 4)]);
    // Equal totals: [(0,0),(4,4)] sorts before [(0,0),(6,8)].
    let s = [sd(0, 0, 4), sd(4, 4, 4), sd(6, 8, 4)];
    assert_eq!(best_chain(&s), vec![sd(0, 0, 4), sd(4, 4, 4)]);
    // Touching seeds (end == start) may chain; overlapping ones may not.
    assert_eq!(best_chain(&[sd(0, 0, 4), sd(4, 4, 4)]).len(), 2);
    assert_eq!(best_chain(&[sd(0, 0, 4), sd(3, 4, 4)]).len(), 1);
    assert_eq!(best_chain(&[sd(0, 0, 4), sd(4, 3, 4)]).len(), 1);
    // Ties: the chain whose seeds sort first by (qpos, tpos).
    assert_eq!(best_chain(&[sd(5, 0, 3), sd(0, 5, 3)]), vec![sd(0, 5, 3)]);
    assert_eq!(best_chain(&[sd(0, 7, 3), sd(0, 2, 3)]), vec![sd(0, 2, 3)]);
    // Longer total length beats more seeds.
    assert_eq!(
        best_chain(&[sd(0, 0, 2), sd(2, 2, 2), sd(0, 10, 5)]),
        vec![sd(0, 10, 5)]
    );
    // Order and duplicates of the input do not matter.
    assert_eq!(
        best_chain(&[sd(4, 4, 4), sd(0, 0, 4), sd(4, 4, 4)]),
        vec![sd(0, 0, 4), sd(4, 4, 4)]
    );
}

/// O(s^2) reference: the same objective and tie rule, by brute force over
/// chain prefixes (forward DP keeping the lexicographically smallest chain).
fn chain_reference(seeds: &[Seed]) -> Vec<Seed> {
    let mut s: Vec<Seed> = seeds.to_vec();
    s.sort();
    s.dedup();
    let n = s.len();
    // best[i] = (total, chain) over chains starting at i.
    let mut best: Vec<(usize, Vec<Seed>)> = vec![(0, Vec::new()); n];
    for i in (0..n).rev() {
        let mut top: (usize, Vec<Seed>) = (0, Vec::new());
        for j in 0..n {
            if s[j].qpos >= s[i].qpos + s[i].len && s[j].tpos >= s[i].tpos + s[i].len {
                let c = &best[j];
                if c.0 > top.0 || (c.0 == top.0 && c.1 < top.1) {
                    top = c.clone();
                }
            }
        }
        let mut chain = vec![s[i]];
        chain.extend(top.1);
        best[i] = (s[i].len + top.0, chain);
    }
    let mut top: (usize, Vec<Seed>) = (0, Vec::new());
    for c in best {
        if c.0 > top.0 || (c.0 == top.0 && c.1 < top.1) {
            top = c;
        }
    }
    top.1
}

#[test]
fn best_chain_matches_quadratic_reference() {
    let mut g = Lcg(7);
    for case in 0..400 {
        let count = g.below(25);
        let span = 1 + g.below(40);
        let s: Vec<Seed> = (0..count)
            .map(|_| sd(g.below(span), g.below(span), 1 + g.below(5)))
            .collect();
        assert_eq!(best_chain(&s), chain_reference(&s), "case {case}: {s:?}");
    }
}

#[test]
fn kmer_defaults() {
    assert_eq!(default_kmer(Mode::Global, 10_000, 10_000), 8);
    assert_eq!(default_kmer(Mode::Local, 10_000, 10_000), 11);
    assert_eq!(default_kmer(Mode::Lcs, 10_000, 10_000), 10);
    assert_eq!(default_kmer(Mode::Global, 60, 10_000), 5);
    assert_eq!(default_kmer(Mode::Local, 10_000, 100), 5);
    assert_eq!(default_kmer(Mode::Lcs, 30, 30), 2);
    for mode in [Mode::Global, Mode::Local, Mode::Lcs] {
        assert_eq!(default_kmer(mode, 3, 3), 1, "floored at 1");
    }
}

// ---------- anchored alignment ----------

#[test]
fn global_anchored_close_to_full_dp() {
    for (seed, snp) in [(11, None), (15, Some(60))] {
        let (a, b) = core_with_insertions(seed, snp);
        let (m, n) = (a.seq.len(), b.seq.len());
        let full = run(
            &a,
            &b,
            &opts(Alphabet::Dna, Mode::Global, AnchorPolicy::Off),
        );
        assert!(full.warnings.is_empty() && full.windows.is_empty());

        let o = opts(Alphabet::Dna, Mode::Global, AnchorPolicy::Force);
        let rc = Recording::default();
        let r = align(&a, &b, &o, &rc.store_for(), &NoProgress).unwrap();
        let w = r
            .warnings
            .iter()
            .find(|w| w.code == "anchored_alignment")
            .expect("anchored warning");
        assert!(w.message.contains("heuristic"), "{}", w.message);
        assert!(
            r.score >= full.score - 0.01 * full.score.abs(),
            "{snp:?}: anchored {} vs full {}",
            r.score,
            full.score
        );
        assert!(r.score <= full.score);
        assert_consumes_both(&r, m, n);
        assert_eq!(
            rescore(&a.seq, &b.seq, &r.path, Mode::Global, &o.matrix, r.gaps),
            r.score
        );
        assert_eq!(r.run_id, full.run_id);
        check_windows(&r, &rc);
        if snp.is_some() {
            assert!(r.windows.len() > 1, "{snp:?}: windows needing a DP");
        }
        let (x, y) = r.path.aligned(&a.seq, &b.seq);
        assert_eq!((x, y), (r.aligned_a.clone(), r.aligned_b.clone()));
        assert_eq!(r.stats.length, r.path.ops.len());

        // anchored_align gives the same result directly.
        let d = anchored_align(&a, &b, &o, &mem_stores(), &NoProgress)
            .unwrap()
            .expect("anchors");
        assert_eq!((d.score, &d.path), (r.score, &r.path));
        assert_eq!(d.windows, r.windows);

        // Without playback the windows run in linear space: same alignment,
        // no stores, no WindowRuns.
        let mut np = o.clone();
        np.playback = false;
        let q = align(&a, &b, &np, &no_store, &NoProgress).unwrap();
        assert_eq!((q.score, &q.path), (r.score, &r.path));
        assert!(q.windows.is_empty());
        assert!(has_warning(&q, "anchored_alignment"));
    }
}

#[test]
fn unrelated_proteins_fall_back() {
    let mut g = Lcg(3);
    let a = rec("ua", &g.seq(AA, 900));
    let b = rec("ub", &g.seq(AA, 1100));
    let o = opts(Alphabet::Protein, Mode::Global, AnchorPolicy::Force);
    assert!(anchored_align(&a, &b, &o, &no_store, &NoProgress)
        .unwrap()
        .is_none());

    let full = run(
        &a,
        &b,
        &opts(Alphabet::Protein, Mode::Global, AnchorPolicy::Off),
    );
    let rc = Recording::default();
    let r = align(&a, &b, &o, &rc.store_for(), &NoProgress).unwrap();
    assert_eq!(rc.ids(), vec![r.run_id.clone()], "the full DP's one store");
    assert_eq!((r.score, &r.path), (full.score, &full.path));
    assert!(r.windows.is_empty());
    let w = r
        .warnings
        .iter()
        .find(|w| w.code == "anchoring_fallback")
        .expect("fallback warning");
    assert!(w.message.contains("10%"), "{}", w.message);
    assert!(w.message.contains('%'), "{}", w.message);
    assert!(!has_warning(&r, "anchored_alignment"));
}

#[test]
fn lcs_anchored() {
    let (a, b) = core_with_insertions(12, Some(60));
    let (m, n) = (a.seq.len(), b.seq.len());
    let full = run(&a, &b, &opts(Alphabet::Dna, Mode::Lcs, AnchorPolicy::Off));
    let o = opts(Alphabet::Dna, Mode::Lcs, AnchorPolicy::Force);
    let rc = Recording::default();
    let r = align(&a, &b, &o, &rc.store_for(), &NoProgress).unwrap();
    assert!(has_warning(&r, "anchored_alignment"));
    assert!(
        r.score >= 0.99 * full.score,
        "{} vs {}",
        r.score,
        full.score
    );
    assert!(r.score <= full.score);
    assert_consumes_both(&r, m, n);
    assert_eq!(r.gaps, GapModel { open: 0, extend: 0 });
    let matches = {
        let (mut i, mut j, mut c) = (0, 0, 0);
        for &op in &r.path.ops {
            match op {
                Op::Diag => {
                    assert_eq!(a.seq[i], b.seq[j], "Lcs Diag only on a match");
                    c += 1;
                    i += 1;
                    j += 1;
                }
                Op::Up => i += 1,
                Op::Left => j += 1,
            }
        }
        c
    };
    assert_eq!(r.score, matches as f64);
    assert!(!r.windows.is_empty());
    check_windows(&r, &rc);
}

#[test]
fn local_anchored_finds_planted_core() {
    let mut g = Lcg(21);
    let core = g.seq(DNA, 1000);
    let (fa, fb) = (700, 300);
    let mut a = g.seq(DNA, fa);
    a.extend_from_slice(&core);
    a.extend(g.seq(DNA, 500));
    let mut b = g.seq(DNA, fb);
    b.extend_from_slice(&core);
    b.extend(g.seq(DNA, 900));
    let (a, b) = (rec("la", &a), rec("lb", &b));

    let full = run(&a, &b, &opts(Alphabet::Dna, Mode::Local, AnchorPolicy::Off));
    let o = opts(Alphabet::Dna, Mode::Local, AnchorPolicy::Force);
    let rc = Recording::default();
    let r = align(&a, &b, &o, &rc.store_for(), &NoProgress).unwrap();
    assert!(has_warning(&r, "anchored_alignment"));
    // The core alone scores 1000 matches; the window is only the chain's
    // bounding box plus a margin, so the full DP may score more by reaching
    // further into the random flanks.
    let core_score = 1000.0 * from_units(o.matrix.score(b'A', b'A') as i64);
    assert!(r.score >= core_score, "{} < {core_score}", r.score);
    assert!(r.score <= full.score);
    let (s, e) = (r.path.start, r.path.end);
    assert!(s.0 <= fa && s.1 <= fb, "core start covered: {s:?}");
    assert!(
        e.0 >= fa + 1000 && e.1 >= fb + 1000,
        "core end covered: {e:?}"
    );
    // The core is aligned to itself (coordinates offset back to the full
    // sequences): Diag ops on the core's diagonal over the core.
    let (mut i, mut j, mut on_core) = (s.0, s.1, 0);
    for &op in &r.path.ops {
        match op {
            Op::Diag => {
                if i >= fa && i < fa + 1000 && i - fa + fb == j {
                    on_core += 1;
                }
                i += 1;
                j += 1;
            }
            Op::Up => i += 1,
            Op::Left => j += 1,
        }
    }
    assert!(on_core >= 990, "{on_core} core columns");
    assert_eq!(
        rescore(&a.seq, &b.seq, &r.path, Mode::Local, &o.matrix, r.gaps),
        r.score
    );
    assert_eq!(r.windows.len(), 1);
    check_windows(&r, &rc);
    let w = &r.windows[0];
    assert!(w.a_range.0 <= s.0 && e.0 <= w.a_range.1);
    assert!(w.b_range.0 <= s.1 && e.1 <= w.b_range.1);
    assert!(
        w.a_range.1 - w.a_range.0 < a.seq.len(),
        "window, not the whole matrix"
    );
}

#[test]
fn large_inputs_auto_policy() {
    // 6000 x 5000 = 30M cells, far below AUTO_ANCHOR_CELLS (5e10): Auto runs
    // the full DP in every mode, with no warning (SemiGlobal included: the
    // unsupported-mode warning is only for inputs Auto would anchor). Force
    // anchors Global on the same input. The Auto decision at and above the
    // 5e10 threshold, Local's exclusion and overflow safety are unit-tested
    // on `auto_anchors` in src/align/anchor.rs.
    assert_eq!(alignwave_core::align::AUTO_ANCHOR_CELLS, 50_000_000_000);
    let mut g = Lcg(5);
    let core = g.seq(DNA, 4800);
    let mut a = g.seq(DNA, 600);
    a.extend_from_slice(&core);
    a.extend(g.seq(DNA, 600));
    let mut b = g.seq(DNA, 100);
    b.extend_from_slice(&core);
    b.extend(g.seq(DNA, 100));
    let (a, b) = (rec("big_a", &a), rec("big_b", &b));
    assert_eq!((a.seq.len(), b.seq.len()), (6000, 5000));

    let r = run(
        &a,
        &b,
        &opts(Alphabet::Dna, Mode::Global, AnchorPolicy::Force),
    );
    assert!(has_warning(&r, "anchored_alignment"));
    assert_consumes_both(&r, 6000, 5000);

    for mode in [Mode::Global, Mode::SemiGlobal] {
        let rc = Recording::default();
        let o = opts(Alphabet::Dna, mode, AnchorPolicy::Auto);
        let r = align(&a, &b, &o, &rc.store_for(), &NoProgress).unwrap();
        assert!(r.warnings.is_empty(), "{mode:?}: {:?}", r.warnings);
        assert!(r.windows.is_empty(), "{mode:?}");
        assert_eq!(rc.ids(), vec![r.run_id.clone()], "{mode:?}: one full DP");
    }
}

/// The Auto decision end to end, above a lowered threshold (test hook), so
/// the inputs stay small: SemiGlobal runs the full DP with warning
/// `"anchoring_unsupported_mode"`, Global and Lcs anchor, Local does not.
/// At the threshold nothing anchors and nothing warns.
#[test]
fn auto_above_threshold_per_mode() {
    use alignwave_core::align::align_with_auto_threshold;
    let (a, b) = core_with_insertions(17, Some(60));
    let cells = (a.seq.len() * b.seq.len()) as u128;
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs] {
        let o = opts(Alphabet::Dna, mode, AnchorPolicy::Auto);
        let off = run(&a, &b, &opts(Alphabet::Dna, mode, AnchorPolicy::Off));

        let rc = Recording::default();
        let at =
            align_with_auto_threshold(&a, &b, &o, &rc.store_for(), &NoProgress, cells).unwrap();
        assert!(at.warnings.is_empty(), "{mode:?} at: {:?}", at.warnings);
        assert_eq!((at.score, &at.path), (off.score, &off.path), "{mode:?} at");

        let rc = Recording::default();
        let r =
            align_with_auto_threshold(&a, &b, &o, &rc.store_for(), &NoProgress, cells - 1).unwrap();
        match mode {
            Mode::SemiGlobal => {
                let w = r
                    .warnings
                    .iter()
                    .find(|w| w.code == "anchoring_unsupported_mode")
                    .expect("unsupported-mode warning");
                assert!(w.message.contains("semiglobal"), "{}", w.message);
                assert_eq!(r.warnings.len(), 1, "{:?}", r.warnings);
                assert_eq!((r.score, &r.path), (off.score, &off.path));
                assert_eq!(rc.ids(), vec![r.run_id.clone()], "one full DP");
            }
            Mode::Local => {
                assert!(r.warnings.is_empty(), "{:?}", r.warnings);
                assert_eq!((r.score, &r.path), (off.score, &off.path));
            }
            Mode::Global | Mode::Lcs => {
                assert!(has_warning(&r, "anchored_alignment"), "{mode:?}");
                assert!(!r.windows.is_empty(), "{mode:?}");
            }
        }
    }
}

/// Local with Auto never anchors, whatever the size; Force does.
#[test]
fn local_anchors_only_with_force() {
    let mut g = Lcg(23);
    let core = g.seq(DNA, 900);
    let mut a = g.seq(DNA, 300);
    a.extend_from_slice(&core);
    a.extend(g.seq(DNA, 200));
    let mut b = g.seq(DNA, 100);
    b.extend_from_slice(&core);
    b.extend(g.seq(DNA, 400));
    let (a, b) = (rec("loa", &a), rec("lob", &b));
    let auto = run(
        &a,
        &b,
        &opts(Alphabet::Dna, Mode::Local, AnchorPolicy::Auto),
    );
    let off = run(&a, &b, &opts(Alphabet::Dna, Mode::Local, AnchorPolicy::Off));
    assert_eq!((auto.score, &auto.path), (off.score, &off.path));
    assert!(auto.warnings.is_empty() && auto.windows.is_empty());
    let force = run(
        &a,
        &b,
        &opts(Alphabet::Dna, Mode::Local, AnchorPolicy::Force),
    );
    assert!(has_warning(&force, "anchored_alignment"));
}

#[test]
fn policies_and_refusals() {
    let (a, b) = core_with_insertions(13, None);
    // Auto on a small input does not anchor.
    let auto = run(
        &a,
        &b,
        &opts(Alphabet::Dna, Mode::Global, AnchorPolicy::Auto),
    );
    let off = run(
        &a,
        &b,
        &opts(Alphabet::Dna, Mode::Global, AnchorPolicy::Off),
    );
    assert_eq!((auto.score, &auto.path), (off.score, &off.path));
    assert!(auto.warnings.is_empty() && auto.windows.is_empty());

    // SemiGlobal + Force is unsupported, before any DP.
    let o = opts(Alphabet::Dna, Mode::SemiGlobal, AnchorPolicy::Force);
    let e = align(&a, &b, &o, &no_store, &NoProgress).unwrap_err();
    assert!(matches!(e, AwError::Unsupported(_)), "{e}");
    let e = anchored_align(&a, &b, &o, &no_store, &NoProgress).unwrap_err();
    assert!(matches!(e, AwError::Unsupported(_)), "{e}");

    // local_hits > 1 with anchoring that applies is invalid input...
    let mut o = opts(Alphabet::Dna, Mode::Local, AnchorPolicy::Force);
    o.local_hits = 2;
    let e = align(&a, &b, &o, &no_store, &NoProgress).unwrap_err();
    assert!(
        matches!(&e, AwError::InvalidInput(m) if m.contains("anchoring")),
        "{e}"
    );
    // ...but fine when Auto does not anchor.
    o.anchoring = AnchorPolicy::Auto;
    let r = run(&a, &b, &o);
    assert!(r.warnings.is_empty());

    // anchored_align validates like align.
    let empty = rec("empty", b"");
    let o = opts(Alphabet::Dna, Mode::Global, AnchorPolicy::Force);
    assert!(matches!(
        anchored_align(&a, &empty, &o, &no_store, &NoProgress),
        Err(AwError::InvalidInput(_))
    ));
}

#[test]
fn store_errors_propagate() {
    let (a, b) = core_with_insertions(14, Some(60));
    let o = opts(Alphabet::Dna, Mode::Global, AnchorPolicy::Force);
    let failing = |id: &str| -> Result<Box<dyn CheckpointStore>> {
        Err(AwError::Store(format!("no store for {id}")))
    };
    let e = align(&a, &b, &o, &failing, &NoProgress).unwrap_err();
    assert!(matches!(&e, AwError::Store(m) if m.contains("-w0")), "{e}");
}

/// Anchored Lcs and Local runs: with playback every tiled window requests
/// `<run_id>-w<k>` and has a matching WindowRun; without playback
/// `store_for` is never called, `windows` is empty and the result is the
/// same.
#[test]
fn window_stores_follow_playback() {
    let (a, b) = core_with_insertions(16, Some(60));
    let mut g = Lcg(22);
    let core = g.seq(DNA, 800);
    let mut la = g.seq(DNA, 400);
    la.extend_from_slice(&core);
    la.extend(g.seq(DNA, 300));
    let mut lb = g.seq(DNA, 200);
    lb.extend_from_slice(&core);
    lb.extend(g.seq(DNA, 500));
    let (la, lb) = (rec("pa", &la), rec("pb", &lb));
    for (mode, x, y) in [(Mode::Lcs, &a, &b), (Mode::Local, &la, &lb)] {
        let mut o = opts(Alphabet::Dna, mode, AnchorPolicy::Force);
        o.playback = true;
        let rc = Recording::default();
        let with = align(x, y, &o, &rc.store_for(), &NoProgress).unwrap();
        assert!(has_warning(&with, "anchored_alignment"), "{mode:?}");
        assert!(!with.windows.is_empty(), "{mode:?}");
        let ids = rc.ids();
        let names: Vec<String> = with.windows.iter().map(|w| w.run_id.clone()).collect();
        assert_eq!(ids, names, "{mode:?}: one store_for call per WindowRun");
        for (k, id) in ids.iter().enumerate() {
            assert_eq!(*id, format!("{}-w{k}", with.run_id));
        }
        check_windows(&with, &rc);

        o.playback = false;
        let rc = Recording::default();
        let without = align(x, y, &o, &rc.store_for(), &NoProgress).unwrap();
        assert_eq!(
            rc.ids().len(),
            0,
            "{mode:?}: store_for called without playback"
        );
        assert!(without.windows.is_empty(), "{mode:?}");
        assert!(has_warning(&without, "anchored_alignment"));
        assert_eq!(
            (without.score, &without.path),
            (with.score, &with.path),
            "{mode:?}"
        );
        let d = anchored_align(x, y, &o, &no_store, &NoProgress)
            .unwrap()
            .unwrap();
        assert!(d.windows.is_empty());
    }
}
