//! Pairwise API: scores against rust-bio, Hirschberg against the tiled
//! engine, statistics, multi-hit local search and input validation.

use std::path::PathBuf;
use std::sync::Mutex;

use alignwave_core::align::hirschberg_leaf;
use alignwave_core::align::{mem_store_estimate, NO_PLAYBACK_STORE_BUDGET};
use alignwave_core::dp::reference;
use alignwave_core::*;
use bio::alignment::pairwise::Aligner;
use proptest::prelude::*;

const DNA: &[u8] = b"ACGT";
const AA: &[u8] = b"ARNDCQEGHILKMFPSTWYV";

// ---------- helpers ----------

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data")
        .join(name)
}

fn fixture(name: &str) -> SeqRecord {
    let (mut recs, _) = read_fasta(&data(&format!("{name}.fasta"))).unwrap();
    assert_eq!(recs.len(), 1, "{name}");
    recs.remove(0)
}

fn rec(id: &str, seq: &[u8]) -> SeqRecord {
    SeqRecord {
        id: id.into(),
        description: String::new(),
        original_header: id.into(),
        seq: seq.to_vec(),
        source_file: "test".into(),
    }
}

fn prefix(r: &SeqRecord, len: usize) -> SeqRecord {
    let mut r = r.clone();
    r.seq.truncate(len);
    r
}

fn mem_stores() -> impl Fn(&str) -> Result<Box<dyn CheckpointStore>> {
    |_: &str| Ok(Box::new(MemStore::new()) as Box<dyn CheckpointStore>)
}

fn no_store(id: &str) -> Result<Box<dyn CheckpointStore>> {
    panic!("store_for must not be called (asked for {id})")
}

fn run(a: &SeqRecord, b: &SeqRecord, opts: &PairwiseOptions) -> PairwiseResult {
    align(a, b, opts, &mem_stores(), &NoProgress).unwrap()
}

fn opts(alpha: Alphabet, mode: Mode) -> PairwiseOptions {
    PairwiseOptions::defaults(alpha, mode)
}

/// Tiled engine + traceback for Mode::Global, the canonical path.
fn tiled_global(a: &[u8], b: &[u8], m: &SubstMatrix, g: GapModel, tile: usize) -> (i32, Path) {
    let s = ResidueScorer::new(a, b, m);
    let p = DpProblem {
        mode: Mode::Global,
        gaps: g,
        scorer: &s,
        kernel: KernelKind::Auto,
    };
    let store = MemStore::new();
    let grid = TileGrid {
        m: a.len(),
        n: b.len(),
        tile,
    };
    let sum = run_forward(&p, grid, &store, &NoProgress).unwrap();
    (sum.score, traceback(&p, &sum, &store).unwrap())
}

/// Residues of `a` and `b` consumed by a path, as half-open ranges.
fn residues(p: &Path) -> (std::ops::Range<usize>, std::ops::Range<usize>) {
    (p.start.0..p.end.0, p.start.1..p.end.1)
}

/// Cells entered by the ops of a path (the start cell consumes nothing).
fn cells(p: &Path) -> Vec<(usize, usize)> {
    let (mut i, mut j) = p.start;
    p.ops
        .iter()
        .map(|op| {
            match op {
                Op::Diag => {
                    i += 1;
                    j += 1
                }
                Op::Up => i += 1,
                Op::Left => j += 1,
            }
            (i, j)
        })
        .collect()
}

fn overlaps(x: &std::ops::Range<usize>, y: &std::ops::Range<usize>) -> bool {
    x.start < y.end && y.start < x.end
}

/// Deterministic pseudo-random residues (64-bit LCG).
fn random_seq(alpha: &[u8], len: usize, seed: u64) -> Vec<u8> {
    let mut x = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    (0..len)
        .map(|_| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            alpha[((x >> 33) % alpha.len() as u64) as usize]
        })
        .collect()
}

#[derive(Default)]
struct Recorder(Mutex<Vec<ProgressEvent>>);

impl ProgressSink for Recorder {
    fn event(&self, e: ProgressEvent) {
        self.0.lock().unwrap().push(e);
    }
}

// ---------- rust-bio cross-check ----------

/// Our score (f64) times SCALE, bio scores in integer units times SCALE.
fn bio_check(a: &SeqRecord, b: &SeqRecord, alpha: Alphabet, check_reference: bool) {
    let o = opts(alpha, Mode::Global);
    let m = o.matrix.clone();
    // Our gaps (-5, -1): first gap residue -5, each further -1. bio adds
    // gap_open once on top of gap_extend per residue.
    let (open, extend) = (-5, -1);
    let score = |x: u8, y: u8| m.score(x, y) / SCALE;
    let mut al = Aligner::with_capacity(a.seq.len(), b.seq.len(), open - extend, extend, score);
    let ctx = format!("{} x {} ({} x {})", a.id, b.id, a.seq.len(), b.seq.len());
    let units = |r: &PairwiseResult| (r.score * SCALE as f64) as i64;

    let g = run(a, b, &opts(alpha, Mode::Global));
    let bg = al.global(&a.seq, &b.seq).score as i64;
    assert_eq!(units(&g), bg * SCALE as i64, "global {ctx}");

    let l = run(a, b, &opts(alpha, Mode::Local));
    let bl = al.local(&a.seq, &b.seq).score as i64;
    assert_eq!(units(&l), bl * SCALE as i64, "local {ctx}");

    // bio's semiglobal is global in x and free only at both ends of y, so
    // ours (free end gaps everywhere) is at least as good either way round.
    let s = run(a, b, &opts(alpha, Mode::SemiGlobal));
    let bs1 = al.semiglobal(&a.seq, &b.seq).score as i64;
    let mut al2 = Aligner::with_capacity(b.seq.len(), a.seq.len(), open - extend, extend, score);
    let bs2 = al2.semiglobal(&b.seq, &a.seq).score as i64;
    assert!(
        units(&s) >= bs1.max(bs2) * SCALE as i64,
        "semiglobal {ctx}: ours {} < bio {} / {}",
        s.score,
        bs1,
        bs2
    );
    if check_reference {
        let gaps = GapModel::new(-5.0, -1.0).unwrap();
        let rs = ResidueScorer::new(&a.seq, &b.seq, &o.matrix);
        let (rscore, ops, start, end) = reference::full_dp(Mode::SemiGlobal, gaps, &rs);
        assert_eq!(units(&s), rscore as i64, "semiglobal vs reference {ctx}");
        assert_eq!(
            (s.path.start, s.path.end, &s.path.ops),
            (start, end, &ops),
            "semiglobal path {ctx}"
        );
    }
}

#[test]
fn bio_protein_pairs() {
    let p: Vec<SeqRecord> = (1..=4).map(|k| fixture(&format!("prot{k}"))).collect();
    for x in 0..4 {
        for y in x + 1..4 {
            bio_check(&p[x], &p[y], Alphabet::Protein, true);
        }
    }
}

#[test]
fn bio_dna1_dna2() {
    bio_check(&fixture("dna1"), &fixture("dna2"), Alphabet::Dna, false);
}

#[test]
fn bio_dna3_dna4_prefixes() {
    let a = prefix(&fixture("dna3"), 2000);
    let b = prefix(&fixture("dna4"), 2000);
    bio_check(&a, &b, Alphabet::Dna, false);
}

// ---------- Hirschberg ----------

fn gaps_strategy() -> impl Strategy<Value = GapModel> {
    (-8i32..=0, 0i32..=16).prop_map(|(extend, d)| GapModel {
        open: extend - d,
        extend,
    })
}

fn seq_strategy(alpha: &'static [u8]) -> impl Strategy<Value = Vec<u8>> {
    prop::collection::vec(prop::sample::select(alpha), 1..=300)
}

/// `b` derived from `a` by point edits, so the alignment has long diagonals,
/// gap runs and many co-optimal choices.
fn related(alpha: &'static [u8]) -> impl Strategy<Value = (Vec<u8>, Vec<u8>)> {
    seq_strategy(alpha).prop_flat_map(move |a| {
        let n = a.len();
        (
            Just(a),
            prop::collection::vec((0..3u8, prop::sample::select(alpha)), n),
        )
            .prop_map(|(a, edits)| {
                let mut b = Vec::new();
                for (&c, (kind, r)) in a.iter().zip(edits) {
                    match kind {
                        0 => b.push(c),
                        1 => b.push(r),
                        _ => {
                            if r > c {
                                b.push(c);
                                b.push(r);
                            }
                        }
                    }
                }
                if b.is_empty() {
                    b.push(a[0]);
                }
                (a, b)
            })
    })
}

fn check_hirschberg(a: &[u8], b: &[u8], m: &SubstMatrix, g: GapModel) {
    let (score, path) = tiled_global(a, b, m, g, 64);
    let ctx = format!("m={} n={} {g:?} {}", a.len(), b.len(), m.name);
    let (hs, hp) = hirschberg(a, b, m, g);
    assert_eq!(hs, score, "score {ctx}");
    assert_eq!(hp, path, "path {ctx}");
    // Tiny leaves: the deepest recursion, every split boundary exercised.
    let (ls, lp) = hirschberg_leaf(a, b, m, g, 1);
    assert_eq!(ls, score, "leaf=1 score {ctx}");
    assert_eq!(lp, path, "leaf=1 path {ctx}");
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(48))]

    #[test]
    fn hirschberg_equals_tiled_dna(a in seq_strategy(DNA), b in seq_strategy(DNA), g in gaps_strategy()) {
        check_hirschberg(&a, &b, &SubstMatrix::builtin("EDNAFULL").unwrap(), g);
    }

    #[test]
    fn hirschberg_equals_tiled_protein(a in seq_strategy(AA), b in seq_strategy(AA), g in gaps_strategy()) {
        check_hirschberg(&a, &b, &SubstMatrix::builtin("BLOSUM62").unwrap(), g);
    }

    #[test]
    fn hirschberg_equals_tiled_related_ties((a, b) in related(DNA), g in gaps_strategy()) {
        // +1/-1 with small gaps: many co-optimal paths.
        let m = SubstMatrix::simple(1.0, -1.0, DNA).unwrap();
        check_hirschberg(&a, &b, &m, g);
    }

    #[test]
    fn hirschberg_equals_tiled_related_protein((a, b) in related(AA), g in gaps_strategy()) {
        check_hirschberg(&a, &b, &SubstMatrix::builtin("BLOSUM62").unwrap(), g);
    }
}

#[test]
fn hirschberg_edge_shapes() {
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    for (a, b) in [
        (&b""[..], &b""[..]),
        (b"", b"ACGT"),
        (b"ACGT", b""),
        (b"A", b"A"),
        (b"A", b"C"),
        (b"A", b"ACGTACGT"),
        (b"ACGTACGT", b"T"),
    ] {
        let s = ResidueScorer::new(a, b, &m);
        let (score, ops, start, end) = reference::full_dp(Mode::Global, g, &s);
        let (hs, hp) = hirschberg(a, b, &m, g);
        assert_eq!(hs, score, "{a:?} {b:?}");
        assert_eq!((hp.start, hp.end, hp.ops), (start, end, ops), "{a:?} {b:?}");
    }
}

#[test]
fn hirschberg_full_length_egfr_met() {
    let (a, b) = (fixture("P00533"), fixture("P08581"));
    let m = SubstMatrix::builtin("BLOSUM62").unwrap();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let (score, path) = tiled_global(&a.seq, &b.seq, &m, g, 256);
    let (hs, hp) = hirschberg(&a.seq, &b.seq, &m, g);
    assert_eq!(hs, score);
    assert_eq!(hp, path);
}

#[test]
fn no_playback_gives_identical_alignment() {
    let (a, b) = (fixture("prot3"), fixture("prot4"));
    let mut o = opts(Alphabet::Protein, Mode::Global);
    let with = run(&a, &b, &o);
    o.playback = false;
    let started = |ev: &[ProgressEvent], stage: &str| {
        ev.iter()
            .any(|e| matches!(e, ProgressEvent::StageStart { id, .. } if id == stage))
    };
    // Within the budget (I3): the parallel tiled engine with a private
    // MemStore; no store is requested from the caller.
    let grid = TileGrid {
        m: a.seq.len(),
        n: b.seq.len(),
        tile: o.tile,
    };
    assert!(mem_store_estimate(grid) <= NO_PLAYBACK_STORE_BUDGET);
    let recorder = Recorder::default();
    let tiled = align(&a, &b, &o, &no_store, &recorder).unwrap();
    {
        let ev = recorder.0.lock().unwrap();
        assert!(started(&ev, "dp.forward"));
        assert!(!started(&ev, "dp.hirschberg"));
    }
    // Above the budget (tile 1 here: about 1.2 KB of store per cell):
    // linear-space Hirschberg.
    let big = (a.seq.len().max(1100), b.seq.len().max(1100));
    let (la, lb) = (
        rec("la", &random_seq(b"ACDEFGHIKLMNPQRSTVWY", big.0, 5)),
        rec("lb", &random_seq(b"ACDEFGHIKLMNPQRSTVWY", big.1, 6)),
    );
    let o1 = PairwiseOptions {
        tile: 1,
        ..o.clone()
    };
    let g1 = TileGrid {
        m: big.0,
        n: big.1,
        tile: 1,
    };
    assert!(mem_store_estimate(g1) > NO_PLAYBACK_STORE_BUDGET);
    let recorder = Recorder::default();
    let linear = align(&la, &lb, &o1, &no_store, &recorder).unwrap();
    {
        let ev = recorder.0.lock().unwrap();
        assert!(started(&ev, "dp.hirschberg"));
        assert!(!started(&ev, "dp.forward"));
        assert!(ev
            .iter()
            .any(|e| matches!(e, ProgressEvent::StageEnd { id } if id == "dp.hirschberg")));
    }
    // The reference: playback at tile 256 (tiled == untiled exactly).
    let with_big = run(
        &la,
        &lb,
        &PairwiseOptions {
            playback: true,
            ..o.clone()
        },
    );
    for (x, y) in [(&with, &tiled), (&with_big, &linear)] {
        assert_eq!(x.score, y.score);
        assert_eq!(x.path, y.path);
        assert_eq!(x.aligned_a, y.aligned_a);
        assert_eq!(x.aligned_b, y.aligned_b);
        assert_eq!(x.stats, y.stats);
    }
}

#[test]
fn mem_store_estimate_counts_boundaries_lod_and_overhead() {
    let g = TileGrid {
        m: 51_000,
        n: 66_000,
        tile: 256,
    };
    // 200 x 258 tiles of (513 * 12 + 1024 + 128) bytes: about 375 MB.
    assert_eq!(mem_store_estimate(g), 200 * 258 * (513 * 12 + 1024 + 128));
    assert_eq!(NO_PLAYBACK_STORE_BUDGET, 1 << 30);
}

// ---------- align(): modes, stores, options ----------

#[test]
fn defaults() {
    let o = PairwiseOptions::defaults(Alphabet::Protein, Mode::Local);
    assert_eq!(o.mode, Mode::Local);
    assert_eq!(o.matrix.name, "BLOSUM62");
    assert_eq!(o.gaps, GapModel::new(-5.0, -1.0).unwrap());
    assert_eq!(o.tile, 256);
    assert_eq!(o.kernel, KernelKind::Auto);
    assert!(o.playback);
    assert_eq!(o.anchoring, AnchorPolicy::Auto);
    assert_eq!(o.local_hits, 1);
    assert_eq!(
        PairwiseOptions::defaults(Alphabet::Dna, Mode::Global)
            .matrix
            .name,
        "EDNAFULL"
    );
    assert_eq!(
        PairwiseOptions::defaults(Alphabet::Dna, Mode::Lcs).gaps,
        GapModel { open: 0, extend: 0 }
    );
}

#[test]
fn identical_sequences_full_identity() {
    let a = fixture("prot1");
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs] {
        let r = run(&a, &a, &opts(Alphabet::Protein, mode));
        let ctx = format!("{mode:?}");
        assert_eq!(r.stats.length, a.seq.len(), "{ctx}");
        assert_eq!(r.stats.identities, a.seq.len(), "{ctx}");
        assert_eq!(r.stats.identity_pct, 100.0, "{ctx}");
        assert_eq!(r.stats.similarity_pct, 100.0, "{ctx}");
        assert_eq!(r.stats.gaps, 0, "{ctx}");
        assert_eq!(r.stats.gap_opens, 0, "{ctx}");
        assert_eq!(r.aligned_a, a.seq, "{ctx}");
        assert_eq!(r.aligned_b, a.seq, "{ctx}");
        assert!(r.hits.is_empty(), "{ctx}");
    }
}

#[test]
fn stats_by_hand() {
    // ACGT-TT vs A-GTCTA: Diag A/A, Up C, Diag G/G, Diag T/T, Left C,
    // Diag T/T, Diag T/A.
    let a = rec("a", b"ACGTTT");
    let b = rec("b", b"AGTCTA");
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    let s = ResidueScorer::new(&a.seq, &b.seq, &m);
    let path = Path {
        start: (0, 0),
        end: (6, 6),
        ops: vec![
            Op::Diag,
            Op::Up,
            Op::Diag,
            Op::Diag,
            Op::Left,
            Op::Diag,
            Op::Diag,
        ],
    };
    let st = AlignStats::compute(&path, &s);
    assert_eq!(st.length, 7);
    assert_eq!(st.identities, 4);
    assert_eq!(st.similarities, 4);
    assert_eq!(st.gaps, 2);
    assert_eq!(st.gap_opens, 2);
    assert!((st.identity_pct - 400.0 / 7.0).abs() < 1e-12);

    // Up Left Up: one run in b's row is split by a Left -> 2 runs + 1 run.
    let p2 = Path {
        start: (0, 0),
        end: (2, 1),
        ops: vec![Op::Up, Op::Left, Op::Up],
    };
    let st2 = AlignStats::compute(&p2, &s);
    assert_eq!((st2.gaps, st2.gap_opens), (3, 3));
    assert_eq!((st2.identity_pct, st2.similarity_pct), (0.0, 0.0));

    let empty = Path {
        start: (3, 3),
        end: (3, 3),
        ops: vec![],
    };
    let st3 = AlignStats::compute(&empty, &s);
    assert_eq!(st3.length, 0);
    assert_eq!((st3.identity_pct, st3.similarity_pct), (0.0, 0.0));
}

#[test]
fn local_stats_cover_aligned_region_only() {
    let a = rec("a", b"TTTTTTTTACGTACGTACGTTTTTTTT");
    let b = rec("b", b"GGGGGACGTACGTACGTGGGGG");
    let r = run(&a, &b, &opts(Alphabet::Dna, Mode::Local));
    assert_eq!(r.path.start, (8, 5));
    assert_eq!(r.stats.length, 12);
    assert_eq!(r.stats.identity_pct, 100.0);
    assert_eq!(r.aligned_a, b"ACGTACGTACGT");
    assert_eq!(r.score, 12.0 * 5.0);
}

#[test]
fn lcs_ignores_gap_options() {
    let a = rec("a", b"ACGTTGCA");
    let b = rec("b", b"AGTTCA");
    let mut o = opts(Alphabet::Dna, Mode::Lcs);
    o.gaps = GapModel::new(-5.0, -1.0).unwrap();
    let r = run(&a, &b, &o);
    assert_eq!(r.gaps, GapModel { open: 0, extend: 0 });
    assert_eq!(r.score, 6.0, "LCS length");
    assert_eq!(r.stats.identities, 6);
}

#[test]
fn dirstore_matches_memstore() {
    let (a, b) = (fixture("prot2"), fixture("prot3"));
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs] {
        let mut o = opts(Alphabet::Protein, mode);
        o.tile = 32;
        let dir = tempfile::tempdir().unwrap();
        let asked = Mutex::new(Vec::new());
        let dirs = |id: &str| -> Result<Box<dyn CheckpointStore>> {
            asked.lock().unwrap().push(id.to_string());
            Ok(Box::new(DirStore::new(dir.path().join(id))?))
        };
        let x = align(&a, &b, &o, &dirs, &NoProgress).unwrap();
        assert_eq!(*asked.lock().unwrap(), vec![x.run_id.clone()], "{mode:?}");
        assert!(dir.path().join(&x.run_id).is_dir());
        let y = run(&a, &b, &o);
        assert_eq!((x.score, &x.path), (y.score, &y.path), "{mode:?}");
    }
}

#[test]
fn tile_size_does_not_change_result() {
    let (a, b) = (fixture("prot1"), fixture("prot4"));
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs] {
        let base = run(&a, &b, &opts(Alphabet::Protein, mode));
        for tile in [1, 7, 64, 1000] {
            let mut o = opts(Alphabet::Protein, mode);
            o.tile = tile;
            let r = run(&a, &b, &o);
            assert_eq!(
                (r.score, &r.path),
                (base.score, &base.path),
                "{mode:?} {tile}"
            );
        }
    }
}

#[test]
fn explicit_scalar_kernel_matches_auto() {
    let (a, b) = (fixture("prot1"), fixture("prot2"));
    let mut o = opts(Alphabet::Protein, Mode::Global);
    let auto = run(&a, &b, &o);
    o.kernel = KernelKind::Scalar;
    let sc = run(&a, &b, &o);
    assert_eq!((auto.score, &auto.path), (sc.score, &sc.path));
    assert_eq!(sc.kernel, KernelKind::Scalar);
    assert_ne!(auto.kernel, KernelKind::Auto);
}

#[test]
fn run_id_is_deterministic_and_sanitised() {
    let a = rec("sp|P01308|INS HUMAN", b"ACGT");
    let b = rec("b.1_x-y", b"ACGA");
    let r = run(&a, &b, &opts(Alphabet::Dna, Mode::SemiGlobal));
    assert_eq!(r.run_id, "pair-semiglobal-sp_P01308_INS_HUMAN-b.1_x-y");
    assert_eq!(
        run(&a, &b, &opts(Alphabet::Dna, Mode::SemiGlobal)).run_id,
        r.run_id
    );
    assert_eq!(
        run(&a, &b, &opts(Alphabet::Dna, Mode::Lcs)).run_id,
        "pair-lcs-sp_P01308_INS_HUMAN-b.1_x-y"
    );
}

#[test]
fn anchoring_policies() {
    // Small inputs: Auto does not anchor, so it is Off exactly. Force is
    // covered in tests/anchor.rs.
    let (a, b) = (fixture("prot1"), fixture("prot2"));
    let mut o = opts(Alphabet::Protein, Mode::Global);
    let auto = run(&a, &b, &o);
    o.anchoring = AnchorPolicy::Off;
    let off = run(&a, &b, &o);
    assert_eq!((auto.score, &auto.path), (off.score, &off.path));
    assert!(auto.warnings.is_empty() && auto.windows.is_empty());
    let mut o = opts(Alphabet::Protein, Mode::SemiGlobal);
    o.anchoring = AnchorPolicy::Force;
    let e = align(&a, &b, &o, &no_store, &NoProgress).unwrap_err();
    assert!(
        matches!(&e, AwError::Unsupported(m) if m.contains("semiglobal")),
        "{e}"
    );
}

#[test]
fn empty_sequence_is_invalid_input() {
    let a = rec("alpha", b"ACGT");
    let e = rec("empty_one", b"");
    for (x, y) in [(&a, &e), (&e, &a)] {
        let err = align(
            x,
            y,
            &opts(Alphabet::Dna, Mode::Global),
            &mem_stores(),
            &NoProgress,
        )
        .unwrap_err();
        assert!(
            matches!(&err, AwError::InvalidInput(m) if m.contains("empty_one")),
            "{err}"
        );
    }
}

#[test]
fn bad_options_are_invalid_input() {
    let (a, b) = (rec("a", b"ACGT"), rec("b", b"ACGA"));
    let bad = |f: &dyn Fn(&mut PairwiseOptions)| {
        let mut o = opts(Alphabet::Dna, Mode::Local);
        f(&mut o);
        align(&a, &b, &o, &mem_stores(), &NoProgress).unwrap_err()
    };
    for e in [
        bad(&|o| {
            o.gaps = GapModel {
                open: -1,
                extend: -8,
            }
        }),
        bad(&|o| o.gaps = GapModel { open: 4, extend: 4 }),
        bad(&|o| o.tile = 0),
        bad(&|o| o.local_hits = 0),
        bad(&|o| {
            o.mode = Mode::Global;
            o.local_hits = 2
        }),
    ] {
        assert!(matches!(e, AwError::InvalidInput(_)), "{e}");
    }
}

// ---------- multi-hit local ----------

#[test]
fn three_planted_repeats_give_three_disjoint_hits() {
    let motifs: Vec<Vec<u8>> = (0..3).map(|k| random_seq(AA, 30, 100 + k)).collect();
    // Backgrounds that score W/C = -2 against each other.
    let (bg_a, bg_b) = ([b'W'; 40], [b'C'; 40]);
    let mut a = Vec::new();
    let mut b = Vec::new();
    for k in 0..3 {
        a.extend(bg_a);
        a.extend(&motifs[k]);
        // b holds the motifs in reverse order, so no hit can chain two.
        b.extend(bg_b);
        b.extend(&motifs[2 - k]);
    }
    a.extend(bg_a);
    b.extend(bg_b);
    let (ra, rb) = (rec("a", &a), rec("b", &b));
    let mut o = opts(Alphabet::Protein, Mode::Local);
    let single = run(&ra, &rb, &o);
    o.local_hits = 3;
    let multi = run(&ra, &rb, &o);
    assert_eq!(multi.path, single.path, "first hit unchanged");
    assert_eq!(multi.score, single.score);
    assert_eq!(multi.hits.len(), 2, "two extra hits");

    let all: Vec<&Path> = std::iter::once(&multi.path).chain(&multi.hits).collect();
    for (x, p) in all.iter().enumerate() {
        assert!(!p.ops.is_empty());
        let (ar, br) = residues(p);
        // Each hit covers one planted motif in both sequences.
        let ka = (0..3).find(|&k| {
            let s = 40 * (k + 1) + 30 * k;
            ar.start <= s + 5 && ar.end >= s + 25
        });
        assert!(ka.is_some(), "hit {x} {ar:?} covers no motif in a");
        for q in &all[x + 1..] {
            let (ar2, br2) = residues(q);
            assert!(!overlaps(&ar, &ar2), "a residues {ar:?} {ar2:?}");
            assert!(!overlaps(&br, &br2), "b residues {br:?} {br2:?}");
            let c1 = cells(p);
            assert!(cells(q).iter().all(|c| !c1.contains(c)), "shared cell");
        }
    }
}

#[test]
fn multi_hit_stops_when_nothing_positive_is_left() {
    let (a, b) = (rec("a", b"WWWW"), rec("b", b"WWWW"));
    let mut o = opts(Alphabet::Protein, Mode::Local);
    o.local_hits = 5;
    let r = run(&a, &b, &o);
    assert_eq!(r.path.ops.len(), 4);
    assert!(r.hits.is_empty());
}

#[test]
fn multi_hit_refuses_huge_matrices() {
    let a = rec("big_a", &vec![b'A'; 5001]);
    let b = rec("big_b", &vec![b'A'; 5001]);
    let mut o = opts(Alphabet::Dna, Mode::Local);
    o.local_hits = 2;
    let e = align(&a, &b, &o, &mem_stores(), &NoProgress).unwrap_err();
    assert!(matches!(e, AwError::InvalidInput(_)), "{e}");
}

// ---------- degenerate inputs through align() ----------

const MODES: [Mode; 4] = [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs];

fn assert_empty_stats(s: &AlignStats) {
    assert_eq!(s.length, 0);
    assert_eq!(
        (s.identities, s.similarities, s.gaps, s.gap_opens),
        (0, 0, 0, 0)
    );
    assert_eq!((s.identity_pct, s.similarity_pct), (0.0, 0.0));
}

#[test]
fn local_nothing_positive() {
    let (a, b) = (rec("w", b"W"), rec("c", b"C"));
    for hits in [1, 3] {
        let mut o = opts(Alphabet::Protein, Mode::Local);
        o.local_hits = hits;
        let r = run(&a, &b, &o);
        assert_eq!(r.score, 0.0, "hits={hits}");
        assert!(r.path.ops.is_empty(), "hits={hits}");
        assert_eq!(r.path.start, r.path.end, "hits={hits}");
        assert_eq!(r.path.end, (0, 0), "hits={hits}");
        assert!(r.aligned_a.is_empty() && r.aligned_b.is_empty());
        assert_empty_stats(&r.stats);
        assert!(r.hits.is_empty(), "hits={hits}");
    }
}

#[test]
fn lcs_no_common_residue() {
    let (a, b) = (rec("a", b"AAA"), rec("b", b"CC"));
    let r = run(&a, &b, &opts(Alphabet::Dna, Mode::Lcs));
    assert_eq!(r.score, 0.0);
    assert!(
        r.path.ops.iter().all(|&op| op != Op::Diag),
        "{:?}",
        r.path.ops
    );
    assert_eq!(r.path.ops.iter().filter(|&&op| op == Op::Up).count(), 3);
    assert_eq!(r.path.ops.iter().filter(|&&op| op == Op::Left).count(), 2);
    assert_eq!((r.path.start, r.path.end), ((0, 0), (3, 2)));
    let ls = LcsScorer::new(&a.seq, &b.seq);
    let (score, ops, start, end) =
        reference::full_dp(Mode::Lcs, GapModel { open: 0, extend: 0 }, &ls);
    assert_eq!(score, 0);
    assert_eq!((r.path.start, r.path.end, &r.path.ops), (start, end, &ops));
    assert_eq!(
        (r.stats.length, r.stats.gaps, r.stats.identities),
        (5, 5, 0)
    );
}

#[test]
fn one_by_one_every_mode() {
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    for (x, y) in [(b"A", b"A"), (b"A", b"C")] {
        let (a, b) = (rec("a", x), rec("b", y));
        let is_match = x == y;
        for mode in MODES {
            let ctx = format!("{mode:?} {x:?} {y:?}");
            let mut runs = vec![run(&a, &b, &opts(Alphabet::Dna, mode))];
            if mode == Mode::Global {
                let mut o = opts(Alphabet::Dna, mode);
                o.playback = false;
                runs.push(run(&a, &b, &o));
            }
            let (rscore, rops, rstart, rend) = if mode == Mode::Lcs {
                let ls = LcsScorer::new(x, y);
                reference::full_dp(mode, GapModel { open: 0, extend: 0 }, &ls)
            } else {
                let rs = ResidueScorer::new(x, y, &m);
                reference::full_dp(mode, g, &rs)
            };
            for r in &runs {
                assert_eq!(r.score * SCALE as f64, rscore as f64, "{ctx}");
                assert_eq!(
                    (r.path.start, r.path.end, &r.path.ops),
                    (rstart, rend, &rops),
                    "{ctx}"
                );
                match (mode, is_match) {
                    (_, true) => {
                        assert_eq!(r.path.ops, vec![Op::Diag], "{ctx}");
                        assert_eq!(r.score, if mode == Mode::Lcs { 1.0 } else { 5.0 }, "{ctx}");
                        assert_eq!(r.stats.identity_pct, 100.0, "{ctx}");
                    }
                    // A/C = -4 beats two gaps (-10).
                    (Mode::Global, false) => {
                        assert_eq!(r.path.ops, vec![Op::Diag], "{ctx}");
                        assert_eq!(r.score, -4.0, "{ctx}");
                        assert_eq!((r.stats.identities, r.stats.similarities), (0, 0), "{ctx}");
                    }
                    (Mode::Local | Mode::SemiGlobal, false) => {
                        assert_eq!(r.score, 0.0, "{ctx}");
                        assert!(r.path.ops.is_empty(), "{ctx}");
                        assert_empty_stats(&r.stats);
                    }
                    (Mode::Lcs, false) => {
                        assert_eq!(r.score, 0.0, "{ctx}");
                        assert_eq!(r.path.ops.len(), 2, "{ctx}");
                        assert!(!r.path.ops.contains(&Op::Diag), "{ctx}");
                    }
                }
            }
        }
    }
}

#[test]
fn identical_sequences_score_is_sum_of_self_scores() {
    for (name, alpha) in [("prot2", Alphabet::Protein), ("dna2", Alphabet::Dna)] {
        let a = fixture(name);
        for mode in MODES {
            let o = opts(alpha, mode);
            let r = run(&a, &a, &o);
            let ctx = format!("{name} {mode:?}");
            assert!(r.path.ops.iter().all(|&op| op == Op::Diag), "{ctx}");
            assert_eq!(r.path.ops.len(), a.seq.len(), "{ctx}");
            assert_eq!(r.stats.identity_pct, 100.0, "{ctx}");
            let want = if mode == Mode::Lcs {
                a.seq.len() as f64
            } else {
                let units: i64 = a.seq.iter().map(|&c| o.matrix.score(c, c) as i64).sum();
                from_units(units)
            };
            assert_eq!(r.score, want, "{ctx}");
        }
    }
}

#[test]
fn stage_and_limit_constants_at_crate_root() {
    assert_eq!(alignwave_core::STAGE_HIRSCHBERG, "dp.hirschberg");
    assert_eq!(alignwave_core::MAX_MULTI_HIT_CELLS, 25_000_000);
}
