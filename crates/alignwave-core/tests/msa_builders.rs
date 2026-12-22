//! MSA builders (progressive, FFT-banded, library) and the SP score.
//!
//! Fixture sets: `prot1`–`prot4` in full (110–443 residues) and the first
//! [`DNA_PREFIX`] bases of `dna1`–`dna4` (the full DNA files are 0.7–66 kb;
//! a 66 kb × 51 kb profile DP per merge would take far too long in a debug
//! test run).

use std::path::PathBuf;
use std::sync::Mutex;

use alignwave_core::msa::{
    best_of, build, build_all, fft_band, fft_diagonal, fft_half_width, merge_msas, residue_signal,
    sp_score, Builder, MergeStep, MsaDp, FFT_HALF_WIDTH, MSA_TILE,
};
use alignwave_core::*;

const DNA_PREFIX: usize = 1000;

// ---------- helpers ----------

fn rec(id: &str, seq: &[u8]) -> SeqRecord {
    SeqRecord {
        id: id.into(),
        description: String::new(),
        original_header: id.into(),
        seq: seq.to_vec(),
        source_file: "test".into(),
    }
}

fn msa(rows: &[&[u8]]) -> Msa {
    Msa {
        ids: (0..rows.len()).map(|i| format!("s{i}")).collect(),
        rows: rows.iter().map(|r| r.to_vec()).collect(),
    }
}

fn fixture(name: &str) -> SeqRecord {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data")
        .join(format!("{name}.fasta"));
    let (mut recs, _) = read_fasta(&p).unwrap();
    recs.remove(0)
}

fn lcg(seed: u64) -> impl FnMut() -> u64 {
    let mut s = seed;
    move || {
        s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        s >> 33
    }
}

fn random_seq(alpha: &[u8], len: usize, next: &mut impl FnMut() -> u64) -> Vec<u8> {
    (0..len)
        .map(|_| alpha[(next() % alpha.len() as u64) as usize])
        .collect()
}

/// `s` with about one point substitution per `every` residues.
fn mutate(s: &[u8], alpha: &[u8], every: u64, next: &mut impl FnMut() -> u64) -> Vec<u8> {
    s.iter()
        .map(|&c| {
            if next().is_multiple_of(every) {
                alpha[(next() % alpha.len() as u64) as usize]
            } else {
                c
            }
        })
        .collect()
}

const PROT: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
const DNA: &[u8] = b"ACGT";

fn blosum() -> SubstMatrix {
    SubstMatrix::builtin(default_matrix(Alphabet::Protein)).unwrap()
}

fn dna_matrix() -> SubstMatrix {
    SubstMatrix::builtin(default_matrix(Alphabet::Dna)).unwrap()
}

fn gaps() -> GapModel {
    GapModel::new(-5.0, -1.0).unwrap()
}

fn tree_for(seqs: &[SeqRecord], m: &SubstMatrix, g: GapModel) -> Tree {
    let d = distance_matrix(seqs, m, g, &NoProgress).unwrap();
    build_tree(&d, TreeMethod::Upgma).unwrap()
}

fn mem_factory() -> impl Fn(&str) -> Result<Box<dyn CheckpointStore>> + Sync {
    |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) }
}

fn panicking_factory(id: &str) -> Result<Box<dyn CheckpointStore>> {
    panic!("store_for called with '{id}' although playback is off")
}

const ALL: [Builder; 3] = [Builder::Progressive, Builder::FftBanded, Builder::Library];

fn run(
    b: Builder,
    seqs: &[SeqRecord],
    m: &SubstMatrix,
    g: GapModel,
    playback: bool,
) -> (Msa, Vec<MergeStep>) {
    let t = tree_for(seqs, m, g);
    if playback {
        build(
            b,
            seqs,
            &t,
            m,
            g,
            MsaDp::default(),
            &mem_factory(),
            true,
            &NoProgress,
        )
        .unwrap()
    } else {
        build(
            b,
            seqs,
            &t,
            m,
            g,
            MsaDp::default(),
            &panicking_factory,
            false,
            &NoProgress,
        )
        .unwrap()
    }
}

/// The MSA is well formed, in input order, and its ungapped rows are the
/// inputs.
fn check_msa(out: &Msa, seqs: &[SeqRecord]) {
    out.validate().unwrap();
    assert_eq!(out.nseq(), seqs.len());
    for (k, s) in seqs.iter().enumerate() {
        assert_eq!(out.ids[k], s.id);
        assert_eq!(out.ungapped(k), s.seq, "row {k} ('{}')", s.id);
    }
    // No all-gap columns.
    for c in 0..out.len() {
        assert!(
            out.rows.iter().any(|r| r[c] != b'-'),
            "column {c} is all gaps"
        );
    }
}

fn prot_set() -> Vec<SeqRecord> {
    ["prot1", "prot2", "prot3", "prot4"]
        .iter()
        .map(|n| fixture(n))
        .collect()
}

fn dna_set() -> Vec<SeqRecord> {
    ["dna1", "dna2", "dna3", "dna4"]
        .iter()
        .map(|n| {
            let mut r = fixture(n);
            r.seq.truncate(DNA_PREFIX);
            r
        })
        .collect()
}

// ---------- sp_score ----------

#[test]
fn sp_score_hand_computed_3x5() {
    // Columns:   0 1 2 3 4
    // r0         A C - - T
    // r1         A - - G T
    // r2         - C G G T
    // match +2, mismatch -1; gap open -5 (first residue), extend -1.
    // (0,1): +2, open -5, gap-gap 0 (stays in gap), extend -1, +2  = -2
    // (0,2): open -5, +2, open -5, extend -1, +2                   = -7
    // (1,2): open -5, extend -1 (gap moved rows, still in gap),
    //        extend -1, +2, +2                                     = -3
    let m = SubstMatrix::simple(2.0, -1.0, b"ACGT").unwrap();
    let a = msa(&[b"AC--T", b"A--GT", b"-CGGT"]);
    assert_eq!(sp_score(&a, &m, gaps()), -12 * SCALE as i64);
}

#[test]
fn sp_score_end_gaps_and_gap_gap_columns_carry_gap_state() {
    let m = SubstMatrix::simple(1.0, -1.0, b"ACGT").unwrap();
    // End gaps: "--AC" vs "GGAC": open -5, extend -1, +1, +1 = -4.
    assert_eq!(
        sp_score(&msa(&[b"--AC", b"GGAC"]), &m, gaps()),
        -4 * SCALE as i64
    );
    // An all-gap pair column scores 0.
    assert_eq!(
        sp_score(&msa(&[b"A-C", b"A-C"]), &m, gaps()),
        2 * SCALE as i64
    );
    // ... and starts the gap state, as upstream: the residue-vs-gap column
    // right after it costs extend (-1), not open (-5). +1, 0, -1, +1 = 1.
    assert_eq!(
        sp_score(&msa(&[b"A-CG", b"A--G"]), &m, gaps()),
        SCALE as i64
    );
    // Without the gap-gap column the same gap opens: +1, -5, +1 = -3.
    assert_eq!(
        sp_score(&msa(&[b"ACG", b"A-G"]), &m, gaps()),
        -3 * SCALE as i64
    );
    assert_eq!(sp_score(&msa(&[b"ACGT"]), &m, gaps()), 0);
}

// ---------- best_of ----------

#[test]
fn best_of_picks_max_sp_and_ties_go_to_progressive() {
    let m = SubstMatrix::simple(2.0, -1.0, b"ACGT").unwrap();
    let good = msa(&[b"ACGT", b"ACGT"]);
    let bad = msa(&[b"ACGT-", b"-ACGT"]);
    let worse = msa(&[b"ACGT----", b"----ACGT"]);
    let res = vec![
        (Builder::Progressive, bad.clone(), vec![]),
        (Builder::FftBanded, good.clone(), vec![]),
        (Builder::Library, worse.clone(), vec![]),
    ];
    let (b, best, _, scores) = best_of(res, &m, gaps());
    assert_eq!(b, Builder::FftBanded);
    assert_eq!(best, good);
    assert_eq!(
        scores,
        vec![
            (Builder::Progressive, sp_score(&bad, &m, gaps())),
            (Builder::FftBanded, sp_score(&good, &m, gaps())),
            (Builder::Library, sp_score(&worse, &m, gaps())),
        ]
    );
    // Ties: Progressive wins wherever it sits in the input.
    let tie = vec![
        (Builder::Library, good.clone(), vec![]),
        (Builder::FftBanded, good.clone(), vec![]),
        (Builder::Progressive, good.clone(), vec![]),
    ];
    assert_eq!(best_of(tie, &m, gaps()).0, Builder::Progressive);
    // Without Progressive, the enum order decides (FftBanded before Library).
    let tie = vec![
        (Builder::Library, good.clone(), vec![]),
        (Builder::FftBanded, good, vec![]),
    ];
    assert_eq!(best_of(tie, &m, gaps()).0, Builder::FftBanded);
}

// ---------- builders ----------

#[test]
fn every_builder_keeps_protein_fixtures() {
    let seqs = prot_set();
    let m = blosum();
    for b in ALL {
        let (out, steps) = run(b, &seqs, &m, gaps(), true);
        check_msa(&out, &seqs);
        assert_eq!(steps.len(), seqs.len() - 1, "{b:?}");
    }
}

#[test]
fn every_builder_keeps_dna_fixture_prefixes() {
    let seqs = dna_set();
    let m = dna_matrix();
    for b in ALL {
        let (out, steps) = run(b, &seqs, &m, gaps(), false);
        check_msa(&out, &seqs);
        assert_eq!(steps.len(), seqs.len() - 1, "{b:?}");
    }
}

#[test]
fn merge_steps_count_index_children_and_run_ids() {
    let mut next = lcg(7);
    let base = random_seq(PROT, 60, &mut next);
    let seqs: Vec<SeqRecord> = (0..6)
        .map(|k| rec(&format!("p{k}"), &mutate(&base, PROT, 5, &mut next)))
        .collect();
    let m = blosum();
    let t = tree_for(&seqs, &m, gaps());
    let order = t.merge_order();
    for (b, prefix) in [
        (Builder::Progressive, "progressive"),
        (Builder::FftBanded, "fft"),
        (Builder::Library, "library"),
    ] {
        assert_eq!(b.name(), prefix);
        let calls = Mutex::new(Vec::<String>::new());
        let f = |id: &str| -> Result<Box<dyn CheckpointStore>> {
            calls.lock().unwrap().push(id.to_string());
            Ok(Box::new(MemStore::new()))
        };
        let (out, steps) = build(
            b,
            &seqs,
            &t,
            &m,
            gaps(),
            MsaDp::default(),
            &f,
            true,
            &NoProgress,
        )
        .unwrap();
        check_msa(&out, &seqs);
        assert_eq!(steps.len(), seqs.len() - 1);
        let ids: Vec<String> = (0..steps.len()).map(|k| format!("{prefix}-m{k}")).collect();
        // One store per merge, in merge order, with the step's run id.
        assert_eq!(*calls.lock().unwrap(), ids);
        for (k, s) in steps.iter().enumerate() {
            assert_eq!(s.index, k);
            assert_eq!(s.run_id, ids[k]);
            let node = order[k];
            assert_eq!(Some((s.left, s.right)), t.nodes[node].children);
            assert!(s.left_len >= 1 && s.right_len >= 1);
            assert!(s.score.is_finite());
        }
        // The last merge spans the whole alignment.
        let last = steps.last().unwrap();
        assert!(out.len() >= last.left_len.max(last.right_len));
    }
}

#[test]
fn identical_sequences_give_no_gaps() {
    let p = fixture("prot1");
    let seqs: Vec<SeqRecord> = (0..3).map(|k| rec(&format!("c{k}"), &p.seq)).collect();
    let m = blosum();
    for b in ALL {
        let (out, _) = run(b, &seqs, &m, gaps(), true);
        check_msa(&out, &seqs);
        assert_eq!(out.len(), p.seq.len(), "{b:?}");
        assert!(out.rows.iter().all(|r| !r.contains(&b'-')), "{b:?}");
    }
}

#[test]
fn playback_on_and_off_give_identical_msas() {
    let seqs = prot_set();
    let m = blosum();
    for b in ALL {
        let on = run(b, &seqs, &m, gaps(), true);
        let off = run(b, &seqs, &m, gaps(), false);
        assert_eq!(on.0, off.0, "{b:?}");
        assert_eq!(on.1, off.1, "{b:?}");
    }
}

#[test]
fn build_all_matches_individual_builds() {
    let seqs = prot_set();
    let m = blosum();
    let t = tree_for(&seqs, &m, gaps());
    let all = build_all(
        &seqs,
        &t,
        &m,
        gaps(),
        MsaDp::default(),
        &panicking_factory,
        false,
        &NoProgress,
    )
    .unwrap();
    assert_eq!(all.iter().map(|r| r.0).collect::<Vec<_>>(), ALL.to_vec());
    for (b, out, steps) in &all {
        let one = build(
            *b,
            &seqs,
            &t,
            &m,
            gaps(),
            MsaDp::default(),
            &panicking_factory,
            false,
            &NoProgress,
        )
        .unwrap();
        assert_eq!(&one.0, out);
        assert_eq!(&one.1, steps);
    }
    // And on a one-thread pool (sequential joins).
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    let seq = pool
        .install(|| {
            build_all(
                &seqs,
                &t,
                &m,
                gaps(),
                MsaDp::default(),
                &panicking_factory,
                false,
                &NoProgress,
            )
        })
        .unwrap();
    assert_eq!(seq, all);
    let (_, best, _, scores) = best_of(all, &m, gaps());
    check_msa(&best, &seqs);
    assert_eq!(scores.len(), 3);
}

#[test]
fn bad_inputs_are_rejected() {
    let m = blosum();
    let seqs = prot_set();
    let t = tree_for(&seqs, &m, gaps());
    let f = mem_factory();
    // Tree for a different number of sequences.
    let e = build(
        Builder::Progressive,
        &seqs[..3],
        &t,
        &m,
        gaps(),
        MsaDp::default(),
        &f,
        true,
        &NoProgress,
    );
    assert!(matches!(e, Err(AwError::InvalidInput(_))));
    // Fewer than two sequences.
    let e = build(
        Builder::Progressive,
        &seqs[..1],
        &t,
        &m,
        gaps(),
        MsaDp::default(),
        &f,
        true,
        &NoProgress,
    );
    assert!(matches!(e, Err(AwError::InvalidInput(_))));
    // Positive gap penalty.
    let bad = GapModel { open: 4, extend: 0 };
    let e = build(
        Builder::Library,
        &seqs,
        &t,
        &m,
        bad,
        MsaDp::default(),
        &f,
        true,
        &NoProgress,
    );
    assert!(matches!(e, Err(AwError::InvalidInput(_))));
}

// ---------- profile merge ----------

#[test]
fn one_row_merge_equals_pairwise_global() {
    let mut next = lcg(11);
    let m = blosum();
    for (la, lb) in [(50, 47), (120, 90), (13, 70)] {
        let a = random_seq(PROT, la, &mut next);
        let b = mutate(&a[..la.min(lb)], PROT, 4, &mut next);
        let b = [b, random_seq(PROT, lb.saturating_sub(la), &mut next)].concat();
        let (ra, rb) = (rec("a", &a), rec("b", &b));
        let mut o = PairwiseOptions::defaults(Alphabet::Protein, Mode::Global);
        o.matrix = m.clone();
        o.anchoring = AnchorPolicy::Off;
        o.tile = 32;
        let pw = align(&ra, &rb, &o, &mem_factory(), &NoProgress).unwrap();
        let (merged, path, score) = merge_msas(
            &msa(&[&a]),
            &msa(&[&b]),
            &m,
            gaps(),
            MsaDp::default(),
            &MemStore::new(),
            &NoProgress,
        )
        .unwrap();
        assert_eq!(path, pw.path, "{la}x{lb}");
        assert_eq!(score, pw.score);
        assert_eq!(
            merged.rows,
            vec![pw.aligned_a.clone(), pw.aligned_b.clone()]
        );
    }
}

// ---------- FFT band ----------

#[test]
fn residue_signal_follows_upstream_encoding() {
    assert_eq!(
        residue_signal(b"AGCTUN", Alphabet::Dna),
        vec![1.0, 1.0, -1.0, -1.0, -1.0, 0.0]
    );
    assert_eq!(
        residue_signal(b"AIRX-", Alphabet::Protein),
        vec![1.8, 4.5, -4.5, 0.0, 0.0]
    );
}

#[test]
fn fft_diagonal_finds_the_shift() {
    let mut next = lcg(3);
    let a = random_seq(PROT, 200, &mut next);
    // b[i] = a[i + 30]: the matching cells lie on diagonal j - i = -30.
    let b = a[30..130].to_vec();
    let d = fft_diagonal(
        &residue_signal(&a, Alphabet::Protein),
        &residue_signal(&b, Alphabet::Protein),
    );
    assert_eq!(d, -30);
    // a[i] = b[i + 25]: diagonal +25.
    let d = fft_diagonal(
        &residue_signal(&b[25..], Alphabet::Protein),
        &residue_signal(&b, Alphabet::Protein),
    );
    assert_eq!(d, 25);
}

#[test]
fn band_is_widened_to_connect_the_corners() {
    assert_eq!(FFT_HALF_WIDTH, 50);
    // Half-width max(50, max(m, n) / 4) (upstream's MSA call site),
    // capped at max(m, n).
    assert_eq!(fft_half_width(200, 200), 50);
    assert_eq!(fft_half_width(203, 10), 50);
    assert_eq!(fft_half_width(204, 10), 51);
    assert_eq!(fft_half_width(100, 400), 100);
    assert_eq!(fft_half_width(10, 10), 10);
    assert_eq!(fft_half_width(0, 0), 0);
    // Square, centred: no widening.
    assert_eq!(fft_band(200, 200, 0), (-50, 50, false));
    assert_eq!(fft_band(400, 400, 0), (-100, 100, false));
    // Diagonal clamped to [-(m-1), n-1] and half-width capped at max(m, n),
    // as upstream does.
    assert_eq!(fft_band(10, 10, 99), (-1, 19, false));
    // 300 x 30 (half-width 75): the end corner is on diagonal -270, far
    // outside -85..65.
    assert_eq!(fft_band(300, 30, -10), (-270, 65, true));
    // 20 x 400 (half-width 100): diagonal 380 at the end; offset 300
    // leaves (0,0) out.
    assert_eq!(fft_band(20, 400, 300), (0, 400, true));
}

#[test]
fn fft_builder_on_a_pair_whose_band_must_be_widened() {
    let mut next = lcg(5);
    let long = random_seq(PROT, 320, &mut next);
    let short = long[140..170].to_vec();
    let seqs = vec![rec("long", &long), rec("short", &short)];
    let m = blosum();
    let (lo, hi, widened) = fft_band(long.len(), short.len(), 0);
    assert!(widened && lo <= short.len() as i64 - long.len() as i64 && hi >= 0);
    let (out, steps) = run(Builder::FftBanded, &seqs, &m, gaps(), true);
    check_msa(&out, &seqs);
    assert_eq!(steps.len(), 1);
    assert_eq!(out.len(), long.len());
}

// ---------- banded engine ----------

/// A store that records which tiles were written and read.
#[derive(Default)]
struct Spy {
    inner: MemStore,
    puts: Mutex<Vec<(usize, usize)>>,
    reads: Mutex<Vec<(usize, usize)>>,
}

impl CheckpointStore for Spy {
    fn put(&self, t: TileCoords, r: &TileResult) -> Result<()> {
        self.puts.lock().unwrap().push((t.ti, t.tj));
        self.inner.put(t, r)
    }
    fn bottom(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.reads.lock().unwrap().push((ti, tj));
        self.inner.bottom(ti, tj)
    }
    fn right(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.reads.lock().unwrap().push((ti, tj));
        self.inner.right(ti, tj)
    }
    fn lod(&self, ti: usize, tj: usize) -> Result<Vec<i32>> {
        self.inner.lod(ti, tj)
    }
    fn best(&self, ti: usize, tj: usize) -> Result<(i32, usize, usize)> {
        self.inner.best(ti, tj)
    }
}

/// Every DP cell the path visits, `(0, 0)` excluded.
fn path_cells(p: &Path) -> Vec<(usize, usize)> {
    let (mut i, mut j) = p.start;
    let mut out = Vec::new();
    for op in &p.ops {
        match op {
            Op::Diag => {
                i += 1;
                j += 1
            }
            Op::Up => i += 1,
            Op::Left => j += 1,
        }
        out.push((i, j));
    }
    out
}

#[test]
fn banded_run_skips_tiles_and_traceback_never_enters_them() {
    let mut next = lcg(9);
    let a = random_seq(DNA, 700, &mut next);
    let b = mutate(&a[20..], DNA, 6, &mut next);
    let m = dna_matrix();
    let sc = ResidueScorer::new(&a, &b, &m);
    let p = DpProblem {
        mode: Mode::Global,
        gaps: gaps(),
        scorer: &sc,
        kernel: KernelKind::Auto,
    };
    let grid = TileGrid {
        m: a.len(),
        n: b.len(),
        tile: 32,
    };
    let (lo, hi, _) = fft_band(a.len(), b.len(), -20);
    let mask = TileMask::band(grid, lo, hi);
    let skipped: Vec<(usize, usize)> = (0..grid.tiles_r())
        .flat_map(|ti| (0..grid.tiles_c()).map(move |tj| (ti, tj)))
        .filter(|&(ti, tj)| !mask.computed(ti, tj))
        .collect();
    // Half-width max(50, 700 / 4) = 175 around -20: the two corners
    // outside the band are skipped.
    assert!(
        skipped.len() > grid.tile_count() / 4,
        "the band skips the off-diagonal corners: {} of {}",
        skipped.len(),
        grid.tile_count()
    );
    assert_eq!(mask.computed_count() + skipped.len(), grid.tile_count());

    let spy = Spy::default();
    let s = run_forward_masked(&p, grid, &spy, &NoProgress, Some(&mask)).unwrap();
    let path = traceback_masked(&p, &s, &spy, Some(&mask)).unwrap();
    let puts = spy.puts.lock().unwrap().clone();
    assert_eq!(puts.len(), mask.computed_count());
    for t in &skipped {
        assert!(!puts.contains(t), "skipped tile {t:?} was stored");
        assert!(
            !spy.reads.lock().unwrap().contains(t),
            "skipped tile {t:?} was read"
        );
    }
    // The traceback stays inside computed tiles.
    for (i, j) in path_cells(&path) {
        if i >= 1 && j >= 1 {
            let (ti, tj) = ((i - 1) / grid.tile, (j - 1) / grid.tile);
            assert!(
                mask.computed(ti, tj),
                "path cell ({i},{j}) is in skipped tile"
            );
        }
    }
    assert_eq!((path.start, path.end), ((0, 0), (a.len(), b.len())));

    // The band holds the optimal path here, so it agrees with the full DP.
    let full = MemStore::new();
    let fs = run_forward(&p, grid, &full, &NoProgress).unwrap();
    let fpath = traceback(&p, &fs, &full).unwrap();
    assert_eq!(s.score, fs.score);
    assert_eq!(path, fpath);
}

#[test]
fn all_tiles_mask_equals_unmasked_run() {
    let mut next = lcg(13);
    let a = random_seq(PROT, 150, &mut next);
    let b = random_seq(PROT, 131, &mut next);
    let m = blosum();
    let sc = ResidueScorer::new(&a, &b, &m);
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal] {
        let p = DpProblem {
            mode,
            gaps: gaps(),
            scorer: &sc,
            kernel: KernelKind::Auto,
        };
        for tile in [7, 32, MSA_TILE] {
            let grid = TileGrid {
                m: a.len(),
                n: b.len(),
                tile,
            };
            let mask = TileMask::all(grid);
            let (s1, s2) = (MemStore::new(), MemStore::new());
            let f1 = run_forward(&p, grid, &s1, &NoProgress).unwrap();
            let f2 = run_forward_masked(&p, grid, &s2, &NoProgress, Some(&mask)).unwrap();
            let f3 = run_forward_masked(&p, grid, &s2, &NoProgress, None).unwrap();
            assert_eq!(f1, f2);
            assert_eq!(f1, f3);
            let t1 = traceback(&p, &f1, &s1).unwrap();
            assert_eq!(t1, traceback_masked(&p, &f2, &s2, Some(&mask)).unwrap());
            assert_eq!(t1, traceback_masked(&p, &f2, &s2, None).unwrap());
        }
    }
}

#[test]
fn mask_of_the_wrong_shape_is_rejected() {
    let a = b"ACGTACGT".to_vec();
    let m = dna_matrix();
    let sc = ResidueScorer::new(&a, &a, &m);
    let p = DpProblem {
        mode: Mode::Global,
        gaps: gaps(),
        scorer: &sc,
        kernel: KernelKind::Auto,
    };
    let grid = TileGrid {
        m: 8,
        n: 8,
        tile: 2,
    };
    let other = TileMask::all(TileGrid {
        m: 8,
        n: 8,
        tile: 4,
    });
    let e = run_forward_masked(&p, grid, &MemStore::new(), &NoProgress, Some(&other));
    assert!(matches!(e, Err(AwError::InvalidInput(_))));
}

#[test]
fn masked_traceback_rejects_masks_that_cut_every_path() {
    let a = b"ACGTACGT".to_vec();
    let m = dna_matrix();
    let sc = ResidueScorer::new(&a, &a, &m);
    let p = DpProblem {
        mode: Mode::Global,
        gaps: gaps(),
        scorer: &sc,
        kernel: KernelKind::Auto,
    };
    let grid = TileGrid {
        m: 8,
        n: 8,
        tile: 4,
    };
    // Band 5..=7 on an 8x8 grid of 4x4 tiles computes only tile (0,1): the
    // end cell (8,8) lies in skipped tile (1,1).
    let mask = TileMask::band(grid, 5, 7);
    assert_eq!(mask.computed_count(), 1);
    assert!(mask.computed(0, 1) && !mask.computed(1, 1));
    let store = MemStore::new();
    let s = run_forward_masked(&p, grid, &store, &NoProgress, Some(&mask)).unwrap();
    assert_eq!(s.score, NEG_INF);
    let e = traceback_masked(&p, &s, &store, Some(&mask));
    assert!(matches!(e, Err(AwError::InvalidInput(_))), "{e:?}");

    // Control: a band holding both corner diagonals traces back fine.
    let mask = TileMask::band(grid, -3, 3);
    assert!(mask.computed(1, 1) && mask.computed(0, 0));
    let s = run_forward_masked(&p, grid, &store, &NoProgress, Some(&mask)).unwrap();
    assert!(s.score > NEG_INF / 2, "the full band connects the corners");
    assert!(traceback_masked(&p, &s, &store, Some(&mask)).is_ok());
}

/// DP cells `(i, j)` visited by the two-row MSA `out` (rows `r0`, `r1`).
fn msa_cells(out: &Msa, r0: usize, r1: usize) -> Vec<(i64, i64)> {
    let (mut i, mut j) = (0i64, 0i64);
    let mut cells = vec![(0, 0)];
    for c in 0..out.len() {
        let (x, y) = (out.rows[r0][c] != b'-', out.rows[r1][c] != b'-');
        if !x && !y {
            continue;
        }
        i += x as i64;
        j += y as i64;
        cells.push((i, j));
    }
    cells
}

#[test]
fn fft_band_sign_is_pinned_at_merge_level() {
    // a = P + C, b = C + Q: the shared block C sits on diagonal -150, and a
    // band of the wrong sign (0..=262 after widening) could not hold it.
    let mut next = lcg(21);
    let (pp, cc, qq) = (
        random_seq(PROT, 150, &mut next),
        random_seq(PROT, 300, &mut next),
        random_seq(PROT, 150, &mut next),
    );
    let a = [pp, cc.clone()].concat();
    let b = [cc, qq].concat();
    let d = fft_diagonal(
        &residue_signal(&a, Alphabet::Protein),
        &residue_signal(&b, Alphabet::Protein),
    );
    assert_eq!(d, -150);
    let (lo, hi, widened) = fft_band(a.len(), b.len(), d);
    // 450 x 450: half-width 112 around -150, widened to hold diagonal 0.
    assert_eq!((lo, hi, widened), (-262, 0, true));

    let seqs = vec![rec("a", &a), rec("b", &b)];
    let m = blosum();
    let (fft, _) = run(Builder::FftBanded, &seqs, &m, gaps(), true);
    let (prog, _) = run(Builder::Progressive, &seqs, &m, gaps(), true);
    check_msa(&fft, &seqs);
    // The banded merge finds the unbanded optimum ...
    assert_eq!(sp_score(&fft, &m, gaps()), sp_score(&prog, &m, gaps()));
    assert_eq!(fft, prog);
    // ... and its path stays inside the band.
    for (i, j) in msa_cells(&fft, 0, 1) {
        assert!(
            (lo..=hi).contains(&(j - i)),
            "path cell ({i},{j}) on diagonal {} outside {lo}..={hi}",
            j - i
        );
    }
}

#[test]
fn every_builder_handles_empty_sequences() {
    let m = blosum();
    let p1 = fixture("prot1");
    let p2 = fixture("prot2");
    for seqs in [
        vec![rec("a", &p1.seq), rec("e", b""), rec("b", &p2.seq)],
        vec![rec("e1", b""), rec("e2", b"")],
        vec![rec("e", b""), rec("a", &p1.seq)],
    ] {
        for b in ALL {
            let (out, steps) = run(b, &seqs, &m, gaps(), true);
            check_msa(&out, &seqs);
            assert_eq!(steps.len(), seqs.len() - 1, "{b:?}");
            let (off, _) = run(b, &seqs, &m, gaps(), false);
            assert_eq!(off, out, "{b:?}");
        }
    }
}

#[test]
fn every_builder_aligns_two_identical_sequences_without_gaps() {
    let m = blosum();
    let p = fixture("prot3");
    let seqs = vec![rec("x", &p.seq), rec("y", &p.seq)];
    for b in ALL {
        let (out, steps) = run(b, &seqs, &m, gaps(), true);
        check_msa(&out, &seqs);
        assert_eq!(steps.len(), 1);
        assert_eq!(out.rows, vec![p.seq.clone(), p.seq.clone()], "{b:?}");
    }
}

// ---------- merge paths and bands (R69) ----------

#[test]
fn merge_steps_keep_their_path_and_band() {
    let mut next = lcg(77);
    let anc = random_seq(PROT, 260, &mut next);
    let seqs: Vec<SeqRecord> = (0..4)
        .map(|k| rec(&format!("s{k}"), &mutate(&anc[k * 5..], PROT, 7, &mut next)))
        .collect();
    let m = blosum();
    for b in ALL {
        for playback in [false, true] {
            let (out, steps) = run(b, &seqs, &m, gaps(), playback);
            assert_eq!(steps.len(), seqs.len() - 1);
            for s in &steps {
                assert_eq!(s.path.start, (0, 0), "{b:?}");
                assert_eq!(s.path.end, (s.left_len, s.right_len), "{b:?}");
                match (b, s.band) {
                    (Builder::FftBanded, Some((lo, hi))) => {
                        let end = s.right_len as i64 - s.left_len as i64;
                        assert!(lo <= 0 && 0 <= hi && lo <= end && end <= hi);
                    }
                    (Builder::FftBanded, None) => panic!("FFT merge without band"),
                    (_, band) => assert_eq!(band, None, "{b:?}"),
                }
            }
            // The last merge's path spans the final MSA's columns.
            assert_eq!(steps.last().unwrap().path.ops.len(), out.len(), "{b:?}");
        }
    }
}

// ---------- stepwise driving (the browser's per-merge tile jobs) ----------

/// Driving the merges one by one through [`StepwiseBuild`] (each merge's
/// DP run by the caller through the tiled engine with the task's scorer,
/// grid and mask) gives exactly [`build`]'s MSA and steps, for every
/// builder.
#[test]
fn stepwise_build_equals_build() {
    use alignwave_core::msa::StepwiseBuild;
    let seqs = prot_set();
    let (m, g) = (blosum(), gaps());
    let t = tree_for(&seqs, &m, g);
    let dp = MsaDp::default();
    for b in ALL {
        let want = build(b, &seqs, &t, &m, g, dp, &mem_factory(), false, &NoProgress).unwrap();
        let mut sb = StepwiseBuild::new(b, &seqs, &t, &m, g, dp, &NoProgress).unwrap();
        assert_eq!(sb.merges(), seqs.len() - 1);
        let mut k = 0;
        while let Some(task) = sb.next_task().unwrap() {
            assert_eq!(task.index, k);
            assert_eq!(task.run_id, format!("{}-m{k}", b.name()));
            // A second request before completing is refused.
            assert!(sb.next_task().is_err());
            let scorer = task.scorer(&m, g).unwrap();
            let p = DpProblem {
                mode: Mode::Global,
                gaps: g,
                scorer: &scorer,
                kernel: dp.kernel,
            };
            let store = MemStore::new();
            let mask = task.mask(dp.tile);
            let s = run_forward_masked(&p, task.grid(dp.tile), &store, &NoProgress, mask.as_ref())
                .unwrap();
            let path = traceback_masked(&p, &s, &store, mask.as_ref()).unwrap();
            sb.complete(task, path, s.score).unwrap();
            k += 1;
        }
        assert_eq!(k, seqs.len() - 1);
        assert_eq!(sb.finish().unwrap(), want, "{b:?}");
    }
}

/// A path that does not fit the task's profiles is refused.
#[test]
fn stepwise_build_rejects_a_foreign_path() {
    use alignwave_core::msa::StepwiseBuild;
    let seqs = prot_set();
    let (m, g) = (blosum(), gaps());
    let t = tree_for(&seqs, &m, g);
    let mut sb = StepwiseBuild::new(
        Builder::Progressive,
        &seqs,
        &t,
        &m,
        g,
        MsaDp::default(),
        &NoProgress,
    )
    .unwrap();
    let task = sb.next_task().unwrap().unwrap();
    let bad = Path {
        start: (0, 0),
        end: (1, 1),
        ops: vec![Op::Diag],
    };
    assert!(matches!(
        sb.complete(task, bad, 0),
        Err(AwError::InvalidInput(_))
    ));
    // finish before every merge is done is refused too.
    assert!(sb.finish().is_err());
}

#[test]
fn stepwise_build_cancel_gives_the_same_task_back() {
    use alignwave_core::msa::StepwiseBuild;
    let seqs = prot_set();
    let (m, g) = (blosum(), gaps());
    let t = tree_for(&seqs, &m, g);
    let mut sb = StepwiseBuild::new(
        Builder::Library,
        &seqs,
        &t,
        &m,
        g,
        MsaDp::default(),
        &NoProgress,
    )
    .unwrap();
    let task = sb.next_task().unwrap().unwrap();
    let bad = Path {
        start: (0, 0),
        end: (1, 1),
        ops: vec![Op::Diag],
    };
    assert!(task.check_path(&bad).is_err());
    let (idx, a, b, bonus) = (
        task.index,
        task.a.rows.clone(),
        task.b.rows.clone(),
        task.bonus.clone(),
    );
    sb.cancel(task).unwrap();
    let again = sb.next_task().unwrap().unwrap();
    assert_eq!(
        (again.index, &again.a.rows, &again.b.rows, &again.bonus),
        (idx, &a, &b, &bonus)
    );
    // Not the pending task: refused.
    let mut other = StepwiseBuild::new(
        Builder::Library,
        &seqs,
        &t,
        &m,
        g,
        MsaDp::default(),
        &NoProgress,
    )
    .unwrap();
    assert!(other.cancel(again).is_err());
}
