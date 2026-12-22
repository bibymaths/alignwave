//! Post-alignment analyses: blocks, substitution counts, residue support,
//! method comparison.

use std::path::PathBuf;

use alignwave_core::analysis::{residue_support_traced, SupportTrace};
use alignwave_core::dp::reference;
use alignwave_core::*;

// ---------- helpers ----------

/// A result built from gapped rows: '-' in b is Up, '-' in a is Left.
fn hand(mode: Mode, a: &str, b: &str, start: (usize, usize)) -> PairwiseResult {
    assert_eq!(a.len(), b.len());
    let ops: Vec<Op> = a
        .bytes()
        .zip(b.bytes())
        .map(|(x, y)| match (x, y) {
            (b'-', _) => Op::Left,
            (_, b'-') => Op::Up,
            _ => Op::Diag,
        })
        .collect();
    let da = a.bytes().filter(|&c| c != b'-').count();
    let db = b.bytes().filter(|&c| c != b'-').count();
    PairwiseResult {
        mode,
        score: 0.0,
        path: Path {
            start,
            end: (start.0 + da, start.1 + db),
            ops,
        },
        aligned_a: a.bytes().collect(),
        aligned_b: b.bytes().collect(),
        stats: AlignStats {
            length: a.len(),
            identities: 0,
            similarities: 0,
            gaps: 0,
            gap_opens: 0,
            identity_pct: 0.0,
            similarity_pct: 0.0,
        },
        hits: vec![],
        run_id: "hand".into(),
        gaps: GapModel::new(-5.0, -1.0).unwrap(),
        kernel: KernelKind::Scalar,
        warnings: vec![],
        windows: vec![],
    }
}

/// The ungapped sequences of a hand-built Global result (start `(0, 0)`).
fn ungapped(r: &PairwiseResult) -> (Vec<u8>, Vec<u8>) {
    let strip = |x: &[u8]| x.iter().copied().filter(|&c| c != b'-').collect();
    (strip(&r.aligned_a), strip(&r.aligned_b))
}

/// Residue support of a hand-built protein result, exact (re-forward path).
fn hand_support(r: &PairwiseResult, window: usize) -> Vec<SupportRow> {
    let (a, b) = ungapped(r);
    let o = PairwiseOptions::defaults(Alphabet::Protein, r.mode);
    let rep = residue_support(r, &a, &b, &o, None, window).unwrap();
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    rep.rows
}

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data")
        .join(name)
}

fn fixture(name: &str) -> SeqRecord {
    let (mut recs, _) = read_fasta(&data(&format!("{name}.fasta"))).unwrap();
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

fn run(a: &SeqRecord, b: &SeqRecord, opts: &PairwiseOptions) -> PairwiseResult {
    let mut o = opts.clone();
    o.anchoring = AnchorPolicy::Off;
    align(
        a,
        b,
        &o,
        &|_: &str| Ok(Box::new(MemStore::new()) as Box<dyn CheckpointStore>),
        &NoProgress,
    )
    .unwrap()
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
        .map(|_| alpha[next() as usize % alpha.len()])
        .collect()
}

// ---------- hand-built cases ----------

#[test]
fn block_boundaries() {
    // columns 0..7 identical, two gap-b... columns 7,8 are Left, 9.. identical
    let r = hand(
        Mode::Global,
        "ACDEFGH--KLMNPQRSTV",
        "ACDEFGHWWKLMNPQRSTV",
        (0, 0),
    );
    assert_eq!(
        conserved_blocks(&r, 5, 0.8),
        vec![
            Block {
                a_start: 0,
                b_start: 0,
                len: 7,
                identity: 1.0
            },
            Block {
                a_start: 7,
                b_start: 9,
                len: 10,
                identity: 1.0
            },
        ]
    );
}

#[test]
fn block_length_and_identity_filters() {
    // runs: "AAAA" (4, identical), "CCCCCC" vs "CCCCCA" (6, 5/6), then
    // "DDDDD" vs "DDEEE" (5, 2/5).
    let r = hand(
        Mode::Global,
        "AAAA-CCCCCC-DDDDD",
        "AAAAWCCCCCA-DDEEE"[..17].as_ref(),
        (0, 0),
    );
    let got = conserved_blocks(&r, 5, 0.8);
    assert_eq!(got.len(), 1, "{got:?}");
    assert_eq!((got[0].a_start, got[0].b_start, got[0].len), (4, 5, 6));
    assert!((got[0].identity - 5.0 / 6.0).abs() < 1e-12);
    assert_eq!(conserved_blocks(&r, 4, 0.8).len(), 2);
    assert_eq!(conserved_blocks(&r, 4, 0.9).len(), 1);
}

#[test]
fn block_coordinates_follow_path_start() {
    // A local alignment starting at a[3], b[10].
    let r = hand(Mode::Local, "ACDEF-GHIK", "ACDEFWGHIK", (3, 10));
    let blocks = conserved_blocks(&r, 4, 0.8);
    assert_eq!(blocks.len(), 2);
    assert_eq!((blocks[0].a_start, blocks[0].b_start), (3, 10));
    // after five Diag columns and one Left column: a at 3+5, b at 10+6
    assert_eq!((blocks[1].a_start, blocks[1].b_start), (8, 16));
}

#[test]
fn substitution_counts_diag_only_sorted() {
    // A/A, C/G, A/A, -/W (gap), G/G, T/- (gap)
    let r = hand(Mode::Global, "ACA-GT", "AGAWG-", (0, 0));
    assert_eq!(
        substitution_counts(&r),
        vec![(b'A', b'A', 2), (b'C', b'G', 1), (b'G', b'G', 1)]
    );
}

#[test]
fn gap_distance_zero_at_gap_adjacent_residue() {
    // a residues 3 and 4 sit against gaps in b; residues 2 and 5 are next to them.
    let r = hand(Mode::Global, "ACDEFGHIK", "ACD--GHIK", (0, 0));
    let rows = hand_support(&r, 5);
    assert_eq!(rows.len(), 9);
    assert_eq!(rows[3].gap_distance, 0);
    assert_eq!(rows[4].gap_distance, 0);
    assert_eq!(rows[2].gap_distance, 0);
    assert_eq!(rows[5].gap_distance, 0);
    assert_eq!(rows[0].gap_distance, 2);
    // Python's count of gap columns within +-5 columns
    assert_eq!(rows[0].gap_proximity, 2);
    assert!(rows[3].dp_score.is_nan());
    assert!(!rows[2].dp_score.is_nan());
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row.a_pos, i);
    }
}

#[test]
fn no_gap_means_max_distance_and_strong_block() {
    let r = hand(Mode::Global, "ACDEFGHIK", "ACDEFGHIK", (0, 0));
    let rows = hand_support(&r, 2);
    assert!(rows.iter().all(|x| x.gap_distance == usize::MAX));
    assert!(rows.iter().all(|x| x.gap_proximity == 0));
    assert!(rows.iter().all(|x| x.in_strong_block));
}

#[test]
fn dp_score_is_running_affine_score() {
    // A4 C9 D6, then a two-residue gap (-5, -1), then E5.
    let r = hand(Mode::Global, "ACDXXE", "ACD--E", (0, 0));
    let rows = hand_support(&r, 5);
    assert_eq!(rows[0].dp_score, 4.0);
    assert_eq!(rows[1].dp_score, 13.0);
    assert_eq!(rows[2].dp_score, 19.0);
    assert!(rows[3].dp_score.is_nan() && rows[4].dp_score.is_nan());
    assert_eq!(rows[5].dp_score, 19.0 - 5.0 - 1.0 + 5.0);
    assert!(rows[5].local_support >= rows[5].dp_score);
}

// ---------- degenerate and real inputs ----------

#[test]
fn empty_local_path_gives_nan_rows_and_no_blocks() {
    let mut r = hand(Mode::Local, "", "", (0, 0));
    r.path.ops.clear();
    let o = PairwiseOptions::defaults(Alphabet::Protein, Mode::Local);
    let rep = residue_support(&r, b"WWWW", b"CCCC", &o, None, 5).unwrap();
    assert!(rep.warnings.is_empty());
    let rows = rep.rows;
    assert_eq!(rows.len(), 4);
    for row in &rows {
        assert!(row.dp_score.is_nan() && row.local_support.is_nan());
        assert!(!row.in_strong_block);
        assert_eq!(row.gap_distance, usize::MAX);
    }
    assert!(conserved_blocks(&r, 5, 0.8).is_empty());
    assert!(substitution_counts(&r).is_empty());
    // and the same through align() when nothing scores above zero
    let res = run(
        &rec("a", b"WWWW"),
        &rec("b", b"CCCC"),
        &PairwiseOptions::defaults(Alphabet::Protein, Mode::Local),
    );
    assert_eq!(res.score, 0.0);
    assert!(conserved_blocks(&res, 5, 0.8).is_empty());
    assert!(substitution_counts(&res).is_empty());
    let o = PairwiseOptions::defaults(Alphabet::Protein, Mode::Local);
    let rows = residue_support(&res, b"WWWW", b"CCCC", &o, None, 5)
        .unwrap()
        .rows;
    assert_eq!(rows.len(), 4);
    assert!(rows
        .iter()
        .all(|x| x.dp_score.is_nan() && x.local_support.is_nan()));
}

#[test]
fn identical_sequences_one_full_block() {
    let s = rec("s", b"MKVLAAGIVGLLLAQPS");
    let r = run(
        &s,
        &s,
        &PairwiseOptions::defaults(Alphabet::Protein, Mode::Global),
    );
    assert_eq!(
        conserved_blocks(&r, 5, 0.8),
        vec![Block {
            a_start: 0,
            b_start: 0,
            len: 17,
            identity: 1.0
        }]
    );
    assert_eq!(
        substitution_counts(&r).iter().map(|x| x.2).sum::<usize>(),
        17
    );
    let o = PairwiseOptions::defaults(Alphabet::Protein, Mode::Global);
    let rows = residue_support(&r, &s.seq, &s.seq, &o, None, 5)
        .unwrap()
        .rows;
    assert!(rows.iter().all(|x| x.in_strong_block));
    assert_eq!(rows[16].dp_score, r.score);
}

/// R27: dp_score at Diag residues equals the reference H / 4.
#[test]
fn dp_score_equals_reference_h() {
    let dna = b"ACGT";
    let aa = b"ARNDCQEGHILKMFPSTWYV";
    let mut next = lcg(42);
    for case in 0..60 {
        let (alpha, letters) = if case % 2 == 0 {
            (Alphabet::Dna, &dna[..])
        } else {
            (Alphabet::Protein, &aa[..])
        };
        let (m, n) = (4 + next() as usize % 25, 4 + next() as usize % 25);
        let a = rec("a", &random_seq(letters, m, &mut next));
        let b = rec("b", &random_seq(letters, n, &mut next));
        for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs] {
            let opts = PairwiseOptions::defaults(alpha, mode);
            let r = run(&a, &b, &opts);
            let rows = residue_support(&r, &a.seq, &b.seq, &opts, None, 5)
                .unwrap()
                .rows;
            assert_eq!(rows.len(), a.seq.len());
            let (h, _, _) = if mode == Mode::Lcs {
                reference::full_matrices(mode, r.gaps, &LcsScorer::new(&a.seq, &b.seq))
            } else {
                reference::full_matrices(
                    mode,
                    r.gaps,
                    &ResidueScorer::new(&a.seq, &b.seq, &opts.matrix),
                )
            };
            let w = b.seq.len() + 1;
            let (mut i, mut j) = r.path.start;
            let mut diag = std::collections::HashSet::new();
            for &op in &r.path.ops {
                match op {
                    Op::Diag => {
                        let want = h[(i + 1) * w + j + 1] as f64 / 4.0;
                        assert_eq!(rows[i].dp_score, want, "case {case} {mode:?} a[{i}]");
                        diag.insert(i);
                        i += 1;
                        j += 1;
                    }
                    Op::Up => i += 1,
                    Op::Left => j += 1,
                }
            }
            for row in &rows {
                if !diag.contains(&row.a_pos) {
                    assert!(row.dp_score.is_nan(), "case {case} {mode:?} {}", row.a_pos);
                }
            }
        }
    }
}

#[test]
fn compare_methods_all_modes_on_fixtures() {
    let a = fixture("prot1");
    let b = fixture("prot2");
    let results: Vec<PairwiseResult> = [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs]
        .into_iter()
        .map(|mode| run(&a, &b, &PairwiseOptions::defaults(Alphabet::Protein, mode)))
        .collect();
    let rows = compare_methods(&results);
    let names: Vec<&str> = rows.iter().map(|r| r.0.as_str()).collect();
    assert_eq!(names, ["global", "local", "semiglobal", "lcs"]);
    for (row, r) in rows.iter().zip(&results) {
        assert_eq!(row.1, r.stats);
        assert_eq!(row.2, r.score);
    }
    let rev: Vec<PairwiseResult> = results.iter().rev().cloned().collect();
    let names: Vec<String> = compare_methods(&rev).into_iter().map(|r| r.0).collect();
    assert_eq!(names, ["lcs", "semiglobal", "local", "global"]);
    // The report's rows order the modes as expected: local and semiglobal
    // free some end gaps, so they score at least global; the LCS length is
    // at least global's identities and at most the shorter sequence.
    let score = |n: &str| rows.iter().find(|r| r.0 == n).unwrap().2;
    assert!(score("local") >= score("global"), "{rows:?}");
    assert!(score("semiglobal") >= score("global"), "{rows:?}");
    assert!(score("local") >= score("semiglobal"), "{rows:?}");
    let lcs = score("lcs");
    assert_eq!(
        lcs, rows[3].1.identities as f64,
        "LCS score is its match count"
    );
    assert!(lcs >= rows[0].1.identities as f64, "{rows:?}");
    assert!(lcs <= a.seq.len().min(b.seq.len()) as f64, "{rows:?}");
    for (name, st, _) in &rows {
        assert!(st.identities <= st.similarities, "{name}: {st:?}");
        assert_eq!(
            st.identity_pct,
            100.0 * st.identities as f64 / st.length as f64,
            "{name}"
        );
    }
    for r in &results {
        let diag = r.path.ops.iter().filter(|o| **o == Op::Diag).count();
        let subs = substitution_counts(r);
        assert_eq!(
            subs.iter().map(|s| s.2).sum::<usize>(),
            diag,
            "{:?}",
            r.mode
        );
        let same: usize = subs.iter().filter(|s| s.0 == s.1).map(|s| s.2).sum();
        assert_eq!(same, r.stats.identities, "{:?}", r.mode);
        for blk in conserved_blocks(r, 5, 0.8) {
            assert!(blk.len >= 5 && blk.identity >= 0.8, "{blk:?}");
            assert!(blk.a_start + blk.len <= a.seq.len() && blk.b_start + blk.len <= b.seq.len());
            let same = (0..blk.len)
                .filter(|k| a.seq[blk.a_start + k] == b.seq[blk.b_start + k])
                .count();
            assert_eq!(same as f64 / blk.len as f64, blk.identity, "{blk:?}");
        }
        let o = PairwiseOptions::defaults(Alphabet::Protein, r.mode);
        let rep = residue_support(r, &a.seq, &b.seq, &o, None, 5).unwrap();
        assert_eq!(rep.rows.len(), a.seq.len());
    }
}

/// R28: Diag columns strictly between the residue and the nearest gap column.
#[test]
fn gap_distance_counts_diag_columns_between() {
    let r = hand(Mode::Global, "ACDEFGHIK", "ACD--GHIK", (0, 0));
    let d: Vec<usize> = hand_support(&r, 5).iter().map(|x| x.gap_distance).collect();
    // in a gap, adjacent, one column between, two columns between
    assert_eq!((d[3], d[2], d[1], d[0]), (0, 0, 1, 2));
    assert_eq!(d[5..], [0, 1, 2, 3]);
}

/// R29: strong blocks use Python's thresholds (identity 0.7), conserved
/// blocks the plan's 0.8.
#[test]
fn strong_block_uses_python_thresholds() {
    // 10 columns, 7 identical (0.7), 3 A/W mismatches (BLOSUM62 -3).
    let r = hand(Mode::Global, "AAAAAAAAAA", "AAAAAAAWWW", (0, 0));
    assert!(conserved_blocks(&r, 5, 0.8).is_empty());
    assert_eq!(conserved_blocks(&r, 5, 0.7).len(), 1);
    let rows = hand_support(&r, 5);
    assert!(rows.iter().all(|x| x.in_strong_block));
    // 6/10 identity and 6/10 similarity: neither class
    let r = hand(Mode::Global, "AAAAAAAAAA", "AAAAAAWWWW", (0, 0));
    assert!(hand_support(&r, 5).iter().all(|x| !x.in_strong_block));
}

// ---------- exact local_support ----------

/// A checkpoint store shared between the run and `residue_support`.
#[derive(Default)]
struct Counting {
    inner: MemStore,
}

impl CheckpointStore for Counting {
    fn put(&self, t: TileCoords, r: &TileResult) -> Result<()> {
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

/// `Box<dyn CheckpointStore>` handle on a shared [`Counting`].
struct Handle(std::sync::Arc<Counting>);

impl CheckpointStore for Handle {
    fn put(&self, t: TileCoords, r: &TileResult) -> Result<()> {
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

/// Align keeping the run's store.
fn run_keep(
    a: &SeqRecord,
    b: &SeqRecord,
    o: &PairwiseOptions,
) -> (PairwiseResult, std::sync::Arc<Counting>) {
    let shared = std::sync::Arc::new(Counting::default());
    let s2 = shared.clone();
    let store_for = move |_: &str| Ok(Box::new(Handle(s2.clone())) as Box<dyn CheckpointStore>);
    let r = align(a, b, o, &store_for, &NoProgress).unwrap();
    (r, shared)
}

/// The full unanchored H layer of `r`'s mode, `(m + 1) x (n + 1)`.
fn full_h(r: &PairwiseResult, a: &[u8], b: &[u8], o: &PairwiseOptions) -> Vec<i32> {
    if r.mode == Mode::Lcs {
        reference::full_matrices(r.mode, r.gaps, &LcsScorer::new(a, b)).0
    } else {
        reference::full_matrices(r.mode, r.gaps, &ResidueScorer::new(a, b, &o.matrix)).0
    }
}

/// Python's local_support, brute force over the full H: for a residue in a
/// Diag column the `(2w+1)^2` window around its cell, for one in an Up
/// column rows `i - w ..= i + w` and every column; clipped to the matrix.
/// `NaN` for residues no column contains.
fn brute_local_support(
    r: &PairwiseResult,
    a_len: usize,
    n: usize,
    h: &[i32],
    w: usize,
) -> Vec<f64> {
    let m = a_len;
    let width = n + 1;
    let mut out = vec![f64::NAN; a_len];
    let (mut ai, mut bj) = r.path.start;
    for &op in &r.path.ops {
        match op {
            Op::Left => bj += 1,
            Op::Diag | Op::Up => {
                let ri = ai + 1;
                let (clo, chi) = if op == Op::Diag {
                    let cj = bj + 1;
                    (cj.saturating_sub(w), (cj + w).min(n))
                } else {
                    (0, n)
                };
                let mut best = i32::MIN;
                for i in ri.saturating_sub(w)..=(ri + w).min(m) {
                    for j in clo..=chi {
                        best = best.max(h[i * width + j]);
                    }
                }
                out[ai] = best as f64 / 4.0;
                ai += 1;
                if op == Op::Diag {
                    bj += 1;
                }
            }
        }
    }
    out
}

fn assert_rows_match(rows: &[SupportRow], want: &[f64], what: &str) {
    assert_eq!(rows.len(), want.len(), "{what}");
    for (row, &w) in rows.iter().zip(want) {
        if w.is_nan() {
            assert!(row.local_support.is_nan(), "{what} a[{}]", row.a_pos);
        } else {
            assert_eq!(row.local_support, w, "{what} a[{}]", row.a_pos);
        }
    }
}

/// Every recomputed tile is recomputed exactly once (tile row 0 included).
fn assert_once_per_tile(tr: &SupportTrace, what: &str) {
    let mut seen = std::collections::HashSet::new();
    for t in &tr.tiles {
        assert!(seen.insert(*t), "{what}: tile {t:?} recomputed twice");
    }
}

/// Random small pairs in every mode, with the run's store (playback on,
/// several tile sizes so windows cross tiles) and with no store (playback
/// off: Hirschberg for Global, a re-run forward pass otherwise).
#[test]
fn local_support_exact_with_and_without_store() {
    let dna = b"ACGT";
    let aa = b"ARNDCQEGHILKMFPSTWYV";
    let mut next = lcg(7);
    for case in 0..40 {
        let (alpha, letters) = if case % 2 == 0 {
            (Alphabet::Dna, &dna[..])
        } else {
            (Alphabet::Protein, &aa[..])
        };
        let (m, n) = (3 + next() as usize % 30, 3 + next() as usize % 30);
        let a = rec("a", &random_seq(letters, m, &mut next));
        let b = rec("b", &random_seq(letters, n, &mut next));
        let w = [0, 1, 2, 5][case % 4];
        let tile = [1, 3, 7, 256][(case / 4) % 4];
        for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs] {
            let mut o = PairwiseOptions::defaults(alpha, mode);
            o.anchoring = AnchorPolicy::Off;
            o.tile = tile;
            let what = format!("case {case} {mode:?} tile {tile} w {w}");

            o.playback = true;
            let (r, store) = run_keep(&a, &b, &o);
            let want = brute_local_support(&r, m, n, &full_h(&r, &a.seq, &b.seq, &o), w);
            let (rep, tr) =
                residue_support_traced(&r, &a.seq, &b.seq, &o, Some(&*store), w).unwrap();
            assert!(rep.warnings.is_empty(), "{what}: {:?}", rep.warnings);
            assert_rows_match(&rep.rows, &want, &format!("{what} store"));
            assert!(
                tr.used_store || r.path.ops.is_empty(),
                "{what}: store not used"
            );
            assert_once_per_tile(&tr, &what);
            let plain = residue_support(&r, &a.seq, &b.seq, &o, Some(&*store), w).unwrap();
            assert_rows_match(&plain.rows, &want, &format!("{what} untraced"));

            o.playback = false;
            let r2 = run(&a, &b, &o);
            assert_eq!((r2.score, &r2.path), (r.score, &r.path), "{what}");
            let (rep, tr) = residue_support_traced(&r2, &a.seq, &b.seq, &o, None, w).unwrap();
            assert!(rep.warnings.is_empty(), "{what}");
            assert_rows_match(&rep.rows, &want, &format!("{what} no store"));
            assert!(!tr.used_store, "{what}");
            assert_once_per_tile(&tr, &what);
        }
    }
}

/// A shared core with flanks, so Force anchoring succeeds.
fn planted(seed: u64, core: usize, flanks: [usize; 4]) -> (SeqRecord, SeqRecord) {
    let mut next = lcg(seed);
    let c = random_seq(b"ACGT", core, &mut next);
    let mut a = random_seq(b"ACGT", flanks[0], &mut next);
    a.extend_from_slice(&c);
    a.extend(random_seq(b"ACGT", flanks[1], &mut next));
    let mut b = random_seq(b"ACGT", flanks[2], &mut next);
    b.extend_from_slice(&c[..core / 2]);
    b.extend(random_seq(b"ACGT", 30, &mut next));
    b.extend_from_slice(&c[core / 2..]);
    b.extend(random_seq(b"ACGT", flanks[3], &mut next));
    (rec("pa", &a), rec("pb", &b))
}

/// Anchored results: the reference is the full unanchored DP of the mode,
/// the matrix Python would have had. A store passed for an anchored result
/// (here a window's) is ignored.
#[test]
fn local_support_exact_for_anchored_results() {
    let (a, b) = planted(5, 300, [40, 60, 80, 20]);
    for mode in [Mode::Global, Mode::Local, Mode::Lcs] {
        for playback in [true, false] {
            let mut o = PairwiseOptions::defaults(Alphabet::Dna, mode);
            o.anchoring = AnchorPolicy::Force;
            o.playback = playback;
            o.tile = 32;
            let (r, store) = run_keep(&a, &b, &o);
            assert!(
                r.warnings.iter().any(|w| w.code == "anchored_alignment"),
                "{mode:?}: {:?}",
                r.warnings
            );
            let h = full_h(&r, &a.seq, &b.seq, &o);
            for w in [0, 3, 5] {
                let want = brute_local_support(&r, a.seq.len(), b.seq.len(), &h, w);
                let what = format!("{mode:?} playback {playback} w {w}");
                let rep = residue_support(&r, &a.seq, &b.seq, &o, None, w).unwrap();
                assert!(rep.warnings.is_empty(), "{what}");
                assert_rows_match(&rep.rows, &want, &what);
                if playback {
                    let (rep, tr) =
                        residue_support_traced(&r, &a.seq, &b.seq, &o, Some(&*store), w).unwrap();
                    assert_rows_match(&rep.rows, &want, &format!("{what} window store"));
                    assert!(!tr.used_store, "{what}: window store used");
                    // Anchored is also recognised by its windows alone.
                    let mut bare = r.clone();
                    bare.warnings.retain(|x| x.code != "anchored_alignment");
                    assert!(!bare.windows.is_empty());
                    let (rep, tr) =
                        residue_support_traced(&bare, &a.seq, &b.seq, &o, Some(&*store), w)
                            .unwrap();
                    assert_rows_match(&rep.rows, &want, &format!("{what} windows only"));
                    assert!(!tr.used_store, "{what}: window store used (no warning)");
                }
            }
        }
    }
}

/// Max of the running path score over the path cells in each residue's
/// window: the lower bound used above the cell limit.
fn path_cell_bound(r: &PairwiseResult, a_len: usize, m: &SubstMatrix, w: usize) -> Vec<f64> {
    let mut cells = vec![(r.path.start.0, r.path.start.1, 0i64)];
    let (mut i, mut j, mut s) = (r.path.start.0, r.path.start.1, 0i64);
    let mut prev = None;
    for &op in &r.path.ops {
        match op {
            Op::Diag => {
                s += if r.mode == Mode::Lcs {
                    4 * (r.aligned_a[cells.len() - 1] == r.aligned_b[cells.len() - 1]) as i64
                } else {
                    m.score(r.aligned_a[cells.len() - 1], r.aligned_b[cells.len() - 1]) as i64
                };
                i += 1;
                j += 1;
            }
            Op::Up | Op::Left => {
                s += if prev == Some(op) {
                    r.gaps.extend
                } else {
                    r.gaps.open
                } as i64;
                if op == Op::Up {
                    i += 1;
                } else {
                    j += 1;
                }
            }
        }
        prev = Some(op);
        cells.push((i, j, s));
    }
    let mut out = vec![f64::NAN; a_len];
    for (k, &op) in r.path.ops.iter().enumerate() {
        if op == Op::Left {
            continue;
        }
        let (ri, cj, _) = cells[k + 1];
        let best = cells
            .iter()
            .filter(|c| c.0 + w >= ri && c.0 <= ri + w)
            .filter(|c| op == Op::Up || (c.1 + w >= cj && c.1 <= cj + w))
            .map(|c| c.2)
            .max()
            .unwrap();
        out[ri - 1] = best as f64 / 4.0;
    }
    out
}

/// Above the cell limit nothing is recomputed: local_support is the path-cell
/// lower bound and the report carries `"local_support_approx"`. At the
/// limit it is still exact.
#[test]
fn local_support_approx_above_cell_limit() {
    let mut next = lcg(9);
    let a = rec("a", &random_seq(b"ARNDCQEGHILKMFPSTWYV", 40, &mut next));
    let b = rec("b", &random_seq(b"ARNDCQEGHILKMFPSTWYV", 35, &mut next));
    let cells = 40u128 * 35;
    let mut strictly_below = 0;
    assert_eq!(
        alignwave_core::analysis::LOCAL_SUPPORT_EXACT_CELLS,
        1_000_000_000
    );
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs] {
        let o = PairwiseOptions::defaults(Alphabet::Protein, mode);
        let r = run(&a, &b, &o);
        let exact = residue_support(&r, &a.seq, &b.seq, &o, None, 3).unwrap();
        let at = alignwave_core::analysis::residue_support_with_limit(
            &r, &a.seq, &b.seq, &o, None, 3, cells,
        )
        .unwrap();
        assert!(at.warnings.is_empty(), "{mode:?}");
        let want = brute_local_support(&r, 40, 35, &full_h(&r, &a.seq, &b.seq, &o), 3);
        assert_rows_match(&at.rows, &want, &format!("{mode:?} at the limit"));
        assert_rows_match(&exact.rows, &want, &format!("{mode:?} default limit"));

        let over = alignwave_core::analysis::residue_support_with_limit(
            &r,
            &a.seq,
            &b.seq,
            &o,
            None,
            3,
            cells - 1,
        )
        .unwrap();
        assert_eq!(over.warnings.len(), 1, "{mode:?}");
        let wn = &over.warnings[0];
        assert_eq!(wn.code, "local_support_approx");
        assert!(wn.message.contains("1400"), "{}", wn.message);
        assert!(wn.message.contains("1399"), "{}", wn.message);
        assert!(wn.message.contains("lower bound"), "{}", wn.message);
        let bound = path_cell_bound(&r, 40, &o.matrix, 3);
        assert_rows_match(&over.rows, &bound, &format!("{mode:?} lower bound"));
        for (lo, ex) in over.rows.iter().zip(&exact.rows) {
            assert!(
                lo.local_support.is_nan() && ex.local_support.is_nan()
                    || lo.local_support <= ex.local_support,
                "{mode:?} a[{}]",
                lo.a_pos
            );
            assert_eq!(lo.dp_score.to_bits(), ex.dp_score.to_bits());
            assert_eq!(lo.gap_distance, ex.gap_distance);
            strictly_below += usize::from(lo.local_support < ex.local_support);
        }
    }
    // Off-path cells do matter: the bound is strictly below the exact value
    // somewhere, so the exact path is not the bound in disguise.
    assert!(strictly_below > 0);
}

#[test]
fn residue_support_rejects_mismatched_sequences() {
    let r = hand(Mode::Global, "ACDEF", "ACDEF", (0, 0));
    let o = PairwiseOptions::defaults(Alphabet::Protein, Mode::Global);
    let e = residue_support(&r, b"ACD", b"ACDEF", &o, None, 2).unwrap_err();
    assert!(matches!(e, AwError::InvalidInput(_)), "{e}");
}

/// A store from a run with another tile size does not match the grid: it is
/// not used, the forward pass is re-run and the values stay exact.
#[test]
fn local_support_ignores_store_of_another_grid() {
    let mut next = lcg(13);
    let a = rec("a", &random_seq(b"ARNDCQEGHILKMFPSTWYV", 37, &mut next));
    let b = rec("b", &random_seq(b"ARNDCQEGHILKMFPSTWYV", 29, &mut next));
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs] {
        let mut o = PairwiseOptions::defaults(Alphabet::Protein, mode);
        o.anchoring = AnchorPolicy::Off;
        for (run_tile, asked_tile) in [(5, 8), (8, 5), (16, 3), (4, 256)] {
            o.tile = run_tile;
            let (r, store) = run_keep(&a, &b, &o);
            let want = brute_local_support(&r, 37, 29, &full_h(&r, &a.seq, &b.seq, &o), 2);
            let mut asked = o.clone();
            asked.tile = asked_tile;
            let (rep, tr) =
                residue_support_traced(&r, &a.seq, &b.seq, &asked, Some(&*store), 2).unwrap();
            let what = format!("{mode:?} run tile {run_tile}, asked {asked_tile}");
            assert!(!tr.used_store, "{what}: mismatched store used");
            assert_rows_match(&rep.rows, &want, &what);
            // The matching grid uses the store.
            let (_, tr) = residue_support_traced(&r, &a.seq, &b.seq, &o, Some(&*store), 2).unwrap();
            assert!(
                tr.used_store || r.path.ops.is_empty(),
                "{what}: matching store unused"
            );
        }
    }
}

/// A recorded kernel that cannot run here: without a store the re-run uses
/// the best available kernel (all are bit-exact); with the run's store the
/// recorded kernel is required, so it is an error.
#[test]
fn local_support_kernel_fallback_only_without_store() {
    let Some(missing) = [KernelKind::Avx2, KernelKind::Neon, KernelKind::Simd128]
        .into_iter()
        .find(|k| !k.is_available())
    else {
        return; // every kernel runs here
    };
    let mut next = lcg(17);
    let a = rec("a", &random_seq(b"ACGT", 30, &mut next));
    let b = rec("b", &random_seq(b"ACGT", 26, &mut next));
    let mut o = PairwiseOptions::defaults(Alphabet::Dna, Mode::Local);
    o.anchoring = AnchorPolicy::Off;
    o.tile = 7;
    let (mut r, store) = run_keep(&a, &b, &o);
    let want = brute_local_support(&r, 30, 26, &full_h(&r, &a.seq, &b.seq, &o), 3);
    r.kernel = missing;
    let rep = residue_support(&r, &a.seq, &b.seq, &o, None, 3).unwrap();
    assert_rows_match(&rep.rows, &want, "fallback kernel");
    let e = residue_support(&r, &a.seq, &b.seq, &o, Some(&*store), 3).unwrap_err();
    assert!(matches!(e, AwError::Unsupported(_)), "{e}");
}

/// Ruling R32: a store whose reads fail is an error, not a silent re-run.
#[test]
fn local_support_store_read_errors_propagate() {
    struct Failing;
    impl CheckpointStore for Failing {
        fn put(&self, _: TileCoords, _: &TileResult) -> Result<()> {
            Ok(())
        }
        fn bottom(&self, ti: usize, tj: usize) -> Result<Boundary> {
            Err(AwError::Store(format!(
                "disk gone reading bottom ({ti},{tj})"
            )))
        }
        fn right(&self, ti: usize, tj: usize) -> Result<Boundary> {
            Err(AwError::Store(format!(
                "disk gone reading right ({ti},{tj})"
            )))
        }
        fn lod(&self, _: usize, _: usize) -> Result<Vec<i32>> {
            Err(AwError::Store("disk gone".into()))
        }
        fn best(&self, _: usize, _: usize) -> Result<(i32, usize, usize)> {
            Err(AwError::Store("disk gone".into()))
        }
    }
    let mut next = lcg(19);
    let a = rec("a", &random_seq(b"ACGT", 30, &mut next));
    let b = rec("b", &random_seq(b"ACGT", 25, &mut next));
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs] {
        let mut o = PairwiseOptions::defaults(Alphabet::Dna, mode);
        o.anchoring = AnchorPolicy::Off;
        o.tile = 8;
        let r = run(&a, &b, &o);
        if r.path.ops.is_empty() {
            continue;
        }
        let e = residue_support(&r, &a.seq, &b.seq, &o, Some(&Failing), 2).unwrap_err();
        assert!(
            matches!(&e, AwError::Store(m) if m.contains("disk gone")),
            "{mode:?}: {e}"
        );
        // Without a store the same result is fine.
        assert!(residue_support(&r, &a.seq, &b.seq, &o, None, 2).is_ok());
    }
}
