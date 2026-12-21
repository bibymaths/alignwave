//! Post-alignment analyses: blocks, substitution counts, residue support,
//! method comparison.

use std::path::PathBuf;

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

fn blosum() -> SubstMatrix {
    SubstMatrix::builtin("BLOSUM62").unwrap()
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
    let rows = residue_support(&r, &blosum(), 9, 5);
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
    let rows = residue_support(&r, &blosum(), 9, 2);
    assert!(rows.iter().all(|x| x.gap_distance == usize::MAX));
    assert!(rows.iter().all(|x| x.gap_proximity == 0));
    assert!(rows.iter().all(|x| x.in_strong_block));
}

#[test]
fn dp_score_is_running_affine_score() {
    // A4 C9 D6, then a two-residue gap (-5, -1), then E5.
    let r = hand(Mode::Global, "ACDXXE", "ACD--E", (0, 0));
    let rows = residue_support(&r, &blosum(), 6, 5);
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
    let rows = residue_support(&r, &blosum(), 4, 5);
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
    assert!(residue_support(&res, &blosum(), 4, 5)
        .iter()
        .all(|x| x.dp_score.is_nan()));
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
    let rows = residue_support(&r, &blosum(), 17, 5);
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
            let rows = residue_support(&r, &opts.matrix, a.seq.len(), 5);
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
    for r in &results {
        let _ = conserved_blocks(r, 5, 0.8);
        let _ = substitution_counts(r);
        let _ = residue_support(r, &blosum(), a.seq.len(), 5);
    }
}

/// R28: Diag columns strictly between the residue and the nearest gap column.
#[test]
fn gap_distance_counts_diag_columns_between() {
    let r = hand(Mode::Global, "ACDEFGHIK", "ACD--GHIK", (0, 0));
    let d: Vec<usize> = residue_support(&r, &blosum(), 9, 5)
        .iter()
        .map(|x| x.gap_distance)
        .collect();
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
    let rows = residue_support(&r, &blosum(), 10, 5);
    assert!(rows.iter().all(|x| x.in_strong_block));
    // 6/10 identity and 6/10 similarity: neither class
    let r = hand(Mode::Global, "AAAAAAAAAA", "AAAAAAWWWW", (0, 0));
    assert!(residue_support(&r, &blosum(), 10, 5)
        .iter()
        .all(|x| !x.in_strong_block));
}
