//! MSA foundations: the Msa type, profiles and the profile cell scorer, the
//! distance matrix, and UPGMA / neighbour-joining guide trees.

use std::collections::BTreeSet;
use std::sync::Mutex;

use alignwave_core::*;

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

fn to_f64(d: &[[f64; 5]]) -> Vec<Vec<f64>> {
    d.iter().map(|r| r.to_vec()).collect()
}

fn invalid_input(e: AwError) -> String {
    match e {
        AwError::InvalidInput(m) => m,
        other => panic!("expected InvalidInput, got {other:?}"),
    }
}

/// Leaf sets below every internal node.
fn leaf_sets(t: &Tree) -> Vec<BTreeSet<usize>> {
    let mut sets: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); t.nodes.len()];
    for (k, n) in t.nodes.iter().enumerate() {
        if let Some(l) = n.leaf {
            sets[k].insert(l);
        }
        if let Some((a, b)) = n.children {
            assert!(a < k && b < k, "children come before parents");
            let mut s = sets[a].clone();
            s.extend(sets[b].iter().copied());
            sets[k] = s;
        }
    }
    sets
}

/// Non-trivial unrooted splits of `t`, each given as the side without leaf 0.
fn splits(t: &Tree, n: usize) -> BTreeSet<BTreeSet<usize>> {
    let all: BTreeSet<usize> = (0..n).collect();
    leaf_sets(t)
        .into_iter()
        .map(|s| {
            if s.contains(&0) {
                all.difference(&s).copied().collect()
            } else {
                s
            }
        })
        .filter(|s: &BTreeSet<usize>| s.len() >= 2 && s.len() <= n - 2)
        .collect()
}

fn set(v: &[usize]) -> BTreeSet<usize> {
    v.iter().copied().collect()
}

// ---------- Msa ----------

#[test]
fn msa_len_validate_ungapped() {
    let m = msa(&[b"AC-GT", b"-CAGT"]);
    assert_eq!(m.len(), 5);
    assert_eq!(m.nseq(), 2);
    assert!(!m.is_empty());
    m.validate().unwrap();
    assert_eq!(m.ungapped(0), b"ACGT");
    assert_eq!(m.ungapped(1), b"CAGT");

    let ragged = msa(&[b"ACGT", b"ACG"]);
    invalid_input(ragged.validate().unwrap_err());
    let ids_mismatch = Msa {
        ids: vec!["a".into()],
        rows: vec![b"A".to_vec(), b"A".to_vec()],
    };
    invalid_input(ids_mismatch.validate().unwrap_err());
}

// ---------- Profile and ProfileScorer ----------

#[test]
fn profile_frequencies() {
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    let p = Profile::from_msa(&msa(&[b"AC", b"A-", b"G-", b"AT"]), &m).unwrap();
    assert_eq!(p.nseq, 4);
    assert_eq!(p.cols.len(), 2);
    let (a, c, g, t) = (
        m.index(b'A') as usize,
        m.index(b'C') as usize,
        m.index(b'G') as usize,
        m.index(b'T') as usize,
    );
    assert_eq!(p.cols[0][a], 0.75);
    assert_eq!(p.cols[0][g], 0.25);
    assert_eq!(p.cols[0][GAP_SLOT], 0.0);
    assert_eq!(p.cols[1][c], 0.25);
    assert_eq!(p.cols[1][t], 0.25);
    assert_eq!(p.cols[1][GAP_SLOT], 0.5);
    for col in &p.cols {
        assert_eq!(col.iter().sum::<f32>(), 1.0);
    }
}

#[test]
fn profile_rejects_ragged_msa() {
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    invalid_input(Profile::from_msa(&msa(&[b"AC", b"A"]), &m).unwrap_err());
}

#[test]
fn profile_rejects_matrix_with_more_than_31_slots() {
    // 26 letters + 7 digits = 33 residues (N is the fallback row).
    let alphabet: Vec<u8> = (b'A'..=b'Z').chain(b'0'..=b'6').collect();
    let m = SubstMatrix::simple(1.0, -1.0, &alphabet).unwrap();
    assert!(m.size() > 31);
    invalid_input(Profile::from_msa(&msa(&[b"AC", b"AC"]), &m).unwrap_err());
}

#[test]
fn single_sequence_profiles_equal_residue_scorer() {
    for (name, a, b) in [
        ("EDNAFULL", &b"ACGTNACGTTGCA"[..], &b"TTGACGNAC"[..]),
        (
            "BLOSUM62",
            &b"MKTAYIAKQRQISFVKSHFSRQX"[..],
            &b"MKVLAAGIVGALLWQRBZ"[..],
        ),
    ] {
        let m = SubstMatrix::builtin(name).unwrap();
        let g = GapModel::new(-5.0, -1.0).unwrap();
        let pa = Profile::from_msa(&msa(&[a]), &m).unwrap();
        let pb = Profile::from_msa(&msa(&[b]), &m).unwrap();
        let ps = ProfileScorer::new(&pa, &pb, &m, g);
        let rs = ResidueScorer::new(a, b, &m);
        assert_eq!(ps.rows(), a.len());
        assert_eq!(ps.cols(), b.len());
        for (i, &x) in a.iter().enumerate() {
            let mut want = vec![0; b.len()];
            rs.fill_row(i, 0, &mut want);
            for j0 in 0..b.len() {
                let mut got = vec![0; b.len() - j0];
                ps.fill_row(i, j0, &mut got);
                assert_eq!(got, want[j0..], "{name} row {i} from {j0}");
            }
            for (j, &y) in b.iter().enumerate() {
                assert_eq!(ps.is_match(i, j), x == y, "{name} ({i},{j})");
            }
        }
    }
}

#[test]
fn profile_dp_of_one_row_msas_equals_pairwise_score() {
    let m = SubstMatrix::builtin("BLOSUM62").unwrap();
    let a = rec("a", b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ");
    let b = rec("b", b"MKVLAATGIVGALLWQRSHFSRQLEELGLIEV");
    let mut opts = PairwiseOptions::defaults(Alphabet::Protein, Mode::Global);
    opts.matrix = m.clone();
    let want = align(
        &a,
        &b,
        &opts,
        &|_| Ok(Box::new(MemStore::new()) as Box<dyn CheckpointStore>),
        &NoProgress,
    )
    .unwrap()
    .score;

    let pa = Profile::from_msa(&msa(&[&a.seq]), &m).unwrap();
    let pb = Profile::from_msa(&msa(&[&b.seq]), &m).unwrap();
    let ps = ProfileScorer::new(&pa, &pb, &m, opts.gaps);
    for kernel in KernelKind::available() {
        let p = DpProblem {
            mode: Mode::Global,
            gaps: opts.gaps,
            scorer: &ps,
            kernel,
        };
        let grid = TileGrid {
            m: a.seq.len(),
            n: b.seq.len(),
            tile: 7,
        };
        let s = run_forward(&p, grid, &MemStore::new(), &NoProgress).unwrap();
        assert_eq!(from_units(s.score as i64), want, "{kernel:?}");
    }
}

#[test]
fn profile_cell_is_frequency_weighted_average_with_gap_terms() {
    // match +1 (4 units), mismatch -1 (-4 units); gaps open -5 (-20),
    // extend -1 (-4 units).
    let m = SubstMatrix::simple(1.0, -1.0, b"ACGT").unwrap();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    // a column: {A, A, C, -}; b column: {A, -}.
    let pa = Profile::from_msa(&msa(&[b"A", b"A", b"C", b"-"]), &m).unwrap();
    let pb = Profile::from_msa(&msa(&[b"A", b"-"]), &m).unwrap();
    let ps = ProfileScorer::new(&pa, &pb, &m, g);
    // 8 pairs: AA x2 (+4 each), CA (-4), -A (extend -4),
    // A- x2 and C- (extend -4 each), -- (0).
    // Sum = 8 - 4 - 4 - 12 + 0 = -12; mean = -1.5 -> rounds away to -2.
    let mut out = [0];
    ps.fill_row(0, 0, &mut out);
    assert_eq!(out[0], -2);
    // Most-frequent residues: A in both.
    assert!(ps.is_match(0, 0));
}

#[test]
fn profile_cell_rounds_half_away_from_zero() {
    // match 0.25 (1 unit), mismatch -1 (-4 units).
    let m = SubstMatrix::simple(0.25, -1.0, b"ACGT").unwrap();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    // {A, C} vs {A}: (1 + -4) / 2 = -1.5 -> -2.
    let pa = Profile::from_msa(&msa(&[b"A", b"C"]), &m).unwrap();
    let pb = Profile::from_msa(&msa(&[b"A"]), &m).unwrap();
    let mut out = [0];
    ProfileScorer::new(&pa, &pb, &m, g).fill_row(0, 0, &mut out);
    assert_eq!(out[0], -2);
    let m2 = SubstMatrix::simple(1.0, -0.5, b"ACGT").unwrap();
    // match 1 (4 units), mismatch -0.5 (-2 units).
    // {A, G, G, G} vs {A}: (4 - 2 - 2 - 2) / 4 = -0.5 -> -1.
    let pc = Profile::from_msa(&msa(&[b"A", b"G", b"G", b"G"]), &m2).unwrap();
    ProfileScorer::new(&pc, &pb, &m2, g).fill_row(0, 0, &mut out);
    assert_eq!(out[0], -1);
    let pd = Profile::from_msa(&msa(&[b"A", b"A", b"A", b"G"]), &m2).unwrap();
    // {A, A, A, G} vs {A}: (4 + 4 + 4 - 2) / 4 = 2.5 -> 3.
    ProfileScorer::new(&pd, &pb, &m2, g).fill_row(0, 0, &mut out);
    assert_eq!(out[0], 3);
}

#[test]
fn profile_is_match_uses_most_frequent_residue() {
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    // a columns: {A, C, C} -> C; {C, C, G} -> C; all gaps -> none.
    let pa = Profile::from_msa(&msa(&[b"AC-", b"CC-", b"CG-"]), &m).unwrap();
    // b columns: {C, C} -> C; {G, T} tie -> lowest matrix index (EDNAFULL
    // order A T G C ...) = T; {A, A} -> A.
    let pb = Profile::from_msa(&msa(&[b"CGA", b"CTA"]), &m).unwrap();
    let ps = ProfileScorer::new(&pa, &pb, &m, g);
    assert!(ps.is_match(0, 0));
    assert!(ps.is_match(1, 0));
    assert!(!ps.is_match(0, 1));
    let pt = Profile::from_msa(&msa(&[b"T"]), &m).unwrap();
    assert!(ProfileScorer::new(&pt, &pb, &m, g).is_match(0, 1));
    assert!(!ps.is_match(2, 2));
}

// ---------- distances ----------

#[test]
fn distance_of_identical_sequences_is_zero() {
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let s = [rec("a", b"ACGTACGTAC"), rec("b", b"ACGTACGTAC")];
    let d = distance_matrix(&s, &m, g, &NoProgress).unwrap();
    assert_eq!(d, vec![vec![0.0, 0.0], vec![0.0, 0.0]]);
}

struct Recorder(Mutex<Vec<ProgressEvent>>);
impl ProgressSink for Recorder {
    fn event(&self, e: ProgressEvent) {
        self.0.lock().unwrap().push(e);
    }
}

#[test]
fn distance_matrix_is_symmetric_and_matches_pairwise_identity() {
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let s = [
        rec("a", b"ACGTACGTACGT"),
        rec("b", b"ACGTTCGTACG"),
        rec("c", b"TTGACGTAAAC"),
        rec("d", b"GGGGCCCC"),
    ];
    let rec_sink = Recorder(Mutex::new(Vec::new()));
    let d = distance_matrix(&s, &m, g, &rec_sink).unwrap();
    let mut opts = PairwiseOptions::defaults(Alphabet::Dna, Mode::Global);
    opts.matrix = m.clone();
    opts.gaps = g;
    opts.playback = false;
    let never = |_: &str| -> Result<Box<dyn CheckpointStore>> { panic!("no store needed") };
    for i in 0..s.len() {
        assert_eq!(d[i][i], 0.0);
        for j in 0..s.len() {
            assert_eq!(d[i][j], d[j][i]);
            if i < j {
                let r = align(&s[i], &s[j], &opts, &never, &NoProgress).unwrap();
                let want = 1.0 - r.stats.identities as f64 / r.stats.length as f64;
                assert_eq!(d[i][j], want, "({i},{j})");
                assert!(d[i][j] > 0.0 && d[i][j] <= 1.0);
            }
        }
    }
    let ev = rec_sink.0.into_inner().unwrap();
    assert_eq!(
        ev.first(),
        Some(&ProgressEvent::StageStart {
            id: STAGE_DISTANCES.into(),
            label: "pairwise distances".into(),
            total: 6,
        })
    );
    assert_eq!(
        ev.last(),
        Some(&ProgressEvent::StageEnd {
            id: STAGE_DISTANCES.into()
        })
    );
    let advanced: u64 = ev
        .iter()
        .map(|e| match e {
            ProgressEvent::Advance { n, .. } => *n,
            _ => 0,
        })
        .sum();
    assert_eq!(advanced, 6);
    // Repeat runs agree exactly.
    assert_eq!(distance_matrix(&s, &m, g, &NoProgress).unwrap(), d);
}

#[test]
fn distance_matrix_needs_two_sequences() {
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let e = distance_matrix(&[rec("a", b"ACGT")], &m, g, &NoProgress).unwrap_err();
    assert_eq!(invalid_input(e), "msa needs at least 2 sequences");
    let e = distance_matrix(&[], &m, g, &NoProgress).unwrap_err();
    assert_eq!(invalid_input(e), "msa needs at least 2 sequences");
}

// ---------- trees ----------

const UPGMA_D: [[f64; 4]; 4] = [
    [0.0, 17.0, 21.0, 31.0],
    [17.0, 0.0, 30.0, 34.0],
    [21.0, 30.0, 0.0, 28.0],
    [31.0, 34.0, 28.0, 0.0],
];

#[test]
fn upgma_textbook_four_taxa() {
    let d: Vec<Vec<f64>> = UPGMA_D.iter().map(|r| r.to_vec()).collect();
    let t = build_tree(&d, TreeMethod::Upgma).unwrap();
    assert_eq!(t.nodes.len(), 7);
    let order = t.merge_order();
    assert_eq!(order, vec![4, 5, 6]);
    // First merge: (0, 1) at height 8.5.
    let first = &t.nodes[order[0]];
    let (a, b) = first.children.unwrap();
    assert_eq!((a.min(b), a.max(b)), (0, 1));
    assert_eq!(t.nodes[0].branch_len, 8.5);
    assert_eq!(t.nodes[1].branch_len, 8.5);
    // Then ((0,1),2) at 12.75, then (((0,1),2),3) at 15.5.
    assert_eq!(t.nodes[order[1]].children, Some((4, 2)));
    assert_eq!(t.nodes[4].branch_len, 12.75 - 8.5);
    assert_eq!(t.nodes[2].branch_len, 12.75);
    assert_eq!(t.nodes[order[2]].children, Some((5, 3)));
    assert_eq!(t.nodes[5].branch_len, 15.5 - 12.75);
    assert_eq!(t.nodes[3].branch_len, 15.5);
    assert_eq!(t.nodes[6].branch_len, 0.0);
    let ids: Vec<String> = (0..4).map(|i| i.to_string()).collect();
    assert_eq!(
        t.to_newick(&ids),
        "(((0:8.500000,1:8.500000):4.250000,2:12.750000):2.750000,3:15.500000);"
    );
}

#[test]
fn upgma_ties_merge_lowest_pair() {
    let d = vec![
        vec![0.0, 2.0, 4.0, 4.0],
        vec![2.0, 0.0, 4.0, 4.0],
        vec![4.0, 4.0, 0.0, 2.0],
        vec![4.0, 4.0, 2.0, 0.0],
    ];
    let t = build_tree(&d, TreeMethod::Upgma).unwrap();
    assert_eq!(t.nodes[4].children, Some((0, 1)));
    assert_eq!(t.nodes[5].children, Some((2, 3)));
    assert_eq!(t.nodes[6].children, Some((4, 5)));
}

/// The 5-taxon neighbour-joining example (taxa a..e = 0..4): the standard
/// textbook/Wikipedia example of the Saitou & Nei (1987) method; its tree is
/// `((a:2,b:3):3,c:4,(d:2,e:1):2)`.
const NJ_D: [[f64; 5]; 5] = [
    [0.0, 5.0, 9.0, 9.0, 8.0],
    [5.0, 0.0, 10.0, 10.0, 9.0],
    [9.0, 10.0, 0.0, 8.0, 7.0],
    [9.0, 10.0, 8.0, 0.0, 3.0],
    [8.0, 9.0, 7.0, 3.0, 0.0],
];

#[test]
fn nj_saitou_nei_five_taxa() {
    let t = build_tree(&to_f64(&NJ_D), TreeMethod::Nj).unwrap();
    assert_eq!(t.nodes.len(), 9);
    // Splits {a,b}|{c,d,e} and {d,e}|{a,b,c}, each as the side without a.
    assert_eq!(
        splits(&t, 5),
        BTreeSet::from([set(&[2, 3, 4]), set(&[3, 4])])
    );
    // First join is (a, b) with lengths 2 and 3.
    assert_eq!(t.nodes[5].children, Some((0, 1)));
    assert_eq!(t.nodes[0].branch_len, 2.0);
    assert_eq!(t.nodes[1].branch_len, 3.0);
    assert_eq!(t.nodes[2].branch_len, 4.0);
    assert_eq!(t.nodes[3].branch_len, 2.0);
    assert_eq!(t.nodes[4].branch_len, 1.0);
    // Internal edges: u = (a,b) to its parent is 3; the (d,e) edge of
    // length 2 is split at the root into 1 + 1.
    assert_eq!(t.nodes[5].branch_len, 3.0);
    assert_eq!(t.nodes[6].children, Some((5, 2)));
    assert_eq!(t.nodes[7].children, Some((3, 4)));
    assert_eq!(t.nodes[8].children, Some((6, 7)));
    assert_eq!(t.nodes[6].branch_len, 1.0);
    assert_eq!(t.nodes[7].branch_len, 1.0);
    assert_eq!(t.nodes[8].branch_len, 0.0);
    for n in &t.nodes {
        assert!(n.branch_len >= 0.0);
    }
    assert_eq!(t.merge_order(), vec![5, 6, 7, 8]);
}

#[test]
fn nj_clamps_negative_branch_lengths() {
    // Non-additive distances that give a negative Saitou–Nei length.
    let d = vec![
        vec![0.0, 1.0, 10.0, 10.0],
        vec![1.0, 0.0, 1.0, 10.0],
        vec![10.0, 1.0, 0.0, 1.0],
        vec![10.0, 10.0, 1.0, 0.0],
    ];
    let t = build_tree(&d, TreeMethod::Nj).unwrap();
    // First join (0, 1): 1/2 + (21 - 12)/4 = 2.75 and 1 - 2.75 = -1.75 -> 0.
    assert_eq!(t.nodes[4].children, Some((0, 1)));
    assert_eq!(t.nodes[0].branch_len, 2.75);
    assert_eq!(t.nodes[1].branch_len, 0.0);
    for n in &t.nodes {
        assert!(n.branch_len >= 0.0, "{:?}", t.nodes);
    }
}

#[test]
fn two_taxa_trees() {
    let d = vec![vec![0.0, 0.5], vec![0.5, 0.0]];
    for method in [TreeMethod::Upgma, TreeMethod::Nj] {
        let t = build_tree(&d, method).unwrap();
        assert_eq!(t.nodes.len(), 3);
        assert_eq!(t.nodes[2].children, Some((0, 1)));
        assert_eq!(t.merge_order(), vec![2]);
        assert_eq!(
            t.to_newick(&["x".into(), "y".into()]),
            "(x:0.250000,y:0.250000);"
        );
    }
}

#[test]
fn build_tree_needs_two_taxa() {
    for method in [TreeMethod::Upgma, TreeMethod::Nj] {
        let e = build_tree(&[vec![0.0]], method).unwrap_err();
        assert_eq!(invalid_input(e), "msa needs at least 2 sequences");
        let e = build_tree(&[], method).unwrap_err();
        assert_eq!(invalid_input(e), "msa needs at least 2 sequences");
    }
}

#[test]
fn build_tree_rejects_non_square_and_non_finite() {
    let e = build_tree(&[vec![0.0, 1.0], vec![1.0]], TreeMethod::Upgma).unwrap_err();
    invalid_input(e);
    let e = build_tree(&[vec![0.0, f64::NAN], vec![f64::NAN, 0.0]], TreeMethod::Nj).unwrap_err();
    invalid_input(e);
}

#[test]
fn newick_quotes_special_ids() {
    let d = vec![vec![0.0, 1.0], vec![1.0, 0.0]];
    let t = build_tree(&d, TreeMethod::Upgma).unwrap();
    assert_eq!(
        t.to_newick(&["a b".into(), "it's".into()]),
        "('a b':0.500000,'it''s':0.500000);"
    );
}

#[test]
fn trees_are_deterministic() {
    let d = to_f64(&NJ_D);
    for method in [TreeMethod::Upgma, TreeMethod::Nj] {
        let a = build_tree(&d, method).unwrap();
        let b = build_tree(&d, method).unwrap();
        assert_eq!(a, b);
    }
}

#[test]
fn build_tree_rejects_negative_distances() {
    let d = vec![vec![0.0, -1.0], vec![-1.0, 0.0]];
    for method in [TreeMethod::Upgma, TreeMethod::Nj] {
        let m = invalid_input(build_tree(&d, method).unwrap_err());
        assert!(m.contains("negative"), "{m}");
    }
    // A negative entry in the lower triangle only is rejected too.
    let d = vec![vec![0.0, 1.0], vec![-1.0, 0.0]];
    invalid_input(build_tree(&d, TreeMethod::Upgma).unwrap_err());
}

#[cfg(feature = "native")]
#[test]
fn distance_matrix_is_independent_of_thread_count() {
    let m = SubstMatrix::builtin("BLOSUM62").unwrap();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let s: Vec<SeqRecord> = [
        &b"MKTAYIAKQRQISFVKSHFSRQ"[..],
        b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ",
        b"MKVLAAGIVGALLWQRSHFSRQLEE",
        b"GLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ",
        b"MSHHWGYGKHNGPEHWHKDFPIAKGERQSPVDIDT",
        b"KTAYIAKQRQISFV",
    ]
    .iter()
    .enumerate()
    .map(|(i, q)| rec(&format!("s{i}"), q))
    .collect();
    let default = distance_matrix(&s, &m, g, &NoProgress).unwrap();
    let one = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap()
        .install(|| distance_matrix(&s, &m, g, &NoProgress).unwrap());
    assert_eq!(one, default);
}
