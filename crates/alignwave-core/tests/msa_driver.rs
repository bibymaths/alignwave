//! Refinement, gap-penalty grid search, consensus / conservation and the
//! MSA driver `run_msa`.
//!
//! Runtime: the gap search builds one progressive MSA per grid point
//! (260 protein points, 176 DNA points; points failing upstream's
//! `|open| >= 3 |extend|` check are skipped), so every test that searches
//! uses 3 sequences of 30–40 residues. The other driver tests pass explicit
//! gaps and use 4–5 sequences of about 40 residues.

use std::sync::Mutex;

use alignwave_core::msa::{
    build, consensus, conservation, gap_search, refine, run_msa, sp_score, Builder, GapGrid, MsaDp,
    MsaOptions, MsaResult, REFINE_WORKERS, STAGE_CONSENSUS, STAGE_GAP_SEARCH, STAGE_REFINE,
    STAGE_TREE,
};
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

fn lcg(seed: u64) -> impl FnMut() -> u64 {
    let mut s = seed;
    move || {
        s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        s >> 33
    }
}

const PROT: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
const DNA: &[u8] = b"ACGT";

/// `n` related sequences: an ancestor of `len` residues, each copy with
/// about 15 % substitutions and a few single-residue indels.
fn family(alpha: &[u8], n: usize, len: usize, seed: u64) -> Vec<SeqRecord> {
    let mut next = lcg(seed);
    let anc: Vec<u8> = (0..len)
        .map(|_| alpha[(next() % alpha.len() as u64) as usize])
        .collect();
    (0..n)
        .map(|k| {
            let mut s = Vec::new();
            for &c in &anc {
                match next() % 40 {
                    0 => {}                                                            // deletion
                    1 => s.extend([c, alpha[(next() % alpha.len() as u64) as usize]]), // insertion
                    2..=6 => s.push(alpha[(next() % alpha.len() as u64) as usize]),
                    _ => s.push(c),
                }
            }
            rec(&format!("seq{k}"), &s)
        })
        .collect()
}

fn blosum() -> SubstMatrix {
    SubstMatrix::builtin("BLOSUM62").unwrap()
}

fn ednafull() -> SubstMatrix {
    SubstMatrix::builtin("EDNAFULL").unwrap()
}

fn mem_store(_: &str) -> Result<Box<dyn CheckpointStore>> {
    Ok(Box::new(MemStore::new()))
}

/// Protein options with explicit gaps −5 / −1 (no grid search).
fn opts_fixed() -> MsaOptions {
    let mut o = MsaOptions::new(Alphabet::Protein).unwrap();
    o.gaps = Some(GapModel::new(-5.0, -1.0).unwrap());
    o
}

fn run(seqs: &[SeqRecord], o: &MsaOptions) -> MsaResult {
    run_msa(seqs.to_vec(), o, &mem_store, &NoProgress).unwrap()
}

fn assert_rows_are_inputs(m: &Msa, seqs: &[SeqRecord]) {
    assert_eq!(m.nseq(), seqs.len());
    m.validate().unwrap();
    for (k, s) in seqs.iter().enumerate() {
        assert_eq!(m.ids[k], s.id);
        assert_eq!(m.ungapped(k), s.seq, "row {k}");
    }
}

/// SP of the chosen builder's MSA (before refinement).
fn chosen_sp(r: &MsaResult) -> i64 {
    r.builder_scores.iter().find(|b| b.0 == r.chosen).unwrap().1
}

fn is_quarter(x: f64) -> bool {
    (x * 4.0).fract() == 0.0
}

#[derive(Default)]
struct Rec(Mutex<Vec<ProgressEvent>>);
impl ProgressSink for Rec {
    fn event(&self, e: ProgressEvent) {
        self.0.lock().unwrap().push(e);
    }
}

// ---------- consensus / conservation ----------

#[test]
fn consensus_example_from_brief() {
    assert_eq!(consensus(&msa(&[b"AC-", b"AG-", b"TC-"])), b"AC-".to_vec());
}

#[test]
fn consensus_ties_go_to_lowest_byte_and_gap_needs_strict_majority() {
    // Residue tie: lowest byte, whatever the row order.
    assert_eq!(consensus(&msa(&[b"C", b"A"])), b"A".to_vec());
    assert_eq!(consensus(&msa(&[b"A", b"C"])), b"A".to_vec());
    // One gap of two is not a strict majority.
    assert_eq!(consensus(&msa(&[b"A", b"-"])), b"A".to_vec());
    // Two gaps of three is.
    assert_eq!(consensus(&msa(&[b"A", b"-", b"-"])), b"-".to_vec());
    // Gaps of exactly half with a residue tie behind them.
    assert_eq!(consensus(&msa(&[b"G", b"T", b"-", b"-"])), b"G".to_vec());
    assert_eq!(consensus(&msa(&[])), Vec::<u8>::new());
}

#[test]
fn conservation_fractions() {
    let c = conservation(&msa(&[b"AC-", b"AG-", b"TC-"]));
    assert_eq!(c, vec![(2.0 / 3.0, 0.0), (2.0 / 3.0, 0.0), (0.0, 1.0)]);
    let c = conservation(&msa(&[b"A-", b"A-", b"-C", b"AC"]));
    assert_eq!(c, vec![(0.75, 0.25), (0.5, 0.5)]);
}

// ---------- refinement ----------

#[test]
fn refinement_never_lowers_sp_and_trace_matches_result() {
    let m = blosum();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let seqs = family(PROT, 5, 40, 7);
    let d = distance_matrix(&seqs, &m, g, &NoProgress).unwrap();
    let tree = build_tree(&d, TreeMethod::Upgma).unwrap();
    let (start, _) = build(
        Builder::Progressive,
        &seqs,
        &tree,
        &m,
        g,
        MsaDp::default(),
        &mem_store,
        false,
        &NoProgress,
    )
    .unwrap();
    let sp0 = sp_score(&start, &m, g);
    let (out, trace) = refine(
        start.clone(),
        3,
        10,
        42,
        &m,
        g,
        MsaDp::default(),
        &NoProgress,
    )
    .unwrap();
    assert_eq!(trace.len(), 3);
    assert!(trace[0] >= sp0);
    assert!(trace.windows(2).all(|w| w[0] <= w[1]), "{trace:?}");
    assert_eq!(*trace.last().unwrap(), sp_score(&out, &m, g));
    assert_rows_are_inputs(&out, &seqs);

    // Same seed, same result.
    let again = refine(start, 3, 10, 42, &m, g, MsaDp::default(), &NoProgress).unwrap();
    assert_eq!(again, (out, trace));
}

#[test]
fn refinement_fixes_a_misplaced_row() {
    let m = blosum();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let bad = msa(&[b"WWCCWW------", b"------WWCCWW", b"WWCCWW------"]);
    let sp0 = sp_score(&bad, &m, g);
    let (out, trace) = refine(bad.clone(), 2, 10, 1, &m, g, MsaDp::default(), &NoProgress).unwrap();
    assert!(*trace.last().unwrap() > sp0, "{sp0} -> {trace:?}");
    assert_eq!(out.ids, bad.ids);
    for k in 0..3 {
        assert_eq!(out.ungapped(k), bad.ungapped(k));
    }
}

#[test]
fn refinement_reports_rounds_and_keeps_two_rows() {
    let m = blosum();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    // Two rows: upstream's worker returns its input unchanged.
    let two = msa(&[b"AC-W", b"A-CW"]);
    let sp = sp_score(&two, &m, g);
    let p = Rec::default();
    let (out, trace) = refine(two.clone(), 3, 10, 42, &m, g, MsaDp::default(), &p).unwrap();
    assert_eq!(out, two);
    assert_eq!(trace, vec![sp; 3]);
    let ev = p.0.into_inner().unwrap();
    assert_eq!(
        ev.first(),
        Some(&ProgressEvent::StageStart {
            id: STAGE_REFINE.into(),
            label: "MSA refinement".into(),
            total: 3
        })
    );
    let adv = ev
        .iter()
        .filter(|e| matches!(e, ProgressEvent::Advance { .. }))
        .count();
    assert_eq!(adv, 3);
    assert_eq!(REFINE_WORKERS, 4);
    // Zero rounds: empty trace, input unchanged.
    let (out, trace) =
        refine(two.clone(), 0, 10, 42, &m, g, MsaDp::default(), &NoProgress).unwrap();
    assert_eq!((out, trace), (two, vec![]));
}

// ---------- gap search ----------

fn check_grid(grid: &GapGrid, opens: usize, extends: usize, o0: f64, e0: f64) {
    assert_eq!(grid.open.len(), opens);
    assert_eq!(grid.extend.len(), extends);
    assert_eq!(grid.sp.len(), opens);
    assert!(grid.sp.iter().all(|r| r.len() == extends));
    assert_eq!(grid.open[0], o0);
    assert_eq!(grid.extend[0], e0);
    assert_eq!(*grid.extend.last().unwrap(), -0.25);
    for w in grid.open.windows(2) {
        assert_eq!(w[1] - w[0], 2.0);
    }
    for w in grid.extend.windows(2) {
        assert_eq!(w[1] - w[0], 0.25);
    }
    for &o in &grid.open {
        assert!(is_quarter(o));
        for &e in &grid.extend {
            assert!(is_quarter(e));
            assert!(o <= e);
        }
    }
    // Upstream's sanity check: |open| < 3 |extend| is not scored.
    for (i, &o) in grid.open.iter().enumerate() {
        for (j, &e) in grid.extend.iter().enumerate() {
            let skipped = o.abs() < 3.0 * e.abs();
            assert_eq!(grid.sp[i][j] == i64::MIN, skipped, "({o}, {e})");
        }
    }
}

/// The chosen point is the first maximum in grid order (open outer).
fn check_argmax(grid: &GapGrid, g: GapModel) {
    let mut best = (0, 0);
    for i in 0..grid.open.len() {
        for j in 0..grid.extend.len() {
            if grid.sp[i][j] > grid.sp[best.0][best.1] {
                best = (i, j);
            }
        }
    }
    assert_eq!(
        g,
        GapModel::new(grid.open[best.0], grid.extend[best.1]).unwrap()
    );
}

#[test]
fn gap_search_protein_grid() {
    let m = blosum();
    let seqs = family(PROT, 3, 30, 11);
    let p = Rec::default();
    let (g, grid) = gap_search(&seqs, Alphabet::Protein, &m, MsaDp::default(), &p).unwrap();
    check_grid(&grid, 13, 20, -30.0, -5.0);
    assert_eq!(*grid.open.last().unwrap(), -6.0);
    check_argmax(&grid, g);

    // One point by hand: distances, UPGMA, progressive, SP at that point.
    let (i, j) = (7, 12); // open -16, extend -2
    let gp = GapModel::new(grid.open[i], grid.extend[j]).unwrap();
    let d = distance_matrix(&seqs, &m, gp, &NoProgress).unwrap();
    let tree = build_tree(&d, TreeMethod::Upgma).unwrap();
    let (a, _) = build(
        Builder::Progressive,
        &seqs,
        &tree,
        &m,
        gp,
        MsaDp::default(),
        &mem_store,
        false,
        &NoProgress,
    )
    .unwrap();
    assert_eq!(grid.sp[i][j], sp_score(&a, &m, gp));

    let ev = p.0.into_inner().unwrap();
    assert_eq!(
        ev.first(),
        Some(&ProgressEvent::StageStart {
            id: STAGE_GAP_SEARCH.into(),
            label: "gap-penalty grid search".into(),
            total: 260
        })
    );
    assert_eq!(
        ev.iter()
            .filter(|e| matches!(e, ProgressEvent::Advance { .. }))
            .count(),
        260
    );
}

#[test]
fn gap_search_dna_grid() {
    let m = ednafull();
    let seqs = family(DNA, 3, 40, 5);
    let (g, grid) = gap_search(&seqs, Alphabet::Dna, &m, MsaDp::default(), &NoProgress).unwrap();
    check_grid(&grid, 11, 16, -25.0, -4.0);
    assert_eq!(*grid.open.last().unwrap(), -5.0);
    check_argmax(&grid, g);
    // RNA uses the DNA grid.
    let (_, rna) = gap_search(&seqs, Alphabet::Rna, &m, MsaDp::default(), &NoProgress).unwrap();
    assert_eq!(rna, grid);
}

#[test]
fn gap_search_needs_two_sequences() {
    let seqs = family(PROT, 1, 20, 3);
    let e = gap_search(
        &seqs,
        Alphabet::Protein,
        &blosum(),
        MsaDp::default(),
        &NoProgress,
    )
    .unwrap_err();
    assert!(matches!(e, AwError::InvalidInput(ref s) if s == "msa needs at least 2 sequences"));
}

// ---------- run_msa ----------

#[test]
fn run_msa_result_is_consistent() {
    let seqs = family(PROT, 4, 40, 21);
    let o = opts_fixed();
    let r = run(&seqs, &o);
    let m = &o.matrix;
    let g = o.gaps.unwrap();

    assert_rows_are_inputs(&r.msa, &seqs);
    assert_eq!(r.gaps, g);
    assert!(r.grid.is_none());
    assert_eq!(
        r.builder_scores.iter().map(|b| b.0).collect::<Vec<_>>(),
        vec![Builder::Progressive, Builder::FftBanded, Builder::Library]
    );
    let chosen_sp = r.builder_scores.iter().find(|b| b.0 == r.chosen).unwrap().1;
    assert!(r.builder_scores.iter().all(|b| b.1 <= chosen_sp));
    assert_eq!(r.refine_trace.len(), o.refine_rounds);
    assert!(r.refine_trace[0] >= chosen_sp);
    assert!(r.refine_trace.windows(2).all(|w| w[0] <= w[1]));
    assert_eq!(*r.refine_trace.last().unwrap(), sp_score(&r.msa, m, g));

    // Steps: the chosen builder's merges only.
    assert_eq!(r.steps.len(), seqs.len() - 1);
    for (k, s) in r.steps.iter().enumerate() {
        assert_eq!(s.run_id, format!("{}-m{k}", r.chosen.name()));
    }

    // Distances and tree.
    assert_eq!(
        r.distances,
        distance_matrix(&seqs, m, g, &NoProgress).unwrap()
    );
    let tree = build_tree(&r.distances, o.tree).unwrap();
    assert_eq!(r.tree, tree);
    let ids: Vec<String> = seqs.iter().map(|s| s.id.clone()).collect();
    assert_eq!(r.newick, tree.to_newick(&ids));

    // Identity from the final MSA.
    let n = seqs.len();
    for i in 0..n {
        assert_eq!(r.identity[i][i], 1.0);
        for j in 0..n {
            if i == j {
                continue;
            }
            let (mut same, mut cols) = (0usize, 0usize);
            for (&x, &y) in r.msa.rows[i].iter().zip(&r.msa.rows[j]) {
                if x != b'-' || y != b'-' {
                    cols += 1;
                    same += (x == y) as usize;
                }
            }
            assert_eq!(r.identity[i][j], same as f64 / cols as f64);
        }
    }

    assert_eq!(r.consensus, consensus(&r.msa));
    assert_eq!(r.conservation, conservation(&r.msa));
    assert_eq!(r.consensus.len(), r.msa.len());
}

#[test]
fn run_msa_same_seed_is_identical() {
    // A fixture where refinement accepts a realignment.
    let seqs = family(PROT, 5, 40, 100);
    let o = opts_fixed();
    let a = run(&seqs, &o);
    assert!(*a.refine_trace.last().unwrap() > chosen_sp(&a), "{a:?}");
    let b = run(&seqs, &o);
    assert_eq!(a, b);
    assert_eq!(a.msa.rows, b.msa.rows);
}

#[test]
fn run_msa_builders_are_a_set() {
    let seqs = family(PROT, 4, 40, 44);
    let o = opts_fixed();
    let a = run(&seqs, &o);
    let mut o2 = opts_fixed();
    o2.builders = vec![
        Builder::Library,
        Builder::FftBanded,
        Builder::Progressive,
        Builder::Library,
    ];
    assert_eq!(run(&seqs, &o2), a);

    // A single builder.
    let mut o3 = opts_fixed();
    o3.builders = vec![Builder::FftBanded];
    let r = run(&seqs, &o3);
    assert_eq!(r.chosen, Builder::FftBanded);
    assert_eq!(r.builder_scores.len(), 1);
    assert_rows_are_inputs(&r.msa, &seqs);
}

#[test]
fn run_msa_ties_go_to_progressive() {
    // Identical sequences: every builder gives the same gap-free MSA.
    let seqs: Vec<SeqRecord> = (0..3)
        .map(|k| rec(&format!("s{k}"), b"MKVLAAGIVW"))
        .collect();
    let mut o = opts_fixed();
    o.builders = vec![Builder::Library, Builder::FftBanded, Builder::Progressive];
    let r = run(&seqs, &o);
    assert!(r
        .builder_scores
        .iter()
        .all(|b| b.1 == r.builder_scores[0].1));
    assert_eq!(r.chosen, Builder::Progressive);
}

#[test]
fn run_msa_two_sequences() {
    let seqs = vec![rec("a", b"MKVLAAGIVW"), rec("b", b"MKVLGIVW")];
    let r = run(&seqs, &opts_fixed());
    assert_rows_are_inputs(&r.msa, &seqs);
    assert_eq!(r.identity.len(), 2);
    assert_eq!(r.identity[0][1], r.identity[1][0]);
    assert!(r.newick.ends_with(';'));
    // Upstream never refines two rows: a no-improvement warning.
    assert!(r.warnings.iter().any(|w| w.code == "refine_no_improvement"));
}

#[test]
fn run_msa_errors() {
    let one = vec![rec("a", b"MKV")];
    let e = run_msa(one, &opts_fixed(), &mem_store, &NoProgress).unwrap_err();
    assert!(matches!(e, AwError::InvalidInput(ref s) if s == "msa needs at least 2 sequences"));
    let mut o = opts_fixed();
    o.builders.clear();
    let e = run_msa(
        vec![rec("a", b"MKV"), rec("b", b"MKV")],
        &o,
        &mem_store,
        &NoProgress,
    )
    .unwrap_err();
    assert!(matches!(e, AwError::InvalidInput(_)));
}

#[test]
fn run_msa_grid_search_when_gaps_absent() {
    let seqs = family(PROT, 3, 30, 55);
    let mut o = MsaOptions::new(Alphabet::Protein).unwrap();
    o.gaps = None;
    let p = Rec::default();
    let r = run_msa(seqs.clone(), &o, &mem_store, &p).unwrap();
    let grid = r.grid.as_ref().expect("grid search ran");
    check_grid(grid, 13, 20, -30.0, -5.0);
    check_argmax(grid, r.gaps);
    let w = r
        .warnings
        .iter()
        .find(|w| w.code == "gap_search")
        .expect("gap_search warning");
    assert!(w
        .message
        .contains(&format!("{}", from_units(r.gaps.open as i64))));
    assert!(w
        .message
        .contains(&format!("{}", from_units(r.gaps.extend as i64))));
    assert_rows_are_inputs(&r.msa, &seqs);

    let starts: Vec<String> =
        p.0.into_inner()
            .unwrap()
            .into_iter()
            .filter_map(|e| match e {
                ProgressEvent::StageStart { id, .. } => Some(id),
                _ => None,
            })
            .collect();
    for s in [
        STAGE_GAP_SEARCH,
        STAGE_DISTANCES,
        STAGE_TREE,
        "msa.progressive",
        "msa.fft",
        "msa.library",
        STAGE_REFINE,
        STAGE_CONSENSUS,
    ] {
        assert!(
            starts.iter().any(|x| x == s),
            "missing stage {s}: {starts:?}"
        );
    }
}

#[test]
fn run_msa_playback_uses_builder_run_ids_only() {
    let seqs = family(PROT, 4, 40, 66);
    let calls = Mutex::new(Vec::<String>::new());
    let store_for = |id: &str| -> Result<Box<dyn CheckpointStore>> {
        calls.lock().unwrap().push(id.to_string());
        Ok(Box::new(MemStore::new()))
    };
    let mut o = opts_fixed();
    o.playback = true;
    let with = run_msa(seqs.clone(), &o, &store_for, &NoProgress).unwrap();
    let mut ids = calls.into_inner().unwrap();
    ids.sort();
    let mut want: Vec<String> = ["progressive", "fft", "library"]
        .iter()
        .flat_map(|b| (0..3).map(move |k| format!("{b}-m{k}")))
        .collect();
    want.sort();
    assert_eq!(ids, want);

    let without = run(&seqs, &opts_fixed());
    assert_eq!(with.msa, without.msa);
    assert_eq!(with.steps, without.steps);
}

#[cfg(feature = "native")]
#[test]
fn run_msa_is_thread_count_independent() {
    let seqs = family(PROT, 5, 40, 100);
    let o = opts_fixed();
    let in_pool = |t: usize| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(t)
            .build()
            .unwrap()
            .install(|| run(&seqs, &o))
    };
    let one = in_pool(1);
    let four = in_pool(4);
    assert!(*one.refine_trace.last().unwrap() > chosen_sp(&one));
    assert_eq!(one, four);
    assert_eq!(one.msa.rows, four.msa.rows);
}

#[test]
fn refinement_depends_on_the_seed() {
    // One round of one iteration per worker: different seeds draw different
    // bipartitions, so an ignored seed would give eight equal traces.
    let m = blosum();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let seqs = family(PROT, 7, 50, 100);
    let d = distance_matrix(&seqs, &m, g, &NoProgress).unwrap();
    let tree = build_tree(&d, TreeMethod::Upgma).unwrap();
    let dp = MsaDp::default();
    let (start, _) = build(
        Builder::FftBanded,
        &seqs,
        &tree,
        &m,
        g,
        dp,
        &mem_store,
        false,
        &NoProgress,
    )
    .unwrap();
    let outs: Vec<(Msa, Vec<i64>)> = (0..8)
        .map(|seed| refine(start.clone(), 1, 1, seed, &m, g, dp, &NoProgress).unwrap())
        .collect();
    assert!(outs.iter().any(|o| *o != outs[0]), "{outs:?}");
}

// ---------- exact SP gap scoring (deviation 7) ----------

#[test]
fn sp_scores_exact_quarter_gap_penalties() {
    // Upstream rounds extend -0.25 to 0; alignwave charges it exactly.
    let m = blosum();
    let a = msa(&[b"ACCC", b"A---"]);
    let quarter = GapModel::new(-2.0, -0.25).unwrap();
    let zero = GapModel::new(-2.0, 0.0).unwrap();
    // A/A + open + 2 extends: the two extends differ by 2 × 1 quarter unit.
    assert_eq!(sp_score(&a, &m, zero) - sp_score(&a, &m, quarter), 2);
    assert_eq!(
        sp_score(&a, &m, quarter),
        m.score(b'A', b'A') as i64 - 8 - 2
    );
    // -0.75 is not rounded to -1 either.
    let three_q = GapModel::new(-2.0, -0.75).unwrap();
    assert_eq!(sp_score(&a, &m, zero) - sp_score(&a, &m, three_q), 6);
}

// ---------- tile and kernel ----------

#[test]
fn tile_does_not_change_unbanded_results() {
    let m = blosum();
    let g = GapModel::new(-5.0, -1.0).unwrap();
    let seqs = family(PROT, 5, 40, 100);
    let d = distance_matrix(&seqs, &m, g, &NoProgress).unwrap();
    let tree = build_tree(&d, TreeMethod::Upgma).unwrap();
    let with = |tile: usize| {
        let dp = MsaDp {
            tile,
            kernel: KernelKind::Auto,
        };
        build(
            Builder::Progressive,
            &seqs,
            &tree,
            &m,
            g,
            dp,
            &mem_store,
            false,
            &NoProgress,
        )
        .unwrap()
    };
    assert_eq!(with(16), with(64));

    // run_msa with only unbanded builders: the whole result is tile-free.
    let mut o16 = opts_fixed();
    o16.tile = 16;
    o16.builders = vec![Builder::Progressive, Builder::Library];
    let mut o64 = o16.clone();
    o64.tile = 64;
    assert_eq!(run(&seqs, &o16), run(&seqs, &o64));
    // Tile 0 is rejected.
    o16.tile = 0;
    let e = run_msa(seqs.clone(), &o16, &mem_store, &NoProgress).unwrap_err();
    assert!(matches!(e, AwError::InvalidInput(_)), "{e:?}");
}

#[test]
fn scalar_kernel_equals_auto() {
    let seqs = family(PROT, 5, 40, 100);
    let mut o = opts_fixed();
    o.kernel = KernelKind::Scalar;
    let (mut scalar, auto) = (run(&seqs, &o), run(&seqs, &opts_fixed()));
    // MsaResult records the resolved kernel; everything else is equal.
    assert_eq!(scalar.kernel, KernelKind::Scalar);
    assert_ne!(auto.kernel, KernelKind::Auto);
    scalar.kernel = auto.kernel;
    assert_eq!(scalar, auto);
}

#[test]
fn unavailable_kernel_is_unsupported() {
    let Some(k) = [KernelKind::Avx2, KernelKind::Neon, KernelKind::Simd128]
        .into_iter()
        .find(|k| !k.is_available())
    else {
        return; // every kernel runs here (not possible on one target)
    };
    let seqs = family(PROT, 3, 20, 1);
    let mut o = opts_fixed();
    o.kernel = k;
    let e = run_msa(seqs.clone(), &o, &mem_store, &NoProgress).unwrap_err();
    assert!(matches!(e, AwError::Unsupported(_)), "{e:?}");
    let dp = MsaDp {
        tile: 64,
        kernel: k,
    };
    let e = gap_search(&seqs, Alphabet::Protein, &blosum(), dp, &NoProgress).unwrap_err();
    assert!(matches!(e, AwError::Unsupported(_)), "{e:?}");
}

#[test]
fn run_msa_rejects_duplicate_ids() {
    let seqs = vec![rec("a", b"MKV"), rec("b", b"MKV"), rec("a", b"MKW")];
    let e = run_msa(seqs, &opts_fixed(), &mem_store, &NoProgress).unwrap_err();
    assert!(
        matches!(e, AwError::InvalidInput(ref s) if s == "duplicate sequence id 'a'"),
        "{e:?}"
    );
}

#[test]
fn gap_search_pins_chosen_model() {
    let (g, _) = gap_search(
        &family(PROT, 3, 30, 11),
        Alphabet::Protein,
        &blosum(),
        MsaDp::default(),
        &NoProgress,
    )
    .unwrap();
    assert_eq!(g, GapModel::new(-6.0, -0.25).unwrap());
    let (g, _) = gap_search(
        &family(DNA, 3, 40, 5),
        Alphabet::Dna,
        &ednafull(),
        MsaDp::default(),
        &NoProgress,
    )
    .unwrap();
    assert_eq!(g, GapModel::new(-5.0, -0.25).unwrap());
}

#[cfg(feature = "native")]
#[test]
fn gap_search_is_thread_count_independent() {
    let seqs = family(PROT, 3, 30, 11);
    let in_pool = |t: usize| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(t)
            .build()
            .unwrap()
            .install(|| {
                gap_search(
                    &seqs,
                    Alphabet::Protein,
                    &blosum(),
                    MsaDp::default(),
                    &NoProgress,
                )
                .unwrap()
            })
    };
    assert_eq!(in_pool(1), in_pool(4));
}
