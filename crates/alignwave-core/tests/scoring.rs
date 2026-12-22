use alignwave_core::msa::{run_msa, MsaOptions};
use alignwave_core::*;

#[test]
fn blosum62_values() {
    let m = SubstMatrix::builtin("blosum62").unwrap();
    assert_eq!(m.score(b'W', b'W'), 11 * 4);
    assert_eq!(m.score(b'A', b'R'), -4);
}
#[test]
fn ednafull_values() {
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    assert_eq!(m.score(b'A', b'A'), 5 * 4);
    assert_eq!(m.score(b'A', b'T'), -4 * 4);
    assert_eq!(m.score(b'U', b'A'), m.score(b'T', b'A'));
}
#[test]
fn matches_rust_bio() {
    let m = SubstMatrix::builtin("PAM250").unwrap();
    for a in b"ARNDCQEGHILKMFPSTWYV" {
        for b in b"ARNDCQEGHILKMFPSTWYV" {
            assert_eq!(m.score(*a, *b), bio::scores::pam250(*a, *b) * 4);
        }
    }
}
#[test]
fn quarter_units() {
    assert_eq!(GapModel::new(-10.0, -0.5).unwrap().extend, -2);
    assert!(GapModel::new(-10.0, -0.3).is_err());
}
#[test]
fn all_builtins_load() {
    for n in [
        "EDNAFULL", "BLOSUM45", "BLOSUM50", "BLOSUM62", "BLOSUM80", "BLOSUM90", "PAM30", "PAM40",
        "PAM70", "PAM120", "PAM200", "PAM250",
    ] {
        SubstMatrix::builtin(n).unwrap();
    }
}
#[test]
fn to_units_values_and_errors() {
    assert_eq!(to_units(-0.25).unwrap(), -1);
    assert_eq!(from_units(-6), -1.5);
    for bad in [0.3, f64::NAN, f64::INFINITY] {
        match to_units(bad) {
            Err(AwError::InvalidInput(m)) => assert!(m.contains("multiple of 0.25"), "{m}"),
            other => panic!("expected InvalidInput, got {other:?}"),
        }
    }
}
#[test]
fn positive_gaps_rejected() {
    assert!(GapModel::new(1.0, -1.0).is_err());
    assert!(GapModel::new(-1.0, 0.5).is_err());
    assert_eq!(
        GapModel::linear(-2.0).unwrap(),
        GapModel {
            open: -8,
            extend: -8
        }
    );
}
#[test]
fn from_ncbi_rejects_ragged() {
    let ragged = "   A  C\nA  1 -1\nC -1\n";
    assert!(matches!(
        SubstMatrix::from_ncbi("bad", ragged),
        Err(AwError::Parse { .. })
    ));
    let nonsquare = "   A  C\nA  1 -1\n";
    assert!(matches!(
        SubstMatrix::from_ncbi("bad", nonsquare),
        Err(AwError::Parse { .. })
    ));
}
#[test]
fn unknown_residue_fallback() {
    // BLOSUM62 has '*' (-4): '@' and 'J' are unknown.
    let b = SubstMatrix::builtin("BLOSUM62").unwrap();
    assert_eq!(b.score(b'J', b'A'), -4 * 4);
    assert_eq!(b.score(b'@', b'@'), b.score(b'*', b'*'));
    // EDNAFULL has no '*' but has N: unknown scores as N.
    let e = SubstMatrix::builtin("EDNAFULL").unwrap();
    assert_eq!(e.score(b'Z', b'A'), e.score(b'N', b'A'));
    assert_eq!(e.score(b'Z', b'A'), -2 * 4);
    // No fallback row: matrix minimum.
    let s = SubstMatrix::simple(1.0, -1.0, b"ACGT").unwrap();
    assert_eq!(s.score(b'Z', b'A'), -4);
    assert_eq!(s.score(b'A', b'A'), 4);
}
#[test]
fn simple_u_is_own_residue() {
    let m = SubstMatrix::simple(1.0, -1.0, b"ACGTU").unwrap();
    assert_eq!(m.score(b'U', b'T'), -4);
    assert_eq!(m.score(b'U', b'U'), 4);
    let t = SubstMatrix::simple(1.0, -1.0, b"ACGT").unwrap();
    assert_eq!(t.score(b'U', b'T'), 4);
    assert!(SubstMatrix::simple(1.0, -0.3, b"ACGT").is_err());
}
#[test]
fn defaults() {
    assert_eq!(default_matrix(Alphabet::Dna), "EDNAFULL");
    assert_eq!(default_matrix(Alphabet::Rna), "EDNAFULL");
    assert_eq!(default_matrix(Alphabet::Protein), "BLOSUM62");
}
#[test]
fn index_below_size_for_all_bytes() {
    for m in [
        SubstMatrix::simple(1.0, -1.0, b"ACGT").unwrap(),
        SubstMatrix::builtin("BLOSUM62").unwrap(),
        SubstMatrix::builtin("EDNAFULL").unwrap(),
    ] {
        for b in 0..=255u8 {
            assert!((m.index(b) as usize) < m.size(), "{} byte {b}", m.name);
            let _ = m.score(b, b);
        }
    }
}
#[test]
fn u_not_aliased_on_protein_matrix() {
    let m = SubstMatrix::builtin("BLOSUM62").unwrap();
    assert_eq!(m.score(b'U', b'A'), m.score(b'*', b'A'));
    assert_ne!(m.score(b'U', b'A'), m.score(b'T', b'A'));
}
#[test]
fn blosum62_and_pam120_match_rust_bio() {
    let aa = b"ARNDCQEGHILKMFPSTWYV";
    let b62 = SubstMatrix::builtin("BLOSUM62").unwrap();
    let p120 = SubstMatrix::builtin("PAM120").unwrap();
    for a in aa {
        for b in aa {
            assert_eq!(b62.score(*a, *b), bio::scores::blosum62(*a, *b) * 4);
            assert_eq!(p120.score(*a, *b), bio::scores::pam120(*a, *b) * 4);
        }
    }
}
#[test]
fn gap_open_must_not_exceed_extend() {
    // open -1 (-4 units) > extend -4 (-16 units): rejected.
    match GapModel::new(-1.0, -4.0) {
        Err(AwError::InvalidInput(m)) => {
            assert_eq!(
                m,
                "gap open (-1) must be at least as negative as gap extend (-4)"
            )
        }
        other => panic!("expected InvalidInput, got {other:?}"),
    }
    match GapModel::new(-1.0, -2.0) {
        Err(AwError::InvalidInput(m)) => {
            assert_eq!(
                m,
                "gap open (-1) must be at least as negative as gap extend (-2)"
            )
        }
        other => panic!("expected InvalidInput, got {other:?}"),
    }
    assert!(GapModel::new(-5.0, -1.0).is_ok());
    assert!(GapModel::new(-1.0, -1.0).is_ok());
    assert!(GapModel::new(0.0, 0.0).is_ok());
    assert!(GapModel::linear(-3.0).is_ok());
}

/// Every warning code core's sources emit (`code: "..."`) is in
/// `WARNING_CODES`, and the list has no duplicates.
#[test]
fn warning_codes_list_every_code_core_emits() {
    fn walk(dir: &std::path::Path, out: &mut Vec<String>) {
        for e in std::fs::read_dir(dir).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                walk(&p, out);
            } else if p.extension().is_some_and(|x| x == "rs") {
                let text = std::fs::read_to_string(&p).unwrap();
                for part in text.split("code: \"").skip(1) {
                    let code: String = part
                        .chars()
                        .take_while(|c| c.is_ascii_lowercase() || *c == '_' || c.is_ascii_digit())
                        .collect();
                    if part[code.len()..].starts_with('"') && !code.is_empty() {
                        out.push(code);
                    }
                }
            }
        }
    }
    let mut found = Vec::new();
    walk(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src"),
        &mut found,
    );
    assert!(found.len() >= 10, "{found:?}");
    for c in &found {
        assert!(
            alignwave_core::WARNING_CODES.contains(&c.as_str()),
            "{c} not in WARNING_CODES"
        );
    }
    let mut all = alignwave_core::WARNING_CODES.to_vec();
    all.sort();
    all.dedup();
    assert_eq!(all.len(), alignwave_core::WARNING_CODES.len());
    assert_eq!(
        alignwave_core::Warning::known_code("lowercase"),
        Some("lowercase")
    );
    assert_eq!(alignwave_core::Warning::known_code("nope"), None);
}

#[test]
fn gap_magnitudes_are_capped_at_2_pow_20_units() {
    let max = alignwave_core::MAX_GAP_UNITS as f64 / 4.0;
    assert_eq!(GapModel::new(-max, -max).unwrap().open, -(1 << 20));
    assert!(GapModel::new(-max - 0.25, -1.0).is_err());
    assert!(GapModel::new(-1e9, -1e9).is_err());
}

#[test]
fn pam40_and_pam200_match_rust_bio_and_ncbi_extremes() {
    let aa = b"ARNDCQEGHILKMFPSTWYV";
    let p40 = SubstMatrix::builtin("PAM40").unwrap();
    let p200 = SubstMatrix::builtin("pam200").unwrap();
    for a in aa {
        for b in aa {
            assert_eq!(p40.score(*a, *b), bio::scores::pam40(*a, *b) * 4);
            assert_eq!(p200.score(*a, *b), bio::scores::pam200(*a, *b) * 4);
        }
    }
    // NCBI headers: PAM40 lowest -15, highest 13; PAM200 lowest -9, highest 18.
    assert_eq!(p40.score_bounds(), (-15 * 4, 13 * 4));
    assert_eq!(p200.score_bounds(), (-9 * 4, 18 * 4));
    assert_eq!(p40.score(b'*', b'A'), -15 * 4);
    assert_eq!(p200.score(b'W', b'W'), 18 * 4);
}

fn rec(id: &str, seq: &[u8]) -> SeqRecord {
    SeqRecord {
        id: id.into(),
        description: String::new(),
        original_header: id.into(),
        seq: seq.to_vec(),
        source_file: "t".into(),
    }
}

fn codes(ws: &[Warning]) -> Vec<&'static str> {
    ws.iter().map(|w| w.code).collect()
}

#[test]
fn matrix_warnings_name_fallback_letters_with_counts() {
    let b62 = SubstMatrix::builtin("BLOSUM62").unwrap();
    // U (selenocysteine) is not in BLOSUM62: it scores as the '*' row.
    let a = rec("selen", b"MKUUAJ");
    let b = rec("plain", b"MKAAW");
    let ws = matrix_warnings(&[&a, &b], &b62);
    assert_eq!(codes(&ws), ["matrix_fallback"], "{ws:?}");
    let msg = &ws[0].message;
    assert!(msg.contains("'J' x1") && msg.contains("'U' x2"), "{msg}");
    assert!(msg.contains("'*' row") && msg.contains("'selen'"), "{msg}");
    assert!(!msg.contains("'plain'"), "{msg}");
    // Every residue in the matrix: no warning.
    assert!(matrix_warnings(&[&b], &b62).is_empty());
    // Lowercase residues are the matrix's own.
    assert!(matrix_warnings(&[&rec("low", b"mkaaw")], &b62).is_empty());
}

#[test]
fn matrix_warnings_protein_under_ednafull_and_u_as_t() {
    let e = SubstMatrix::builtin("EDNAFULL").unwrap();
    let p = rec("prot", b"MEFILPQKW");
    let ws = matrix_warnings(&[&p], &e);
    assert_eq!(codes(&ws), ["matrix_fallback", "matrix_alphabet_mismatch"]);
    assert!(ws[0].message.contains("'N' row"), "{}", ws[0].message);
    assert!(ws[0].message.contains("'E' x1"), "{}", ws[0].message);
    assert!(
        ws[1].message.contains("look like protein"),
        "{}",
        ws[1].message
    );
    let rna = rec("rna", b"ACGUUAGU");
    let ws = matrix_warnings(&[&rna], &e);
    assert_eq!(codes(&ws), ["u_scored_as_t"]);
    assert!(ws[0].message.starts_with("3 'U'"), "{}", ws[0].message);
    // DNA under a protein matrix: an alphabet mismatch only.
    let dna = rec("dna", b"ACGTACGTAC");
    let ws = matrix_warnings(&[&dna], &SubstMatrix::builtin("BLOSUM62").unwrap());
    assert_eq!(codes(&ws), ["matrix_alphabet_mismatch"]);
    assert!(ws[0].message.contains("look like DNA"), "{}", ws[0].message);
}

#[test]
fn matrix_warnings_minimum_slot_and_record_cap() {
    let s = SubstMatrix::simple(1.0, -1.0, b"ACGT").unwrap();
    let recs: Vec<SeqRecord> = (0..7)
        .map(|i| rec(&format!("r{i}"), b"ACGTACGTACZ"))
        .collect();
    let refs: Vec<&SeqRecord> = recs.iter().collect();
    let ws = matrix_warnings(&refs, &s);
    assert_eq!(codes(&ws), ["matrix_fallback"]);
    let msg = &ws[0].message;
    assert!(
        msg.contains("minimum score") && msg.contains("'Z' x7"),
        "{msg}"
    );
    assert!(
        msg.contains("'r4' and 2 more") && !msg.contains("'r5'"),
        "{msg}"
    );
}

#[test]
fn asymmetric_matrix_warns() {
    let m = SubstMatrix::from_ncbi("asym", "   A  C\nA  1 -2\nC -1  1\n").unwrap();
    assert_eq!(m.asymmetry(), Some((b'A', b'C')));
    let ws = matrix_warnings(&[&rec("x", b"ACCA")], &m);
    assert_eq!(codes(&ws), ["asymmetric_matrix"]);
    assert!(ws[0].message.contains("not symmetric"), "{}", ws[0].message);
    assert_eq!(SubstMatrix::builtin("BLOSUM62").unwrap().asymmetry(), None);
}

#[test]
fn pairwise_and_msa_results_carry_matrix_warnings() {
    let a = rec("a", b"MKUWAAE");
    let b = rec("b", b"MKWAAE");
    let mut o = PairwiseOptions::defaults(Alphabet::Protein, Mode::Global);
    let mem = |_: &str| Ok(Box::new(MemStore::new()) as Box<dyn CheckpointStore>);
    let r = align(&a, &b, &o, &mem, &NoProgress).unwrap();
    assert_eq!(codes(&r.warnings), ["matrix_fallback"]);
    o.playback = false;
    let r2 = align(&a, &b, &o, &mem, &NoProgress).unwrap();
    assert_eq!(r2.warnings, r.warnings);
    // Lcs scores no matrix.
    let l = PairwiseOptions::defaults(Alphabet::Protein, Mode::Lcs);
    assert!(align(&a, &b, &l, &mem, &NoProgress)
        .unwrap()
        .warnings
        .is_empty());
    // MSA: the driver's warnings start with the matrix warnings.
    let seqs = vec![a.clone(), b.clone(), rec("c", b"MKWAEE")];
    let mut mo = MsaOptions::new(Alphabet::Protein).unwrap();
    mo.gaps = Some(GapModel::new(-10.0, -1.0).unwrap());
    mo.refine_rounds = 0;
    let none = |_: &str| Ok(Box::new(MemStore::new()) as Box<dyn CheckpointStore>);
    let res = run_msa(seqs, &mo, &none, &NoProgress).unwrap();
    assert_eq!(res.warnings[0].code, "matrix_fallback");
}

#[test]
fn matrix_values_are_capped() {
    let big = format!("   A  C\nA  {} 0\nC 0 1\n", MAX_MATRIX_UNITS / 4 + 1);
    match SubstMatrix::from_ncbi("big", &big) {
        Err(AwError::Parse { msg, .. }) => assert!(msg.contains("out of range"), "{msg}"),
        other => panic!("expected Parse, got {other:?}"),
    }
    let ok = format!("   A  C\nA  {} 0\nC 0 1\n", MAX_MATRIX_UNITS / 4);
    assert!(SubstMatrix::from_ncbi("ok", &ok).is_ok());
    assert!(SubstMatrix::simple(1e6, -1.0, b"AC").is_err());
}

#[test]
fn score_range_guard() {
    let g = GapModel::new(-5.0, -1.0).unwrap();
    assert!(check_score_range(1000, 1000, -16, 20, g).is_ok());
    // 135 Mb vs 300 bp global: the gap chain alone passes the limit.
    match check_score_range(135_000_000, 300, -16, 20, g) {
        Err(AwError::InvalidInput(m)) => assert!(m.contains("supported range"), "{m}"),
        other => panic!("expected InvalidInput, got {other:?}"),
    }
    // Identical 107 Mb: the best score passes the limit.
    assert!(check_score_range(
        14_000_000,
        14_000_000,
        -16,
        20,
        GapModel { open: 0, extend: 0 }
    )
    .is_err());
}

#[test]
fn parser_lowercase_lookup_row_label_mismatch_duplicate_header() {
    let m = SubstMatrix::from_ncbi("t", "   a  c\na  2 -1\nc -1  2\n").unwrap();
    assert_eq!(m.score(b'A', b'a'), 8);
    assert_eq!(m.score(b'c', b'A'), -4);
    match SubstMatrix::from_ncbi("t", "   A  C\nA  2 -1\nG -1  2\n") {
        Err(AwError::Parse { msg, line, .. }) => {
            assert!(msg.contains("row label 'G'"), "{msg}");
            assert_eq!(line, 3);
        }
        other => panic!("expected Parse, got {other:?}"),
    }
    match SubstMatrix::from_ncbi("t", "   A  A\nA  2 -1\nA -1  2\n") {
        Err(AwError::Parse { msg, .. }) => assert!(msg.contains("duplicate residue 'A'"), "{msg}"),
        other => panic!("expected Parse, got {other:?}"),
    }
}

#[test]
fn align_refuses_a_full_dp_beyond_the_score_range() {
    let big = format!("   A  C\nA  {} 0\nC 0 1\n", MAX_MATRIX_UNITS / 4);
    let m = SubstMatrix::from_ncbi("big", &big).unwrap();
    let a = rec("a", &[b'A'; 300]);
    let mut o = PairwiseOptions::defaults(Alphabet::Dna, Mode::Global);
    o.matrix = m;
    let mem = |_: &str| Ok(Box::new(MemStore::new()) as Box<dyn CheckpointStore>);
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal] {
        o.mode = mode;
        match align(&a, &a, &o, &mem, &NoProgress) {
            Err(AwError::InvalidInput(msg)) => assert!(msg.contains("supported range"), "{msg}"),
            other => panic!(
                "{mode:?}: expected InvalidInput, got {:?}",
                other.map(|r| r.score)
            ),
        }
    }
    // 255 residues fit: 255 * 2^20 < 2^28.
    let short = rec("s", &[b'A'; 255]);
    o.mode = Mode::Global;
    assert!(align(&short, &short, &o, &mem, &NoProgress).is_ok());
}
