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
        "EDNAFULL", "BLOSUM45", "BLOSUM50", "BLOSUM62", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70",
        "PAM120", "PAM250",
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
