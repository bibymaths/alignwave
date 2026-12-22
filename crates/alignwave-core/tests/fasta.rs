use alignwave_core::*;
use std::io::Write;

fn codes(w: &[Warning]) -> Vec<&'static str> {
    w.iter().map(|w| w.code).collect()
}

#[test]
fn multi_record_and_crlf() {
    let (r, w) = parse_fasta(b">a desc\r\nacgt\r\nAC\r\n>b\nMKV*\n", "x.fa").unwrap();
    assert_eq!(r.len(), 2);
    assert_eq!(r[0].id, "a");
    assert_eq!(r[0].description, "desc");
    assert_eq!(r[0].original_header, "a desc");
    assert_eq!(r[0].source_file, "x.fa");
    assert_eq!(r[0].seq, b"ACGTAC");
    assert_eq!(r[1].seq, b"MKV*");
    assert_eq!(w.iter().filter(|w| w.code == "lowercase").count(), 1);
    assert!(w.iter().any(|w| w.code == "lowercase"));
    assert!(w.iter().all(|w| w.message.contains("x.fa")));
}

#[test]
fn unknown_residue_maps_and_warns() {
    let (r, w) = parse_fasta(b">p\nMK#V\n", "x").unwrap();
    assert_eq!(r[0].seq, b"MKXV");
    assert!(w.iter().any(|w| w.code == "unknown_residue"));
}

#[test]
fn nucleotide_unknown_maps_to_n() {
    let (r, w) = parse_fasta(b">d\nACGT#ACGT\n", "x").unwrap();
    assert_eq!(r[0].seq, b"ACGTNACGT");
    assert!(w.iter().any(|w| w.code == "unknown_residue"));
}

#[test]
fn digits_and_whitespace_dropped_silently() {
    let (r, w) = parse_fasta(b">p\n1 MKV 10\n\tLAA\n20\n", "x").unwrap();
    assert_eq!(r[0].seq, b"MKVLAA");
    assert!(w.is_empty());
}

#[test]
fn gaps_stripped_with_warning() {
    let (r, w) = parse_fasta(b">p\nMK-V\n", "x").unwrap();
    assert_eq!(r[0].seq, b"MKV");
    assert_eq!(codes(&w), vec!["gap_in_input"]);
}

#[test]
fn empty_record_is_error() {
    assert!(matches!(
        parse_fasta(b">e\n123\n>f\nAC\n", "x"),
        Err(AwError::InvalidInput(m)) if m.contains('e')
    ));
}

#[test]
fn empty_file_is_error() {
    assert!(parse_fasta(b"", "x").is_err());
    assert!(parse_fasta(b"\n\n", "x").is_err());
}

#[test]
fn text_before_header_is_error() {
    assert!(matches!(
        parse_fasta(b"ACGT\n>a\nAC\n", "x"),
        Err(AwError::Parse { line: 1, .. })
    ));
}

#[test]
fn gzip_roundtrip() {
    let plain_path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/dna1.fasta");
    let raw = std::fs::read(plain_path).unwrap();
    let dir = tempfile::tempdir().unwrap();
    let gz = dir.path().join("dna1.fasta.gz");
    let mut enc = flate2::write::GzEncoder::new(
        std::fs::File::create(&gz).unwrap(),
        flate2::Compression::default(),
    );
    enc.write_all(&raw).unwrap();
    enc.finish().unwrap();
    let (a, wa) = read_fasta(std::path::Path::new(plain_path)).unwrap();
    let (b, wb) = read_fasta(&gz).unwrap();
    assert!(!a.is_empty());
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(x.id, y.id);
        assert_eq!(x.seq, y.seq);
    }
    assert_eq!(wa.len(), wb.len());
}

#[test]
fn missing_file_is_io_error() {
    assert!(matches!(
        read_fasta(std::path::Path::new("/nonexistent/zzz.fa")),
        Err(AwError::Io(_))
    ));
}

#[test]
fn detects_alphabets() {
    assert_eq!(detect_alphabet(b"ACGTNACGT"), Alphabet::Dna);
    assert_eq!(detect_alphabet(b"ACGUACGU"), Alphabet::Rna);
    assert_eq!(detect_alphabet(b"MKVLAAGIW"), Alphabet::Protein);
    assert_eq!(detect_alphabet(b""), Alphabet::Protein);
}

#[test]
fn duplicate_ids_renamed() {
    let (mut r, mut w) = parse_fasta(b">a\nAC\n>a\nAC\n>a\nAC\n", "x").unwrap();
    make_ids_unique(&mut r, &mut w);
    let ids: Vec<_> = r.iter().map(|r| r.id.as_str()).collect();
    assert_eq!(ids, ["a", "a_2", "a_3"]);
    assert_eq!(w.iter().filter(|w| w.code == "duplicate_id").count(), 2);
    assert_eq!(r[1].original_header, "a");
}

#[test]
fn duplicate_rename_avoids_collision() {
    let (mut r, mut w) = parse_fasta(b">a\nAC\n>a_2\nAC\n>a\nAC\n", "x").unwrap();
    make_ids_unique(&mut r, &mut w);
    let ids: Vec<_> = r.iter().map(|r| r.id.as_str()).collect();
    assert_eq!(ids, ["a", "a_2", "a_3"]);
}

#[test]
fn fixtures_parse() {
    for n in ["dna1", "prot1", "P00533", "P08581"] {
        let p = format!("{}/../../tests/data/{n}.fasta", env!("CARGO_MANIFEST_DIR"));
        let (r, _) = read_fasta(std::path::Path::new(&p)).unwrap();
        assert!(!r.is_empty() && !r[0].seq.is_empty(), "{n}");
    }
}

#[test]
fn invalid_utf8_header_warns() {
    let (r, w) = parse_fasta(b">a\xFFb desc\nACGT\n", "x.fa").unwrap();
    assert_eq!(r[0].seq, b"ACGT");
    let hw: Vec<_> = w
        .iter()
        .filter(|w| w.code == "invalid_utf8_header")
        .collect();
    assert_eq!(hw.len(), 1);
    assert!(hw[0].message.contains(&r[0].id) && hw[0].message.contains("x.fa"));
}

#[test]
fn space_after_gt_and_bare_gt_are_empty_id_errors() {
    for input in [&b"> a\nACGT\n"[..], b">\nACGT\n", b">ok\nAC\n>\nGT\n"] {
        match parse_fasta(input, "x.fa") {
            Err(AwError::Parse { msg, file, .. }) => {
                assert!(msg.contains("empty record id"), "{msg}");
                assert_eq!(file, "x.fa");
            }
            other => panic!("expected Parse for {input:?}, got {other:?}"),
        }
    }
}

#[test]
fn multi_member_gzip_reads_every_member() {
    // bgzip and `cat a.gz b.gz` give several gzip members in one file.
    let dir = tempfile::tempdir().unwrap();
    let gz = dir.path().join("two.fa.gz");
    let mut bytes = Vec::new();
    for part in [&b">a\nACGT\n"[..], b">b\nGGCC\nTT\n"] {
        let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        enc.write_all(part).unwrap();
        bytes.extend(enc.finish().unwrap());
    }
    std::fs::write(&gz, &bytes).unwrap();
    let (r, w) = read_fasta(&gz).unwrap();
    assert_eq!(r.len(), 2);
    assert_eq!((r[0].id.as_str(), &r[0].seq[..]), ("a", &b"ACGT"[..]));
    assert_eq!((r[1].id.as_str(), &r[1].seq[..]), ("b", &b"GGCCTT"[..]));
    assert!(w.is_empty(), "{w:?}");
}

#[test]
fn lone_header_at_eof_is_error() {
    match parse_fasta(b">a\nACGT\n>last", "x") {
        Err(AwError::InvalidInput(m)) => {
            assert!(m.contains("'last'") && m.contains("no residues"), "{m}")
        }
        other => panic!("expected InvalidInput, got {other:?}"),
    }
}

#[test]
fn rna_unknown_maps_to_n() {
    let (r, w) = parse_fasta(b">r\nACGUU#AGU\n", "x").unwrap();
    assert_eq!(r[0].seq, b"ACGUUNAGU");
    assert_eq!(detect_alphabet(&r[0].seq), Alphabet::Rna);
    assert_eq!(codes(&w), ["unknown_residue"]);
    assert!(w[0].message.contains("'N'"), "{}", w[0].message);
}

#[test]
fn utf8_bom_is_stripped_with_warning() {
    let (r, w) = parse_fasta(b"\xEF\xBB\xBF>a\nACGT\n", "bom.fa").unwrap();
    assert_eq!(r[0].id, "a");
    assert_eq!(r[0].seq, b"ACGT");
    assert_eq!(codes(&w), ["utf8_bom"]);
    assert!(w[0].message.contains("bom.fa"), "{}", w[0].message);
    // A BOM-like sequence later in the file is not touched.
    assert!(parse_fasta(b">a\n\xEF\xBB\xBFACGT\n", "x")
        .is_ok_and(|(_, w)| !codes(&w).contains(&"utf8_bom")));
}

#[test]
fn cr_only_line_endings_read_with_warning() {
    let (r, w) = parse_fasta(b">a one\rACGT\rAC\r>b\rGG\r", "mac.fa").unwrap();
    assert_eq!(r.len(), 2);
    assert_eq!(r[0].id, "a");
    assert_eq!(r[0].description, "one");
    assert_eq!(r[0].seq, b"ACGTAC");
    assert_eq!(r[1].seq, b"GG");
    assert_eq!(codes(&w), ["cr_line_endings"]);
    assert!(
        w[0].message.contains("5 carriage return"),
        "{}",
        w[0].message
    );
    // CRLF needs no change and gives no warning.
    let (_, w) = parse_fasta(b">a\r\nACGT\r\n", "x").unwrap();
    assert!(w.is_empty(), "{w:?}");
}
