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
