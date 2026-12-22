//! Output formats and the dpbin tile format: golden snapshots (insta, under
//! `tests/snapshots/`), parse-back, and dpbin round trips.

use alignwave_core::dp::reference;
use alignwave_core::io::{
    assemble_h, read_tile, read_tile_with_meta, write_clustal, write_fasta_aln,
    write_full_matrix_tsv, write_newick, write_pair_plain, write_pair_stats_json, write_stockholm,
    write_submission_xml, write_tile, write_tsv_matrix, SubmissionInfo, TileMeta, DPBIN_MAJOR,
};
use alignwave_core::*;

// ---------- fixtures ----------

fn msa3() -> Msa {
    Msa {
        ids: vec!["seq1".into(), "seq2".into(), "seq3".into()],
        rows: vec![
            b"MKV-LAAGIVALLLAAGCSA".to_vec(),
            b"MKVILAAGLVALL-AAGCTA".to_vec(),
            b"MRV-LSAGIVGLLLAAG-SA".to_vec(),
        ],
    }
}

fn long_msa() -> Msa {
    // 130 columns: three clustal blocks at 60.
    let base = b"ACDEFGHIKLMNPQRSTVWY-";
    let mk = |off: usize| -> Vec<u8> {
        (0..130)
            .map(|k| base[(k * 3 + off * (k % 4)) % 21])
            .collect()
    };
    Msa {
        ids: vec!["a".into(), "b".into(), "c".into()],
        rows: vec![mk(0), mk(1), mk(2)],
    }
}

fn s(w: &dyn Fn(&mut Vec<u8>) -> Result<()>) -> String {
    let mut buf = Vec::new();
    w(&mut buf).unwrap();
    String::from_utf8(buf).unwrap()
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

fn pair_result() -> PairwiseResult {
    let a = rec("alpha", b"HEAGAWGHEE");
    let b = rec("beta", b"PAWHEAE");
    let mut o = PairwiseOptions::defaults(Alphabet::Protein, Mode::Global);
    o.tile = 4;
    o.kernel = KernelKind::Scalar; // the snapshot records the kernel name
    align(
        &a,
        &b,
        &o,
        &|_: &str| Ok(Box::new(MemStore::new()) as Box<dyn CheckpointStore>),
        &NoProgress,
    )
    .unwrap()
}

// ---------- snapshots ----------

#[test]
fn snapshot_fasta_aln() {
    insta::assert_snapshot!("fasta_aln_w10", s(&|w| write_fasta_aln(&msa3(), w, 10)));
    insta::assert_snapshot!("fasta_aln_w60", s(&|w| write_fasta_aln(&msa3(), w, 60)));
    insta::assert_snapshot!(
        "fasta_aln_unwrapped",
        s(&|w| write_fasta_aln(&msa3(), w, 0))
    );
}

#[test]
fn snapshot_clustal() {
    insta::assert_snapshot!("clustal_3seq", s(&|w| write_clustal(&msa3(), w, 60)));
    insta::assert_snapshot!("clustal_blocks", s(&|w| write_clustal(&long_msa(), w, 60)));
    // Several blocks whose conservation lines carry '*', ':' and '.'.
    let text = s(&|w| write_clustal(&msa3(), w, 8));
    let cons: Vec<&str> = text.lines().filter(|l| l.starts_with(' ')).collect();
    assert_eq!(cons.len(), 3, "{text}");
    for sym in ['*', ':', '.'] {
        assert!(cons.iter().any(|l| l.contains(sym)), "{sym} in {text}");
    }
    insta::assert_snapshot!("clustal_blocks_symbols", text);
}

#[test]
fn snapshot_stockholm() {
    let m = msa3();
    let cons = msa::consensus(&m);
    let out = s(&|w| write_stockholm(&m, &cons, w));
    assert!(out.starts_with("# STOCKHOLM 1.0\n"));
    assert!(out.ends_with("//\n"));
    assert!(out.contains("#=GC seq_cons"));
    insta::assert_snapshot!("stockholm_3seq", out);
}

#[test]
fn snapshot_newick_tsv_stats() {
    insta::assert_snapshot!(
        "newick",
        s(&|w| write_newick("(seq1:0.1,(seq2:0.2,seq3:0.2):0.05);", w))
    );
    // A trailing newline is not doubled.
    assert_eq!(s(&|w| write_newick("(a,b);\n", w)), "(a,b);\n");
    let ids: Vec<String> = vec!["seq1".into(), "seq2".into(), "seq3".into()];
    let m = vec![
        vec![0.0, 0.25, 1.0 / 3.0],
        vec![0.25, 0.0, 12.5],
        vec![1.0 / 3.0, 12.5, 0.0],
    ];
    let out = s(&|w| write_tsv_matrix(&ids, &m, w));
    assert!(out.lines().all(|l| l.split('\t').count() == 4));
    insta::assert_snapshot!("tsv_matrix", out);
    // Full precision: parses back exactly.
    let cell: f64 = out
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .nth(3)
        .unwrap()
        .parse()
        .unwrap();
    assert_eq!(cell, 1.0 / 3.0);
}

#[test]
fn snapshot_pair_outputs() {
    let r = pair_result();
    insta::assert_snapshot!(
        "pair_plain_w60",
        s(&|w| write_pair_plain(&r, ("alpha", "beta"), w, 60))
    );
    insta::assert_snapshot!(
        "pair_plain_w5",
        s(&|w| write_pair_plain(&r, ("alpha", "beta"), w, 5))
    );
    let json = s(&|w| write_pair_stats_json(&r, w));
    let v: serde_json::Value = serde_json::from_str(&json).unwrap();
    assert_eq!(v["score"].as_f64().unwrap(), r.score);
    // Stable key order: serialising twice gives identical bytes.
    assert_eq!(json, s(&|w| write_pair_stats_json(&r, w)));
    insta::assert_snapshot!("pair_stats_json", json);
}

#[test]
fn snapshot_submission_xml_and_escaping() {
    let info = SubmissionInfo {
        command_line: "alignwave msa in.fa -o out".into(),
        job_id: "job-1".into(),
        sequence_file: "in.fa".into(),
        zip: "out/result.awb".into(),
        sequence_type: "protein".into(),
        iterations: 3,
    };
    insta::assert_snapshot!("submission_xml", s(&|w| write_submission_xml(&info, w)));
    let evil = SubmissionInfo {
        command_line: "a <b> & \"c\" 'd'".into(),
        ..info
    };
    let out = s(&|w| write_submission_xml(&evil, w));
    assert!(
        out.contains("a &lt;b&gt; &amp; &quot;c&quot; &apos;d&apos;"),
        "{out}"
    );
    assert!(!out.contains("<b>"));
}

// ---------- clustal parse-back ----------

/// A simple Clustal reader: skips the header, conservation lines and blanks;
/// concatenates blocks per id.
fn parse_clustal(text: &str) -> (Vec<String>, Vec<Vec<u8>>) {
    let mut lines = text.lines();
    assert!(lines.next().unwrap().starts_with("CLUSTAL"));
    let (mut ids, mut rows): (Vec<String>, Vec<Vec<u8>>) = (vec![], vec![]);
    for l in lines {
        if l.trim().is_empty() || l.starts_with(' ') {
            continue; // blank or conservation line
        }
        let mut it = l.split_whitespace();
        let (id, seq) = (it.next().unwrap(), it.next().unwrap());
        match ids.iter().position(|x| x == id) {
            Some(k) => rows[k].extend_from_slice(seq.as_bytes()),
            None => {
                ids.push(id.into());
                rows.push(seq.as_bytes().to_vec());
            }
        }
    }
    (ids, rows)
}

#[test]
fn clustal_parses_back_to_the_same_rows() {
    for (m, block) in [(msa3(), 60), (long_msa(), 60), (long_msa(), 7), (msa3(), 1)] {
        let text = s(&|w| write_clustal(&m, w, block));
        let (ids, rows) = parse_clustal(&text);
        assert_eq!(ids, m.ids);
        assert_eq!(rows, m.rows);
    }
}

#[test]
fn clustal_conservation_symbols() {
    let m = Msa {
        ids: vec!["x".into(), "y".into(), "z".into()],
        rows: vec![
            b"AASMC-A".to_vec(),
            b"ATTML-A".to_vec(),
            b"AGNIV-W".to_vec(),
        ],
    };
    let text = s(&|w| write_clustal(&m, w, 60));
    let cons = text.lines().find(|l| l.starts_with(' ')).unwrap();
    // col0 AAA '*'; col1 A,T,G in no group ' '; col2 S,T,N weak STNK '.';
    // col3 M,M,I strong MILV ':'; col4 C,L,V none; col5 all gaps; col6 A,A,W.
    let sym: String = cons.chars().skip(cons.chars().count() - 7).collect();
    assert_eq!(sym, "* .:   ");
}

// ---------- full matrix ----------

fn forward(
    mode: Mode,
    gaps: GapModel,
    a: &[u8],
    b: &[u8],
    tile: usize,
    store: &dyn CheckpointStore,
) -> (Vec<i32>, usize, usize) {
    let mat = SubstMatrix::builtin("BLOSUM62").unwrap();
    let rs = ResidueScorer::new(a, b, &mat);
    let ls = LcsScorer::new(a, b);
    let sc: &dyn CellScorer = if mode == Mode::Lcs { &ls } else { &rs };
    let p = DpProblem {
        mode,
        gaps,
        scorer: sc,
        kernel: KernelKind::Scalar,
    };
    let sum = run_forward(
        &p,
        TileGrid {
            m: a.len(),
            n: b.len(),
            tile,
        },
        store,
        &NoProgress,
    )
    .unwrap();
    let fm = assemble_h(&p, &sum, store).unwrap();
    let (rh, _, _) = reference::full_matrices(mode, gaps, sc);
    assert_eq!((fm.rows, fm.cols), (a.len() + 1, b.len() + 1));
    assert_eq!(fm.h, rh, "{mode:?} tile {tile}");
    (fm.h, fm.rows, fm.cols)
}

#[test]
fn full_matrix_matches_reference_and_text_layout() {
    let a = b"HEAGAWGHEE";
    let b = b"PAWHEAE";
    let gaps = GapModel {
        open: -20,
        extend: -4,
    };
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs] {
        let g = if mode == Mode::Lcs {
            GapModel { open: 0, extend: 0 }
        } else {
            gaps
        };
        for tile in [1, 3, 16] {
            forward(mode, g, a, b, tile, &MemStore::new());
        }
    }
    // Text layout: tab separated, reported units, shortest Display.
    let fm = FullMatrix {
        rows: 2,
        cols: 3,
        h: vec![0, -20, -24, -20, 10, 14],
    };
    let out = s(&|w| write_full_matrix_tsv(&fm, w));
    assert_eq!(out, "0\t-5\t-6\n-5\t2.5\t3.5\n");
}

#[test]
fn full_matrix_too_large_is_invalid_input() {
    let fm = FullMatrix {
        rows: 2001,
        cols: 2000,
        h: vec![],
    };
    let mut buf = Vec::new();
    assert!(matches!(
        write_full_matrix_tsv(&fm, &mut buf),
        Err(AwError::InvalidInput(_))
    ));
    let fm = FullMatrix {
        rows: 2,
        cols: 2,
        h: vec![0; 3],
    };
    assert!(matches!(
        write_full_matrix_tsv(&fm, &mut buf),
        Err(AwError::InvalidInput(_))
    ));
}

#[test]
fn snapshot_full_matrix() {
    let a = b"GATTACA";
    let b = b"GCATGCA";
    let gaps = GapModel {
        open: -20,
        extend: -4,
    };
    let (h, rows, cols) = forward(Mode::Global, gaps, a, b, 3, &MemStore::new());
    let out = s(&|w| {
        write_full_matrix_tsv(
            &FullMatrix {
                rows,
                cols,
                h: h.clone(),
            },
            w,
        )
    });
    insta::assert_snapshot!("full_matrix_global", out);
}

// ---------- dpbin ----------

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn i32(&mut self) -> i32 {
        self.next() as i32 - (1 << 30)
    }
}

fn random_tile(rng: &mut Lcg) -> (TileCoords, TileResult) {
    let h = 1 + rng.next() as usize % 40;
    let w = 1 + rng.next() as usize % 40;
    let r0 = rng.next() as usize % 1000;
    let c0 = rng.next() as usize % 1000;
    let t = TileCoords {
        ti: rng.next() as usize % 9,
        tj: rng.next() as usize % 9,
        r0,
        r1: r0 + h,
        c0,
        c1: c0 + w,
    };
    let b = |len: usize, rng: &mut Lcg| Boundary {
        h: (0..len).map(|_| rng.i32()).collect(),
        e: (0..len).map(|_| rng.i32()).collect(),
        f: (0..len).map(|_| rng.i32()).collect(),
    };
    let bottom = b(w + 1, rng);
    let right = b(h, rng);
    let lod = (0..h.min(16) * w.min(16)).map(|_| rng.i32()).collect();
    (
        t,
        TileResult {
            bottom,
            right,
            best: (rng.i32(), r0 + 1, c0 + 1),
            lod,
        },
    )
}

#[test]
fn dpbin_round_trips_random_tiles_in_every_mode() {
    let mut rng = Lcg(42);
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs] {
        for _ in 0..50 {
            let (t, r) = random_tile(&mut rng);
            let meta = TileMeta {
                mode,
                gaps: GapModel {
                    open: -20,
                    extend: -4,
                },
            };
            let mut buf = Vec::new();
            write_tile(&mut buf, &meta, &t, &r).unwrap();
            assert_eq!(&buf[..4], b"AWDP");
            assert_eq!(u16::from_le_bytes([buf[4], buf[5]]), 1);
            assert_eq!(u16::from_le_bytes([buf[6], buf[7]]), 0);
            let (t2, r2) = read_tile(&mut &buf[..]).unwrap();
            assert_eq!((t2, &r2), (t, &r));
            let (m2, t3, r3) = read_tile_with_meta(&mut &buf[..]).unwrap();
            assert_eq!((m2, t3, r3), (meta, t, r));
        }
    }
}

#[test]
fn dir_store_equals_mem_store_in_every_mode() {
    let a = b"MKVILAAGLVALLAAGCTAMKVILAAG";
    let b = b"MRVLSAGIVGLLLAAGSAMRVLSAAG";
    let gaps = GapModel {
        open: -20,
        extend: -4,
    };
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs] {
        let g = if mode == Mode::Lcs {
            GapModel { open: 0, extend: 0 }
        } else {
            gaps
        };
        let tmp = tempfile::tempdir().unwrap();
        let dir = DirStore::new(tmp.path().join("run")).unwrap();
        let mem = MemStore::new();
        let mat = SubstMatrix::builtin("BLOSUM62").unwrap();
        let rs = ResidueScorer::new(a, b, &mat);
        let ls = LcsScorer::new(a, b);
        let sc: &dyn CellScorer = if mode == Mode::Lcs { &ls } else { &rs };
        let p = DpProblem {
            mode,
            gaps: g,
            scorer: sc,
            kernel: KernelKind::Scalar,
        };
        let grid = TileGrid {
            m: a.len(),
            n: b.len(),
            tile: 7,
        };
        let s1 = run_forward(&p, grid, &mem, &NoProgress).unwrap();
        let s2 = run_forward(&p, grid, &dir, &NoProgress).unwrap();
        assert_eq!(s1, s2);
        for ti in 0..grid.tiles_r() {
            for tj in 0..grid.tiles_c() {
                assert_eq!(mem.bottom(ti, tj).unwrap(), dir.bottom(ti, tj).unwrap());
                assert_eq!(mem.right(ti, tj).unwrap(), dir.right(ti, tj).unwrap());
                assert_eq!(mem.lod(ti, tj).unwrap(), dir.lod(ti, tj).unwrap());
                assert_eq!(mem.best(ti, tj).unwrap(), dir.best(ti, tj).unwrap());
            }
        }
        assert_eq!(
            traceback(&p, &s1, &mem).unwrap(),
            traceback(&p, &s2, &dir).unwrap()
        );
        // The header records the run's mode and gaps.
        let bytes = std::fs::read(tmp.path().join("run").join("t_0_0.awdp")).unwrap();
        let (meta, _, _) = read_tile_with_meta(&mut &bytes[..]).unwrap();
        assert_eq!(meta, TileMeta { mode, gaps: g });
    }
}

fn sample_bytes() -> Vec<u8> {
    let mut rng = Lcg(7);
    let (t, r) = random_tile(&mut rng);
    let mut buf = Vec::new();
    write_tile(
        &mut buf,
        &TileMeta {
            mode: Mode::Local,
            gaps: GapModel {
                open: -20,
                extend: -4,
            },
        },
        &t,
        &r,
    )
    .unwrap();
    buf
}

#[test]
fn dpbin_rejects_other_major_versions() {
    let mut buf = sample_bytes();
    assert_eq!(DPBIN_MAJOR, 1);
    buf[4..6].copy_from_slice(&2u16.to_le_bytes());
    assert!(matches!(
        read_tile(&mut &buf[..]),
        Err(AwError::Unsupported(_))
    ));
    buf[4..6].copy_from_slice(&0u16.to_le_bytes());
    assert!(matches!(
        read_tile(&mut &buf[..]),
        Err(AwError::Unsupported(_))
    ));
}

#[test]
fn dpbin_corrupt_input_is_store_error_never_a_panic() {
    let good = sample_bytes();
    // Every truncation.
    for len in 0..good.len() {
        match read_tile(&mut &good[..len]) {
            Err(AwError::Store(_)) => {}
            other => panic!("len {len}: {other:?}"),
        }
    }
    // Bad magic.
    let mut bad = good.clone();
    bad[0] = b'X';
    assert!(matches!(read_tile(&mut &bad[..]), Err(AwError::Store(_))));
    // Trailing garbage (minor 0).
    let mut bad = good.clone();
    bad.push(0);
    assert!(matches!(read_tile(&mut &bad[..]), Err(AwError::Store(_))));
    // Huge header length.
    let mut bad = good.clone();
    bad[8..12].copy_from_slice(&u32::MAX.to_le_bytes());
    assert!(matches!(read_tile(&mut &bad[..]), Err(AwError::Store(_))));
    // Random byte flips: Ok or Err, never a panic or a huge allocation.
    let mut rng = Lcg(99);
    for _ in 0..3000 {
        let mut bad = good.clone();
        for _ in 0..1 + rng.next() % 4 {
            let k = rng.next() as usize % bad.len();
            bad[k] = rng.next() as u8;
        }
        let _ = read_tile(&mut &bad[..]);
    }
}

// ---------- fix round 1 ----------

fn meta(mode: Mode) -> TileMeta {
    TileMeta {
        mode,
        gaps: GapModel {
            open: -20,
            extend: -4,
        },
    }
}

#[test]
fn dir_store_put_without_meta_fails_closed() {
    let tmp = tempfile::tempdir().unwrap();
    let run = tmp.path().join("run");
    let dir = DirStore::new(run.clone()).unwrap();
    let (t, r) = random_tile(&mut Lcg(3));
    match dir.put(t, &r) {
        Err(AwError::Store(m)) => assert!(m.contains("set_meta not called before put"), "{m}"),
        other => panic!("{other:?}"),
    }
    assert_eq!(
        std::fs::read_dir(&run).unwrap().count(),
        0,
        "no file, no .tmp"
    );
}

#[test]
fn dir_store_load_with_mismatched_meta_is_store_error() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = DirStore::new(tmp.path().join("run")).unwrap();
    let (t, r) = random_tile(&mut Lcg(4));
    dir.set_meta(meta(Mode::Global));
    dir.put(t, &r).unwrap();
    assert!(dir.best(t.ti, t.tj).is_ok());
    dir.set_meta(meta(Mode::Local));
    assert!(matches!(dir.best(t.ti, t.tj), Err(AwError::Store(_))));
    dir.set_meta(TileMeta {
        mode: Mode::Global,
        gaps: GapModel {
            open: -24,
            extend: -4,
        },
    });
    assert!(matches!(dir.bottom(t.ti, t.tj), Err(AwError::Store(_))));
    // A fresh store over the same directory has no meta set: accepts.
    let fresh = DirStore::new(tmp.path().join("run")).unwrap();
    assert!(fresh.best(t.ti, t.tj).is_ok());
}

#[test]
fn clustal_nucleotide_alignments_only_get_stars() {
    let m = Msa {
        ids: vec!["x".into(), "y".into()],
        rows: vec![b"ACGTACGT".to_vec(), b"ACCTACGA".to_vec()],
    };
    let text = s(&|w| write_clustal(&m, w, 60));
    let cons = text.lines().find(|l| l.starts_with(' ')).unwrap();
    assert!(
        cons.trim_start().chars().all(|c| c == '*' || c == ' '),
        "{cons:?}"
    );
    assert!(cons.contains('*'));
}

#[test]
fn colliding_cleaned_ids_are_invalid_input() {
    let m = Msa {
        ids: vec!["a b".into(), "a_b".into()],
        rows: vec![b"AC".to_vec(), b"AC".to_vec()],
    };
    for r in [
        write_clustal(&m, &mut Vec::new(), 60),
        write_stockholm(&m, b"AC", &mut Vec::new()),
    ] {
        match r {
            Err(AwError::InvalidInput(msg)) => {
                assert!(msg.contains("a b") && msg.contains("a_b"), "{msg}")
            }
            other => panic!("{other:?}"),
        }
    }
    let ids = vec!["p\tq".to_string(), "p_q".to_string()];
    let mat = vec![vec![0.0, 1.0], vec![1.0, 0.0]];
    assert!(matches!(
        write_tsv_matrix(&ids, &mat, &mut Vec::new()),
        Err(AwError::InvalidInput(_))
    ));
}

#[test]
fn assemble_h_has_its_own_cell_limit() {
    let a = vec![b'A'; 2000];
    let b = vec![b'A'; 2001];
    let mat = SubstMatrix::builtin("EDNAFULL").unwrap();
    let rs = ResidueScorer::new(&a, &b, &mat);
    let p = DpProblem {
        mode: Mode::Global,
        gaps: GapModel {
            open: -20,
            extend: -4,
        },
        scorer: &rs,
        kernel: KernelKind::Scalar,
    };
    // Fabricated summary: assemble_h must refuse before touching the store.
    let sum = ForwardSummary {
        score: 0,
        end: (2000, 2001),
        grid: TileGrid {
            m: 2000,
            n: 2001,
            tile: 256,
        },
        kernel: KernelKind::Scalar,
    };
    assert!(matches!(
        assemble_h(&p, &sum, &MemStore::new()),
        Err(AwError::InvalidInput(_))
    ));
}
