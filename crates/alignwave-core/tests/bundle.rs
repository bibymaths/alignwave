//! The `.awb` result bundle: writer, reader, read-only bundle store, path
//! safety, the outdir tree and the manifest schema.
//!
//! Fixtures are small (two DNA sequences of about 40 residues, an MSA of
//! four 24-residue sequences with explicit gaps) so the debug run stays
//! short; plots are the bulk of the time.

use std::collections::{BTreeMap, BTreeSet};
use std::io::{Cursor, Write};
use std::path::{Path as FsPath, PathBuf};

use alignwave_core::bundle::{
    run_path, write_msa_bundle, write_outdir, write_pairwise_bundle, write_pairwise_bundle_pairs,
    Bundle, BundleBuilder, BundleContents, BundleOptions, BundleWriter, Environment, InputEntry,
    Manifest, ManifestWarning, PairResults, RunEntry, RunStore, RunStores, FORMAT_VERSION,
};
use alignwave_core::io::TileMeta;
use alignwave_core::msa::{run_msa, Builder, MsaOptions};
use alignwave_core::plots::{
    anchor_segments, dp_heatmap_anchored, stitched_mosaic, style, HEATMAP_MAX_BINS,
};
use alignwave_core::*;
use sha2::{Digest, Sha256};

// ---------- fixtures ----------

const A: &[u8] = b"ACGTACGTTAGCCGATAGGCTTACGATCGATCGGATCCAT";
const B: &[u8] = b"ACGTCCGTTAGCGATAGGCTAACGATCGTTCGGATCAT";

fn rec(id: &str, seq: &[u8]) -> SeqRecord {
    SeqRecord {
        id: id.into(),
        description: String::new(),
        original_header: id.into(),
        seq: seq.to_vec(),
        source_file: "test".into(),
    }
}

fn fasta(recs: &[(&str, &[u8])]) -> Vec<u8> {
    let mut out = Vec::new();
    for (id, s) in recs {
        out.extend_from_slice(format!(">{id}\n").as_bytes());
        out.extend_from_slice(s);
        out.push(b'\n');
    }
    out
}

const VIEWER: &[u8] = b"<!DOCTYPE html><title>placeholder viewer</title>";

fn bopts(inputs: Vec<(String, Vec<u8>)>) -> BundleOptions {
    BundleOptions {
        png: false,
        no_inputs: false,
        created_utc: "2026-12-21T00:00:00Z".into(),
        command: "alignwave align a.fa b.fa --mode all".into(),
        input_files: inputs,
        input_warnings: vec![Warning {
            code: "case_folded",
            message: "lower-case residues upper-cased".into(),
        }],
        timings_ms: BTreeMap::from([("align".to_string(), 12u64)]),
        viewer_html: VIEWER.to_vec(),
        bundle_name: "result.awb".into(),
        environment: None,
    }
}

/// A pairwise `all` run (four modes) with a DirStore per run under `dp`.
struct PairRun {
    results: Vec<PairwiseResult>,
    opts: PairwiseOptions,
    a: SeqRecord,
    b: SeqRecord,
}

fn pair_all(dp: &FsPath) -> PairRun {
    let (a, b) = (rec("seqA", A), rec("seqB", B));
    let mut opts = PairwiseOptions::defaults(Alphabet::Dna, Mode::Global);
    opts.tile = 8;
    let mut results = Vec::new();
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs] {
        let o = PairwiseOptions {
            mode,
            gaps: if mode == Mode::Lcs {
                GapModel { open: 0, extend: 0 }
            } else {
                opts.gaps
            },
            ..opts.clone()
        };
        let root = dp.to_path_buf();
        let store_for = move |id: &str| -> Result<Box<dyn CheckpointStore>> {
            Ok(Box::new(DirStore::new(root.join(id))?))
        };
        results.push(align(&a, &b, &o, &store_for, &NoProgress).unwrap());
    }
    PairRun {
        results,
        opts,
        a,
        b,
    }
}

fn pair_stores<'a>(dp: &FsPath, results: &[PairwiseResult]) -> RunStores<'a> {
    let mut s = RunStores::new();
    for r in results {
        s.insert(&r.run_id, RunStore::Dir(dp.join(&r.run_id)));
    }
    s
}

fn pair_inputs() -> Vec<(String, Vec<u8>)> {
    vec![
        ("a.fa".into(), fasta(&[("seqA", A)])),
        ("b.fa".into(), fasta(&[("seqB", B)])),
    ]
}

const MSA_SEQS: [(&str, &[u8]); 4] = [
    ("s1", b"MKTAYIAKQRQISFVKSHFSRQLE"),
    ("s2", b"MKTAYIAKQRQISFVKSHFSRQ"),
    ("s3", b"MKSAYIAKQRQLSFVKSHFSRQLE"),
    ("s4", b"MKTAYLAKQRQISFVKAHFSRQLE"),
];

fn msa_opts() -> MsaOptions {
    let mut o = MsaOptions::new(Alphabet::Protein).unwrap();
    o.gaps = Some(GapModel::new(-10.0, -1.0).unwrap());
    o.refine_rounds = 1;
    o.refine_iters = 2;
    o.tile = 8;
    o.playback = true;
    o.builders = vec![Builder::Progressive, Builder::Library];
    o
}

fn msa_run(dp: &FsPath) -> (alignwave_core::msa::MsaResult, MsaOptions) {
    let seqs: Vec<SeqRecord> = MSA_SEQS.iter().map(|(i, s)| rec(i, s)).collect();
    let opts = msa_opts();
    let root = dp.to_path_buf();
    let store_for = move |id: &str| -> Result<Box<dyn CheckpointStore>> {
        Ok(Box::new(DirStore::new(root.join(id))?))
    };
    let r = run_msa(seqs, &opts, &store_for, &NoProgress).unwrap();
    (r, opts)
}

fn names(b: &Bundle) -> BTreeSet<String> {
    b.files().map(str::to_string).collect()
}

fn has_prefix(set: &BTreeSet<String>, p: &str) -> bool {
    set.iter().any(|n| n.starts_with(p))
}

fn assert_has(set: &BTreeSet<String>, path: &str) {
    assert!(set.contains(path), "missing {path}; have {set:#?}");
}

// ---------- brief: manifest round trip and spec §7 paths ----------

#[test]
fn msa_bundle_has_every_spec_path_and_round_trips_manifest() {
    let tmp = tempfile::tempdir().unwrap();
    let dp = tmp.path().join("dp");
    let (r, opts) = msa_run(&dp);
    let mut stores = RunStores::new();
    for s in &r.steps {
        stores.insert(&s.run_id, RunStore::Dir(dp.join(&s.run_id)));
    }
    let bo = BundleOptions {
        command: "alignwave msa in.fa --bundle result.awb".into(),
        input_files: vec![("in.fa".into(), fasta(&MSA_SEQS))],
        ..bopts(vec![])
    };
    let contents = write_msa_bundle(&r, &opts, &stores, &bo).unwrap();
    let zip = contents.to_zip().unwrap();
    let b = Bundle::open(&zip).unwrap();
    assert_eq!(b.manifest(), &contents.manifest);
    let n = names(&b);
    for p in [
        "manifest.json",
        "viewer.html",
        "inputs/in.fa",
        "alignment/msa.fasta",
        "alignment/msa.aln",
        "alignment/msa.sto",
        "tree/guide_tree.nwk",
        "matrices/percent_identity.tsv",
        "matrices/distances.tsv",
        "report/summary.json",
        "report/consensus.fasta",
        "report/conservation.tsv",
        "report/builder_scores.tsv",
        "report/refine_trace.tsv",
        "report/merge_steps.tsv",
        "report/submission.xml",
        "plots/identity_heatmap.pdf",
        "plots/identity_heatmap.svg",
        "plots/dendrogram.pdf",
        "plots/conservation.svg",
        "plots/builder_comparison.pdf",
        "plots/refine_trace.svg",
    ] {
        assert_has(&n, p);
    }
    assert!(!has_prefix(&n, "plots/") || !n.iter().any(|p| p.ends_with(".png")));
    for s in &r.steps {
        assert!(
            has_prefix(&n, &format!("{}/", run_path(&s.run_id))),
            "no tiles for {}",
            s.run_id
        );
    }
    assert_eq!(b.file("viewer.html").unwrap(), VIEWER);
    let m = b.manifest();
    assert_eq!(m.format_version, FORMAT_VERSION);
    assert_eq!(m.score_scale, 4);
    assert_eq!(m.seeds, vec![opts.seed]);
    assert_eq!(m.created_utc, "2026-12-21T00:00:00Z");
    assert_eq!(m.tool_version, env!("CARGO_PKG_VERSION"));
    assert_eq!(m.runs.len(), r.steps.len());
    for (e, s) in m.runs.iter().zip(&r.steps) {
        assert_eq!(e.run_id, s.run_id);
        assert_eq!(e.kind, "merge");
        assert_eq!((e.m, e.n, e.tile), (s.left_len, s.right_len, 8));
        assert_eq!(e.mode, "global");
    }
    assert_eq!(m.inputs[0].records, 4);
    // The submission XML comes from this run, not upstream's fixed values.
    let xml = String::from_utf8(b.file("report/submission.xml").unwrap()).unwrap();
    assert!(
        xml.contains("alignwave msa in.fa --bundle result.awb"),
        "{xml}"
    );
    assert!(
        xml.contains("<int>1</int>"),
        "iterations = refine_rounds: {xml}"
    );
    assert!(xml.contains("<string>protein</string>"), "{xml}");
    assert!(xml.contains("file:result.awb"), "{xml}");
    let aln = String::from_utf8(b.file("alignment/msa.fasta").unwrap()).unwrap();
    assert!(aln.starts_with(">s1\n"), "{aln}");
    assert_eq!(m.kernel, r.kernel.name());
    assert!(!m
        .warnings
        .iter()
        .any(|w| w.code == "dp_tiles_skipped_no_store"));
    // Without stores: no tiles, one warning per merge naming it.
    let mut on = opts.clone();
    on.playback = true;
    let c2 = write_msa_bundle(&r, &on, &RunStores::new(), &bo).unwrap();
    assert!(!c2.paths().iter().any(|p| p.starts_with("dp/")));
    // Without playback nothing was asked for: no tiles and no warning.
    let mut off = opts.clone();
    off.playback = false;
    let c3 = write_msa_bundle(&r, &off, &RunStores::new(), &bo).unwrap();
    assert!(!c3
        .manifest
        .warnings
        .iter()
        .any(|w| w.code == "dp_tiles_skipped_no_store"));
    let skipped: Vec<&str> = c2
        .manifest
        .warnings
        .iter()
        .filter(|w| w.code == "dp_tiles_skipped_no_store")
        .map(|w| w.run_id.as_deref().unwrap())
        .collect();
    assert_eq!(
        skipped,
        r.steps
            .iter()
            .map(|s| s.run_id.as_str())
            .collect::<Vec<_>>()
    );
}

#[test]
fn msa_bundle_gap_grid_has_reference_and_self_scores() {
    let seqs: Vec<SeqRecord> = MSA_SEQS.iter().map(|(i, s)| rec(i, s)).collect();
    let mut opts = msa_opts();
    opts.gaps = None;
    opts.playback = false;
    opts.refine_rounds = 0;
    opts.builders = vec![Builder::Progressive];
    let mem = |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
    let r = run_msa(seqs, &opts, &mem, &NoProgress).unwrap();
    let g = r.grid.as_ref().unwrap();
    let c = write_msa_bundle(&r, &opts, &RunStores::new(), &bopts(vec![])).unwrap();
    let b = Bundle::open(&c.to_zip().unwrap()).unwrap();
    let t = String::from_utf8(b.file("report/gap_grid.tsv").unwrap()).unwrap();
    let mut lines = t.lines();
    assert_eq!(
        lines.next().unwrap(),
        "# sp_ref: SP under reference gaps open -11, extend -1 (selection score); \
         sp_self: SP under the point's own gaps"
    );
    assert_eq!(
        lines.next().unwrap(),
        "gap_open\tgap_extend\tsp_ref\tsp_self"
    );
    let rows: Vec<&str> = lines.collect();
    assert_eq!(rows.len(), g.open.len() * g.extend.len());
    // Row order: open outer, extend inner; skipped points are NA in both.
    let f = |v: i64| {
        if v == i64::MIN {
            "NA".to_string()
        } else {
            from_units(v).to_string()
        }
    };
    for (k, row) in rows.iter().enumerate() {
        let (o, e) = (k / g.extend.len(), k % g.extend.len());
        assert_eq!(
            *row,
            format!(
                "{}\t{}\t{}\t{}",
                g.open[o],
                g.extend[e],
                f(g.sp_ref[o][e]),
                f(g.sp_self[o][e])
            )
        );
    }
    let sum: serde_json::Value =
        serde_json::from_slice(&b.file("report/summary.json").unwrap()).unwrap();
    assert_eq!(
        sum["gap_search_ref_gaps"],
        serde_json::json!({"open": -11.0, "extend": -1.0})
    );
    assert!(b.manifest().options["ref_gaps"].is_null());
    assert!(b.file("plots/gap_grid.svg").is_some());
}

#[test]
fn pairwise_all_bundle_has_every_spec_path() {
    let tmp = tempfile::tempdir().unwrap();
    let dp = tmp.path().join("dp");
    let run = pair_all(&dp);
    let stores = pair_stores(&dp, &run.results);
    let bo = BundleOptions {
        png: true,
        ..bopts(pair_inputs())
    };
    let contents =
        write_pairwise_bundle(&run.results, &run.a, &run.b, &run.opts, &stores, &bo).unwrap();
    let zip = contents.to_zip().unwrap();
    let b = Bundle::open(&zip).unwrap();
    assert_eq!(b.manifest(), &contents.manifest);
    let n = names(&b);
    for p in [
        "manifest.json",
        "viewer.html",
        "inputs/a.fa",
        "inputs/b.fa",
        "alignment/stats.tsv",
        "report/summary.json",
        "report/conserved_blocks.tsv",
        "plots/blocks_comparison.pdf",
        "plots/method_comparison.svg",
    ] {
        assert_has(&n, p);
    }
    for r in &run.results {
        let id = &r.run_id;
        for p in [
            format!("alignment/{id}.fasta"),
            format!("alignment/{id}.stats.json"),
            format!("dp/{id}/h.tsv"),
            format!("dp/{id}/traceback.tsv"),
            format!("report/{id}.support.tsv"),
            format!("report/{id}.substitution.tsv"),
            format!("dp/{id}/t_0_0.awdp"),
            format!("plots/dp_heatmap_{}_{id}.pdf", r.mode.name()),
            format!("plots/dp_heatmap_{}_{id}.svg", r.mode.name()),
            format!("plots/dp_heatmap_{}_{id}.png", r.mode.name()),
            format!("plots/residue_support_{id}.pdf"),
            format!("plots/residue_support_{id}.svg"),
            format!("plots/residue_support_{id}.png"),
            format!("plots/substitution_heatmap_{id}.pdf"),
            format!("plots/substitution_heatmap_{id}.svg"),
        ] {
            assert_has(&n, &p);
        }
        // Plain alignment: upstream's layout, one line per row (width 0).
        let plain = String::from_utf8(b.file(&format!("alignment/{id}.fasta")).unwrap()).unwrap();
        let want = format!(
            ">seqA\n{}\n>seqB\n{}\n",
            String::from_utf8_lossy(&r.aligned_a),
            String::from_utf8_lossy(&r.aligned_b)
        );
        assert_eq!(plain, want);
    }
    // No MSA tree for a pairwise bundle, and no matrices/ (R65: dp/).
    assert!(!has_prefix(&n, "tree/"));
    assert!(!has_prefix(&n, "matrices/"));
    // Inputs are copied byte for byte.
    assert_eq!(b.file("inputs/a.fa").unwrap(), fasta(&[("seqA", A)]));
    assert_eq!(b.file("inputs/b.fa").unwrap(), fasta(&[("seqB", B)]));
    // dp/<id>/h.tsv equals the reference H of every mode.
    for r in &run.results {
        let tsv = String::from_utf8(b.file(&format!("dp/{}/h.tsv", r.run_id)).unwrap()).unwrap();
        let got: Vec<f64> = tsv
            .lines()
            .flat_map(|l| l.split('\t').map(|v| v.parse::<f64>().unwrap()))
            .collect();
        let m = SubstMatrix::builtin("EDNAFULL").unwrap();
        let (rs, ls) = (ResidueScorer::new(A, B, &m), LcsScorer::new(A, B));
        let sc: &dyn CellScorer = if r.mode == Mode::Lcs { &ls } else { &rs };
        let (h, _, _) = alignwave_core::dp::reference::full_matrices(r.mode, r.gaps, sc);
        let want: Vec<f64> = h.iter().map(|&v| v as f64 / 4.0).collect();
        assert_eq!(got, want, "{:?}", r.mode);
        assert_eq!(tsv.lines().count(), A.len() + 1);
    }
    let m = b.manifest();
    assert_eq!(m.runs.len(), 4);
    assert!(m.runs.iter().all(|e| e.kind == "pair" && e.tile == 8));
    assert_eq!((m.runs[0].m, m.runs[0].n), (A.len(), B.len()));
    assert_eq!(
        m.runs.iter().map(|e| e.mode.as_str()).collect::<Vec<_>>(),
        ["global", "local", "semiglobal", "lcs"]
    );
    assert!(m.seeds.is_empty());
    assert_eq!(m.kernel, run.results[0].kernel.name());
    assert_eq!(m.timings_ms["align"], 12);
    assert!(m.warnings.iter().any(|w| w.code == "case_folded"));
    let sha = format!("{:x}", Sha256::digest(fasta(&[("seqA", A)])));
    assert_eq!(
        m.inputs[0],
        InputEntry {
            file: "a.fa".into(),
            sha256: sha,
            records: 1
        }
    );
    assert_eq!(m.options["kind"], "pairwise");
    assert_eq!(m.options["tile"], 8);
}

#[test]
fn no_inputs_omits_inputs_but_keeps_hashes() {
    let tmp = tempfile::tempdir().unwrap();
    let dp = tmp.path().join("dp");
    let run = pair_all(&dp);
    let stores = pair_stores(&dp, &run.results[..1]);
    let bo = BundleOptions {
        no_inputs: true,
        ..bopts(pair_inputs())
    };
    let c =
        write_pairwise_bundle(&run.results[..1], &run.a, &run.b, &run.opts, &stores, &bo).unwrap();
    let b = Bundle::open(&c.to_zip().unwrap()).unwrap();
    assert!(!has_prefix(&names(&b), "inputs/"));
    assert_eq!(b.manifest().inputs.len(), 2);
}

#[test]
fn anchored_and_storeless_runs_bundle_with_warnings() {
    let (a, b) = (rec("seqA", A), rec("seqB", B));
    let mut opts = PairwiseOptions::defaults(Alphabet::Dna, Mode::Global);
    opts.tile = 8;
    opts.playback = false; // Hirschberg: no store
    let mem = |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
    let r = align(&a, &b, &opts, &mem, &NoProgress).unwrap();
    let c = write_pairwise_bundle(
        std::slice::from_ref(&r),
        &a,
        &b,
        &opts,
        &RunStores::new(),
        &bopts(pair_inputs()),
    )
    .unwrap();
    let bd = Bundle::open(&c.to_zip().unwrap()).unwrap();
    let n = names(&bd);
    // R65: a small storeless run is recomputed into a MemStore: matrices
    // and heatmap, but no tiles.
    let id = &r.run_id;
    assert_has(&n, &format!("dp/{id}/h.tsv"));
    assert_has(&n, &format!("dp/{id}/traceback.tsv"));
    assert_has(&n, &format!("plots/dp_heatmap_global_{id}.svg"));
    assert!(!n.iter().any(|p| p.ends_with(".awdp")));
    let w: Vec<&ManifestWarning> = bd.manifest().warnings.iter().collect();
    // Playback off: no tiles were asked for, so no warning about them (M5).
    assert!(
        !w.iter().any(|w| w.code == "dp_tiles_skipped_no_store"),
        "{w:?}"
    );
    assert!(!w.iter().any(|w| w.code == "full_matrix_skipped"), "{w:?}");
    assert!(bd.store(id).is_err(), "no tiles: store is an error");
    // Playback on but the store missing: the asked-for tiles are skipped.
    let on = PairwiseOptions {
        playback: true,
        ..opts.clone()
    };
    let c = write_pairwise_bundle(
        std::slice::from_ref(&r),
        &a,
        &b,
        &on,
        &RunStores::new(),
        &bopts(pair_inputs()),
    )
    .unwrap();
    assert!(
        c.manifest
            .warnings
            .iter()
            .any(|w| w.code == "dp_tiles_skipped_no_store"
                && w.run_id.as_deref() == Some(id.as_str())),
        "{:?}",
        c.manifest.warnings
    );

    // An anchored result (forced, with playback): windows and one stitched
    // heatmap (R69).
    let (la, lb, fo, r, tmp) = anchored_fixture();
    let mut stores = RunStores::new();
    for w in &r.windows {
        stores.insert(&w.run_id, RunStore::Dir(tmp.path().join(&w.run_id)));
    }
    let c = write_pairwise_bundle(
        std::slice::from_ref(&r),
        &la,
        &lb,
        &fo,
        &stores,
        &bopts(vec![]),
    )
    .unwrap();
    let m = &c.manifest;
    assert!(
        !r.windows.is_empty(),
        "fixture must anchor: {:?}",
        r.warnings
    );
    assert!(!m
        .warnings
        .iter()
        .any(|w| w.code == "dp_heatmap_skipped_anchored"));
    // A result warning lands in the manifest with its run id.
    assert!(
        m.warnings
            .iter()
            .any(|w| w.code == "anchored_alignment"
                && w.run_id.as_deref() == Some(r.run_id.as_str())),
        "{:?}",
        m.warnings
    );
    assert!(m.runs.iter().any(|e| e.kind == "window"));
    let bd = Bundle::open(&c.to_zip().unwrap()).unwrap();
    let n = names(&bd);
    let id = run_path(&r.run_id).trim_start_matches("dp/").to_string();
    assert_has(&n, &format!("plots/dp_heatmap_global_{id}.pdf"));
    assert_has(&n, &format!("plots/dp_heatmap_global_{id}.svg"));
    for w in &r.windows {
        assert!(has_prefix(&n, &format!("{}/", run_path(&w.run_id))));
    }

    // Without any window store: no heatmap, warning naming the run.
    let c = write_pairwise_bundle(
        std::slice::from_ref(&r),
        &la,
        &lb,
        &fo,
        &RunStores::new(),
        &bopts(vec![]),
    )
    .unwrap();
    assert!(!c.paths().iter().any(|p| p.starts_with("plots/dp_heatmap_")));
    assert!(c
        .manifest
        .warnings
        .iter()
        .any(|w| w.code == "dp_heatmap_skipped_no_store"
            && w.run_id.as_deref() == Some(r.run_id.as_str())));
}

/// Two 400-residue DNA sequences, forced anchoring with playback: window
/// stores under the returned temp dir, by window run id.
fn anchored_fixture() -> (
    SeqRecord,
    SeqRecord,
    PairwiseOptions,
    PairwiseResult,
    tempfile::TempDir,
) {
    let mut fo = PairwiseOptions::defaults(Alphabet::Dna, Mode::Global);
    fo.tile = 8;
    fo.playback = true;
    fo.anchoring = AnchorPolicy::Force;
    let long_a: Vec<u8> = A.iter().cycle().take(400).copied().collect();
    let mut long_b = long_a.clone();
    long_b[100] = b'T';
    long_b[300] = b'G';
    long_b.remove(200);
    let (la, lb) = (rec("la", &long_a), rec("lb", &long_b));
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path().to_path_buf();
    let store_for = move |id: &str| -> Result<Box<dyn CheckpointStore>> {
        Ok(Box::new(DirStore::new(root.join(id))?))
    };
    let r = align(&la, &lb, &fo, &store_for, &NoProgress).unwrap();
    (la, lb, fo, r, tmp)
}

#[test]
fn anchored_heatmap_is_stitched_with_anchor_segments() {
    let (la, lb, fo, r, tmp) = anchored_fixture();
    assert!(r.windows.len() >= 2, "{:?}", r.windows);
    let opened: Vec<DirStore> = r
        .windows
        .iter()
        .map(|w| DirStore::new(tmp.path().join(&w.run_id)).unwrap())
        .collect();
    let refs: Vec<Option<&dyn CheckpointStore>> = opened
        .iter()
        .map(|s| Some(s as &dyn CheckpointStore))
        .collect();
    let (m, n) = (la.seq.len(), lb.seq.len());
    let mo = stitched_mosaic(m, n, &r.windows, &refs).unwrap();
    mo.validate().unwrap();
    assert_eq!((mo.m, mo.n), (m, n));
    assert_eq!(
        (mo.rows, mo.cols),
        (m.min(HEATMAP_MAX_BINS), n.min(HEATMAP_MAX_BINS))
    );
    // A bin is NaN exactly when it overlaps no window; bins inside a
    // window hold that window's (finite) LOD maxima.
    let end = |starts: &[usize], k: usize, len: usize| starts.get(k + 1).map_or(len, |s| s - 1);
    let (mut inside, mut outside) = (0, 0);
    for rr in 0..mo.rows {
        let (r0, r1) = (mo.row_start[rr], end(&mo.row_start, rr, m));
        for cc in 0..mo.cols {
            let (c0, c1) = (mo.col_start[cc], end(&mo.col_start, cc, n));
            let hit = r.windows.iter().any(|w| {
                r0 <= w.a_range.1 && r1 > w.a_range.0 && c0 <= w.b_range.1 && c1 > w.b_range.0
            });
            let v = mo.values[rr * mo.cols + cc];
            if hit {
                inside += 1;
                assert!(v.is_finite(), "bin ({rr},{cc}) in a window is {v}");
            } else {
                outside += 1;
                assert!(v.is_nan(), "bin ({rr},{cc}) outside every window is {v}");
            }
        }
    }
    assert!(inside > 0 && outside > 0);
    // Missing stores leave their window NaN too.
    let none: Vec<Option<&dyn CheckpointStore>> = vec![None; r.windows.len()];
    let blank = stitched_mosaic(m, n, &r.windows, &none).unwrap();
    assert!(blank.values.iter().all(|v| v.is_nan()));
    assert!(stitched_mosaic(m, n, &r.windows, &refs[1..]).is_err());

    // Anchors: the Diag runs of the path outside every window; each is an
    // exact match.
    let anchors = anchor_segments(&r.path, &r.windows);
    assert!(!anchors.is_empty());
    for s in &anchors {
        assert!(s.len > 0);
        assert_eq!(
            la.seq[s.qpos..s.qpos + s.len],
            lb.seq[s.tpos..s.tpos + s.len],
            "{s:?}"
        );
        for w in &r.windows {
            let disjoint = s.qpos + s.len <= w.a_range.0 || s.qpos >= w.a_range.1;
            assert!(disjoint, "anchor {s:?} inside window {w:?}");
        }
    }
    let covered: usize = anchors.iter().map(|s| s.len).sum();
    let in_windows: usize = r.windows.iter().map(|w| w.a_range.1 - w.a_range.0).sum();
    assert!(covered + in_windows <= la.seq.len());

    // The bundle's heatmap draws one segment per anchor (style::ANCHOR)
    // under the path.
    let mut stores = RunStores::new();
    for w in &r.windows {
        stores.insert(&w.run_id, RunStore::Dir(tmp.path().join(&w.run_id)));
    }
    let c = write_pairwise_bundle(
        std::slice::from_ref(&r),
        &la,
        &lb,
        &fo,
        &stores,
        &bopts(vec![]),
    )
    .unwrap();
    let bd = Bundle::open(&c.to_zip().unwrap()).unwrap();
    let id = run_path(&r.run_id).trim_start_matches("dp/").to_string();
    let svg = String::from_utf8(
        bd.file(&format!("plots/dp_heatmap_global_{id}.svg"))
            .unwrap(),
    )
    .unwrap();
    let stroke = format!("stroke=\"{}\"", style::ANCHOR);
    let segs = svg
        .lines()
        .filter(|l| l.starts_with("<line ") && l.contains(&stroke))
        .count();
    assert_eq!(segs, anchors.len(), "{svg}");
    let path_at = svg.find("<polyline").expect("path drawn");
    let last_anchor = svg.rfind(&stroke).unwrap();
    assert!(
        last_anchor < path_at,
        "the path is drawn on top of the anchors"
    );
    // Same picture as the plot function on the stitched mosaic.
    let direct = dp_heatmap_anchored(
        &mo,
        &r.path,
        &anchors,
        Mode::Global,
        &format!("DP matrix ({})", r.run_id),
        &[alignwave_core::plots::PlotFormat::Svg],
    )
    .unwrap();
    assert_eq!(direct.files[0].1, svg.as_bytes());
}

// ---------- MSA merge heatmaps (R69) ----------

fn merge_heatmaps(c: &BundleContents) -> BTreeMap<String, Vec<u8>> {
    c.paths()
        .into_iter()
        .filter(|p| p.starts_with("plots/dp_heatmap_merge_"))
        .map(|p| {
            let b = Bundle::open(&c.to_zip().unwrap())
                .unwrap()
                .file(&p)
                .unwrap();
            (p, b)
        })
        .collect()
}

#[test]
fn msa_bundle_has_one_heatmap_per_merge_from_store_or_recomputed() {
    let tmp = tempfile::tempdir().unwrap();
    let dp = tmp.path().join("dp");
    let mut next = 7u64;
    let mut rnd = move || {
        next = next
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (next >> 33) as usize
    };
    let alpha = b"ACDEFGHIKLMNPQRSTVWY";
    let anc: Vec<u8> = (0..300).map(|_| alpha[rnd() % 20]).collect();
    let seqs: Vec<SeqRecord> = (0..3)
        .map(|k| {
            let s: Vec<u8> = anc
                .iter()
                .skip(k * 4)
                .map(|&c| if rnd() % 6 == 0 { alpha[rnd() % 20] } else { c })
                .collect();
            rec(&format!("s{k}"), &s)
        })
        .collect();
    for builders in [
        vec![Builder::Progressive],
        vec![Builder::FftBanded],
        vec![Builder::Library],
    ] {
        let mut opts = msa_opts();
        opts.builders = builders.clone();
        opts.tile = 16;
        let root = dp.join(builders[0].name());
        let r2 = root.clone();
        let store_for = move |id: &str| -> Result<Box<dyn CheckpointStore>> {
            Ok(Box::new(DirStore::new(r2.join(id))?))
        };
        let r = run_msa(seqs.clone(), &opts, &store_for, &NoProgress).unwrap();
        assert_eq!(r.chosen, builders[0]);
        let mut stores = RunStores::new();
        for s in &r.steps {
            stores.insert(&s.run_id, RunStore::Dir(root.join(&s.run_id)));
        }
        let with = write_msa_bundle(&r, &opts, &stores, &bopts(vec![])).unwrap();
        let without = write_msa_bundle(&r, &opts, &RunStores::new(), &bopts(vec![])).unwrap();
        let hw = merge_heatmaps(&with);
        let mut want = BTreeSet::new();
        for s in &r.steps {
            for ext in ["pdf", "svg"] {
                want.insert(format!("plots/dp_heatmap_merge_{}.{ext}", s.run_id));
            }
        }
        assert_eq!(
            hw.keys().cloned().collect::<BTreeSet<_>>(),
            want,
            "{builders:?}"
        );
        // Recomputed into a MemStore (no stores, small merges): the same
        // pictures, masked tiles included.
        assert_eq!(hw, merge_heatmaps(&without), "{builders:?}");
        assert!(!without
            .manifest
            .warnings
            .iter()
            .any(|w| w.code == "dp_heatmap_skipped_large"));
        if builders[0] == Builder::FftBanded {
            // The band skipped tiles: fewer dp tiles than the full grid.
            let s = &r.steps[0];
            let tiles = with
                .paths()
                .iter()
                .filter(|p| p.starts_with(&format!("{}/", run_path(&s.run_id))))
                .count();
            let full = s.left_len.div_ceil(16) * s.right_len.div_ceil(16);
            assert!(tiles < full, "{tiles} of {full}");
        }
    }
}

#[test]
fn msa_merge_replay_mismatch_skips_that_plot_with_a_warning() {
    let seqs: Vec<SeqRecord> = MSA_SEQS.iter().map(|(i, s)| rec(i, s)).collect();
    let mut opts = msa_opts();
    opts.playback = false;
    let mem = |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
    let r = run_msa(seqs, &opts, &mem, &NoProgress).unwrap();
    assert!(r.steps.len() >= 2);
    let warned = |c: &BundleContents| -> Vec<String> {
        c.manifest
            .warnings
            .iter()
            .filter(|w| w.code == "dp_heatmap_skipped_replay_mismatch")
            .map(|w| w.run_id.clone().unwrap())
            .collect()
    };
    // A recorded score the recompute cannot reproduce: that step only.
    let mut bad = r.clone();
    bad.steps[0].score += 1.0;
    let c = write_msa_bundle(&bad, &opts, &RunStores::new(), &bopts(vec![])).unwrap();
    assert_eq!(warned(&c), vec![bad.steps[0].run_id.clone()]);
    let heat = merge_heatmaps(&c);
    assert!(!heat
        .keys()
        .any(|p| p.contains(&format!("_{}.", bad.steps[0].run_id))));
    for s in &bad.steps[1..] {
        assert!(heat.contains_key(&format!("plots/dp_heatmap_merge_{}.svg", s.run_id)));
    }
    // Steps that do not fit the tree: every recomputed plot is skipped,
    // the bundle is still written.
    let mut bad = r.clone();
    bad.steps[0].left_len += 1;
    let c = write_msa_bundle(&bad, &opts, &RunStores::new(), &bopts(vec![])).unwrap();
    assert_eq!(
        warned(&c),
        bad.steps
            .iter()
            .map(|s| s.run_id.clone())
            .collect::<Vec<_>>()
    );
    assert!(merge_heatmaps(&c).is_empty());
}

#[test]
fn msa_merge_over_the_recompute_limit_is_skipped_with_a_warning() {
    // 2000 x 2000 profiles: (m + 1)(n + 1) = 4 004 001 > 4e6 cells.
    let a: Vec<u8> = b"ACGT".iter().cycle().take(2000).copied().collect();
    let mut b = a.clone();
    b[1000] = b'A';
    let seqs = vec![rec("a", &a), rec("b", &b)];
    let mut opts = MsaOptions::new(Alphabet::Dna).unwrap();
    opts.gaps = Some(GapModel::new(-10.0, -1.0).unwrap());
    opts.builders = vec![Builder::Progressive];
    opts.refine_rounds = 0;
    let mem = |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
    let r = run_msa(seqs, &opts, &mem, &NoProgress).unwrap();
    let c = write_msa_bundle(&r, &opts, &RunStores::new(), &bopts(vec![])).unwrap();
    assert!(!c
        .paths()
        .iter()
        .any(|p| p.starts_with("plots/dp_heatmap_merge_")));
    let w: Vec<&ManifestWarning> = c
        .manifest
        .warnings
        .iter()
        .filter(|w| w.code == "dp_heatmap_skipped_large")
        .collect();
    assert_eq!(w.len(), 1, "{:?}", c.manifest.warnings);
    assert_eq!(w[0].run_id.as_deref(), Some("progressive-m0"));
}

// ---------- brief: the writer whose target directory disappears ----------

#[cfg(unix)]
#[test]
fn writer_target_dir_disappears_leaves_nothing() {
    // Deleted between add calls.
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path().join("out");
    std::fs::create_dir(&dir).unwrap();
    let target = dir.join("r.awb");
    let mut w = BundleWriter::create(&target).unwrap();
    w.add("report/a.txt", b"a").unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    let _ = w.add("report/b.txt", b"b");
    assert!(w.finish(&Manifest::new("", ""), VIEWER).is_err());
    assert!(!target.exists());
    assert!(!dir.join("r.awb.part").exists());

    // Deleted just before finish.
    std::fs::create_dir(&dir).unwrap();
    let mut w = BundleWriter::create(&target).unwrap();
    w.add("report/a.txt", b"a").unwrap();
    assert!(dir.join("r.awb.part").exists());
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(w.finish(&Manifest::new("", ""), VIEWER).is_err());
    assert!(!target.exists());
    assert!(!dir.join("r.awb.part").exists());
}

#[test]
fn writer_renames_part_on_finish_and_deletes_it_on_error() {
    let tmp = tempfile::tempdir().unwrap();
    let target = tmp.path().join("r.awb");
    let part = tmp.path().join("r.awb.part");
    let mut w = BundleWriter::create(&target).unwrap();
    w.add("report/a.txt", b"a").unwrap();
    assert!(part.exists() && !target.exists());
    w.finish(&Manifest::new("cmd", "t"), VIEWER).unwrap();
    assert!(target.exists() && !part.exists());
    let b = Bundle::open(&std::fs::read(&target).unwrap()).unwrap();
    assert_eq!(b.file("report/a.txt").unwrap(), b"a");

    // An invalid path is an error and removes the .part.
    let mut w = BundleWriter::create(&target).unwrap();
    assert!(w.add("../evil", b"x").is_err());
    assert!(!part.exists());
    assert!(w.finish(&Manifest::new("", ""), VIEWER).is_err());
    assert!(!part.exists());
    // Dropped without finish: no .part either.
    let w = BundleWriter::create(&tmp.path().join("d.awb")).unwrap();
    drop(w);
    assert!(!tmp.path().join("d.awb.part").exists());
}

// ---------- R60: recompute and traceback through the bundle store ----------

#[test]
fn bundle_store_recompute_and_traceback_equal_dirstore() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path().join("run");
    let (a, b) = (A, B);
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    for (mode, tile) in [(Mode::Global, 7), (Mode::Local, 8), (Mode::SemiGlobal, 5)] {
        let s = ResidueScorer::new(a, b, &m);
        let p = DpProblem {
            mode,
            gaps: GapModel::new(-5.0, -1.0).unwrap(),
            scorer: &s,
            kernel: KernelKind::Auto,
        };
        let grid = TileGrid {
            m: a.len(),
            n: b.len(),
            tile,
        };
        let _ = std::fs::remove_dir_all(&root);
        let store = DirStore::new(root.clone()).unwrap();
        let sum = run_forward(&p, grid, &store, &NoProgress).unwrap();
        let path = traceback(&p, &sum, &store).unwrap();

        let out = tmp.path().join("t.awb");
        let mut w = BundleWriter::create(&out).unwrap();
        w.add_dir_store("pair-x", &root).unwrap();
        let mut man = Manifest::new("test", "t");
        man.runs.push(RunEntry {
            run_id: "pair-x".into(),
            kind: "pair".into(),
            m: a.len(),
            n: b.len(),
            tile,
            mode: mode.name().into(),
        });
        w.finish(&man, VIEWER).unwrap();
        let bundle = Bundle::open(&std::fs::read(&out).unwrap()).unwrap();
        let bs = bundle.store("pair-x").unwrap();

        for ti in 0..grid.tiles_r() {
            for tj in 0..grid.tiles_c() {
                let want = recompute_tile(&p, &sum, &store, ti, tj).unwrap();
                let got = recompute_tile(&p, &sum, bs.as_ref(), ti, tj).unwrap();
                assert_eq!(got, want, "{mode:?} tile ({ti},{tj})");
                assert_eq!(bs.lod(ti, tj).unwrap(), store.lod(ti, tj).unwrap());
                assert_eq!(bs.best(ti, tj).unwrap(), store.best(ti, tj).unwrap());
            }
        }
        assert_eq!(traceback(&p, &sum, bs.as_ref()).unwrap(), path, "{mode:?}");

        // Read-only, fail-closed meta, unknown runs.
        let t = grid.coords(0, 0);
        let r0 = TileResult {
            bottom: store.bottom(0, 0).unwrap(),
            right: store.right(0, 0).unwrap(),
            best: store.best(0, 0).unwrap(),
            lod: store.lod(0, 0).unwrap(),
        };
        match bs.put(t, &r0) {
            Err(AwError::Store(msg)) => assert_eq!(msg, "read-only bundle store"),
            other => panic!("put: {other:?}"),
        }
        bs.set_meta(TileMeta {
            mode: Mode::Lcs,
            gaps: GapModel { open: 0, extend: 0 },
        });
        assert!(matches!(bs.bottom(0, 0), Err(AwError::Store(_))));
        assert!(bundle.store("no-such-run").is_err());
    }
}

// ---------- R61: path safety ----------

fn raw_zip(names: &[&str]) -> Vec<u8> {
    let mut z = zip::ZipWriter::new(Cursor::new(Vec::new()));
    let o = zip::write::SimpleFileOptions::default();
    let man = serde_json::to_vec(&Manifest::new("", "")).unwrap();
    z.start_file("manifest.json", o).unwrap();
    z.write_all(&man).unwrap();
    for n in names {
        z.start_file(*n, o).unwrap();
        z.write_all(b"x").unwrap();
    }
    z.finish().unwrap().into_inner()
}

#[test]
fn zip_slip_names_are_rejected_on_open_and_on_add() {
    // A clean archive opens.
    let ok = Bundle::open(&raw_zip(&["report/x.txt"])).unwrap();
    assert_eq!(ok.file("report/x.txt").unwrap(), b"x");
    for bad in [
        "../evil.txt",
        "report/../../evil.txt",
        "/etc/evil",
        "report\\evil.txt",
        "C:/evil.txt",
        "C:\\evil.txt",
        "a\0b",
        "a/./b",
        "a//b",
        "./a",
    ] {
        match Bundle::open(&raw_zip(&[bad])) {
            Err(AwError::InvalidInput(_)) => {}
            other => panic!("{bad}: {:?}", other.map(|_| ())),
        }
        let mut bb = BundleBuilder::new();
        assert!(
            matches!(bb.add(bad, b"x"), Err(AwError::InvalidInput(_))),
            "{bad}"
        );
    }
    // A `../` directory entry.
    let mut z = zip::ZipWriter::new(Cursor::new(Vec::new()));
    let o = zip::write::SimpleFileOptions::default();
    z.start_file("manifest.json", o).unwrap();
    z.write_all(&serde_json::to_vec(&Manifest::new("", "")).unwrap())
        .unwrap();
    z.add_directory("../", o).unwrap();
    let bytes = z.finish().unwrap().into_inner();
    assert!(matches!(
        Bundle::open(&bytes),
        Err(AwError::InvalidInput(_))
    ));
    let mut bb = BundleBuilder::new();
    assert!(bb.add("manifest.json", b"{}").is_err(), "reserved name");
    bb.add("report/a.txt", b"a").unwrap();
    assert!(bb.add("report/a.txt", b"a").is_err(), "duplicate path");
}

#[test]
fn add_dir_store_copies_only_awdp_tiles() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path().join("run");
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    let s = ResidueScorer::new(A, B, &m);
    let p = DpProblem {
        mode: Mode::Global,
        gaps: GapModel::new(-5.0, -1.0).unwrap(),
        scorer: &s,
        kernel: KernelKind::Auto,
    };
    let grid = TileGrid {
        m: A.len(),
        n: B.len(),
        tile: 16,
    };
    let store = DirStore::new(root.clone()).unwrap();
    run_forward(&p, grid, &store, &NoProgress).unwrap();
    std::fs::write(root.join("t_0_0.awdp.tmp"), b"partial").unwrap();
    std::fs::write(root.join("notes.txt"), b"stray").unwrap();
    std::fs::create_dir(root.join("sub.awdp")).unwrap();
    let mut bb = BundleBuilder::new();
    bb.add_dir_store("pair-x", &root).unwrap();
    let zip = bb
        .finish(&Manifest::new("", ""), VIEWER)
        .unwrap()
        .into_inner();
    let b = Bundle::open(&zip).unwrap();
    let tiles: Vec<String> = names(&b)
        .into_iter()
        .filter(|n| n.starts_with("dp/"))
        .collect();
    assert_eq!(tiles.len(), grid.tile_count(), "{tiles:?}");
    assert!(tiles
        .iter()
        .all(|n| n.starts_with("dp/pair-x/t_") && n.ends_with(".awdp")));
    for ti in 0..grid.tiles_r() {
        for tj in 0..grid.tiles_c() {
            let want = std::fs::read(root.join(format!("t_{ti}_{tj}.awdp"))).unwrap();
            assert_eq!(
                b.file(&format!("dp/pair-x/t_{ti}_{tj}.awdp")).unwrap(),
                want
            );
        }
    }
}

#[test]
fn run_ids_colliding_after_sanitising_are_invalid_input() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path().join("run");
    std::fs::create_dir(&root).unwrap();
    assert_eq!(run_path("pair-global-a-b"), "dp/pair-global-a-b");
    assert_ne!(run_path(".."), "dp/..");
    let mut bb = BundleBuilder::new();
    bb.add_dir_store("x/y", &root).unwrap();
    match bb.add_dir_store("x_y", &root) {
        Err(AwError::InvalidInput(msg)) => {
            assert!(msg.contains("'x/y'") && msg.contains("'x_y'"), "{msg}")
        }
        other => panic!("{other:?}"),
    }
    // The same run id twice is rejected too.
    assert!(bb.add_dir_store("x/y", &root).is_err());

    // Through the assembler: '_' against an unsafe character (' ').
    let dp = tmp.path().join("dp");
    let run = pair_all(&dp);
    let stores = RunStores::new();
    let mut r3 = run.results[0].clone();
    r3.run_id = run.results[0].run_id.replace('-', "_");
    let mut r4 = run.results[1].clone();
    r4.run_id = run.results[0].run_id.replace('-', " ");
    match write_pairwise_bundle(
        &[r3, r4],
        &run.a,
        &run.b,
        &run.opts,
        &stores,
        &bopts(vec![]),
    ) {
        Err(AwError::InvalidInput(msg)) => assert!(msg.contains("collide"), "{msg}"),
        other => panic!("{:?}", other.map(|_| ())),
    }
}

// ---------- write_outdir: the same tree as the zip ----------

fn walk(dir: &FsPath, base: &FsPath, out: &mut BTreeMap<String, Vec<u8>>) {
    for e in std::fs::read_dir(dir).unwrap() {
        let p: PathBuf = e.unwrap().path();
        if p.is_dir() {
            walk(&p, base, out);
        } else {
            let rel = p.strip_prefix(base).unwrap();
            let rel = rel
                .components()
                .map(|c| c.as_os_str().to_str().unwrap())
                .collect::<Vec<_>>()
                .join("/");
            out.insert(rel, std::fs::read(&p).unwrap());
        }
    }
}

fn zip_tree(c: &BundleContents) -> BTreeMap<String, Vec<u8>> {
    let b = Bundle::open(&c.to_zip().unwrap()).unwrap();
    names(&b)
        .into_iter()
        .map(|n| {
            let v = b.file(&n).unwrap();
            (n, v)
        })
        .collect()
}

#[test]
fn outdir_and_zip_trees_are_equal() {
    let tmp = tempfile::tempdir().unwrap();
    let dp = tmp.path().join("dp");
    let run = pair_all(&dp);
    let stores = pair_stores(&dp, &run.results[..2]);
    let c = write_pairwise_bundle(
        &run.results[..2],
        &run.a,
        &run.b,
        &run.opts,
        &stores,
        &bopts(pair_inputs()),
    )
    .unwrap();
    let out = tmp.path().join("outdir");
    write_outdir(&c, &out).unwrap();
    let mut disk = BTreeMap::new();
    walk(&out, &out, &mut disk);
    let zipped = zip_tree(&c);
    assert_eq!(
        disk.keys().collect::<Vec<_>>(),
        zipped.keys().collect::<Vec<_>>()
    );
    assert_eq!(disk, zipped);
    let mut paths = c.paths();
    paths.sort();
    assert_eq!(paths, zipped.keys().cloned().collect::<Vec<_>>());
    // The bundle is deterministic: the same contents give the same bytes.
    assert_eq!(c.to_zip().unwrap(), c.to_zip().unwrap());
}

// ---------- manifest schema ----------

#[test]
fn manifest_serde_round_trip_with_stable_snake_case_fields() {
    let mut m = Manifest::new("alignwave msa in.fa", "2026-12-21T00:00:00Z");
    m.options = serde_json::json!({"kind": "msa", "tile": 8});
    m.seeds = vec![42];
    m.inputs.push(InputEntry {
        file: "in.fa".into(),
        sha256: "00".repeat(32),
        records: 3,
    });
    m.warnings.push(ManifestWarning {
        code: "gap_search".into(),
        message: "m".into(),
        run_id: None,
    });
    m.warnings.push(ManifestWarning {
        code: "anchoring_fallback".into(),
        message: "m".into(),
        run_id: Some("pair-global-a-b".into()),
    });
    m.timings_ms.insert("msa".into(), 5);
    m.kernel = "scalar".into();
    m.runs.push(RunEntry {
        run_id: "progressive-m0".into(),
        kind: "merge".into(),
        m: 3,
        n: 4,
        tile: 8,
        mode: "global".into(),
    });
    let json = serde_json::to_string(&m).unwrap();
    let back: Manifest = serde_json::from_str(&json).unwrap();
    assert_eq!(back, m);
    let v: serde_json::Value = serde_json::from_str(&json).unwrap();
    let keys: Vec<&str> = v.as_object().unwrap().keys().map(String::as_str).collect();
    assert_eq!(
        keys,
        [
            "command",
            "created_utc",
            "format_version",
            "git_hash",
            "inputs",
            "kernel",
            "options",
            "runs",
            "score_scale",
            "seeds",
            "timings_ms",
            "tool_version",
            "warnings"
        ]
    );
    let run: Vec<&str> = v["runs"][0]
        .as_object()
        .unwrap()
        .keys()
        .map(String::as_str)
        .collect();
    assert_eq!(run, ["kind", "m", "mode", "n", "run_id", "tile"]);
    let inp: Vec<&str> = v["inputs"][0]
        .as_object()
        .unwrap()
        .keys()
        .map(String::as_str)
        .collect();
    assert_eq!(inp, ["file", "records", "sha256"]);
    // run_id is omitted when absent.
    assert!(v["warnings"][0].get("run_id").is_none());
    assert_eq!(v["warnings"][1]["run_id"], "pair-global-a-b");
    assert_eq!(v["format_version"], 1);
    assert_eq!(v["score_scale"], 4);
    // Unknown future fields are ignored; another format version is not.
    let mut extra = v.clone();
    extra["future_field"] = serde_json::json!(true);
    let back: Manifest = serde_json::from_value(extra).unwrap();
    assert_eq!(back, m);
    let mut v2 = v.clone();
    v2["format_version"] = serde_json::json!(2);
    let mut z = zip::ZipWriter::new(Cursor::new(Vec::new()));
    z.start_file("manifest.json", zip::write::SimpleFileOptions::default())
        .unwrap();
    z.write_all(&serde_json::to_vec(&v2).unwrap()).unwrap();
    let bytes = z.finish().unwrap().into_inner();
    assert!(matches!(Bundle::open(&bytes), Err(AwError::Unsupported(_))));
}

#[test]
fn manifest_environment_round_trips_and_is_optional() {
    let mut m = Manifest::new("alignwave align a.fa b.fa", "2026-12-21T00:00:00Z");
    // An older bundle (no `environment`) still reads, as None, and writes
    // no key.
    let v: serde_json::Value = serde_json::from_slice(&m.to_json().unwrap()).unwrap();
    assert!(v.get("environment").is_none());
    assert_eq!(
        Manifest::from_json(&m.to_json().unwrap())
            .unwrap()
            .environment,
        None
    );
    // The committed CLI bundle from before `environment` (the wasm tests'
    // fixture) still opens, with no environment.
    let old = Bundle::open(include_bytes!("../../alignwave-wasm/tests/data/small.awb")).unwrap();
    assert_eq!(old.manifest().environment, None);
    assert!(!String::from_utf8(old.file("manifest.json").unwrap())
        .unwrap()
        .contains("environment"));
    // A browser bundle: all four keys.
    m.environment = Some(Environment {
        cross_origin_isolated: Some(true),
        opfs: Some(false),
        workers: Some(7),
        simd: Some(true),
    });
    let json = m.to_json().unwrap();
    let v: serde_json::Value = serde_json::from_slice(&json).unwrap();
    assert_eq!(
        v["environment"],
        serde_json::json!({"cross_origin_isolated": true, "opfs": false, "workers": 7, "simd": true})
    );
    assert_eq!(Manifest::from_json(&json).unwrap(), m);
}

#[test]
fn native_bundles_record_threads_and_simd_and_omit_browser_keys() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(3)
        .build()
        .unwrap();
    let env = pool.install(Environment::native);
    assert_eq!(env.workers, Some(3));
    assert_eq!(
        (env.cross_origin_isolated, env.opfs, env.simd),
        (None, None, None)
    );

    let dir = tempfile::tempdir().unwrap();
    let run = pair_all(dir.path());
    let stores = pair_stores(dir.path(), &run.results);
    let bo = BundleOptions {
        environment: Some(env.clone()),
        ..bopts(pair_inputs())
    };
    let c = write_pairwise_bundle(&run.results, &run.a, &run.b, &run.opts, &stores, &bo).unwrap();
    let simd = run.results.iter().any(|r| r.kernel != KernelKind::Scalar);
    let got = c.manifest.environment.clone().unwrap();
    assert_eq!(got.workers, Some(3));
    assert_eq!(got.simd, Some(simd), "kernel {}", c.manifest.kernel);
    let b = Bundle::open(&c.to_zip().unwrap()).unwrap();
    let v: serde_json::Value = serde_json::from_slice(&b.file("manifest.json").unwrap()).unwrap();
    let keys: Vec<&str> = v["environment"]
        .as_object()
        .unwrap()
        .keys()
        .map(String::as_str)
        .collect();
    assert_eq!(keys, ["simd", "workers"]);

    // The scalar kernel is not SIMD; a caller's own `simd` is kept.
    let mut scalar = run.results.clone();
    for r in &mut scalar {
        r.kernel = KernelKind::Scalar;
    }
    let c = write_pairwise_bundle(&scalar, &run.a, &run.b, &run.opts, &stores, &bo).unwrap();
    assert_eq!(c.manifest.environment.unwrap().simd, Some(false));
    let bo = BundleOptions {
        environment: Some(Environment {
            simd: Some(true),
            ..env
        }),
        ..bopts(pair_inputs())
    };
    let c = write_pairwise_bundle(&scalar, &run.a, &run.b, &run.opts, &stores, &bo).unwrap();
    assert_eq!(c.manifest.environment.unwrap().simd, Some(true));
    // No environment given: none written.
    let c =
        write_pairwise_bundle(&scalar, &run.a, &run.b, &run.opts, &stores, &bopts(vec![])).unwrap();
    assert!(c.manifest.environment.is_none());
}

// ---------- robustness ----------

#[test]
fn open_on_truncated_or_garbage_bytes_is_err_not_panic() {
    let tmp = tempfile::tempdir().unwrap();
    let dp = tmp.path().join("dp");
    let run = pair_all(&dp);
    let stores = pair_stores(&dp, &run.results[..1]);
    let c = write_pairwise_bundle(
        &run.results[..1],
        &run.a,
        &run.b,
        &run.opts,
        &stores,
        &bopts(vec![]),
    )
    .unwrap();
    let zip = c.to_zip().unwrap();
    assert!(Bundle::open(&zip).is_ok());
    let len = zip.len();
    for cut in [0, 1, 4, 22, len / 4, len / 2, len - 23, len - 1] {
        assert!(Bundle::open(&zip[..cut]).is_err(), "cut at {cut} of {len}");
    }
    assert!(Bundle::open(b"not a zip at all").is_err());
    // A bundle without a manifest is not a bundle.
    let mut bb = zip::ZipWriter::new(Cursor::new(Vec::new()));
    bb.start_file("report/x", zip::write::SimpleFileOptions::default())
        .unwrap();
    let bytes = bb.finish().unwrap().into_inner();
    assert!(Bundle::open(&bytes).is_err());
}

#[test]
fn mem_store_runs_are_bundled_as_dpbin_and_reopen() {
    // The browser path: tiles from a MemStore, bundle in memory.
    let (a, b) = (rec("seqA", A), rec("seqB", B));
    let mut opts = PairwiseOptions::defaults(Alphabet::Dna, Mode::Local);
    opts.tile = 8;
    let mem = std::sync::Arc::new(MemStore::new());
    let m2 = mem.clone();
    struct Shared(std::sync::Arc<MemStore>);
    impl CheckpointStore for Shared {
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
    let store_for =
        move |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(Shared(m2.clone()))) };
    let r = align(&a, &b, &opts, &store_for, &NoProgress).unwrap();
    let mut stores = RunStores::new();
    stores.insert(&r.run_id, RunStore::Store(mem.as_ref()));
    let c = write_pairwise_bundle(
        std::slice::from_ref(&r),
        &a,
        &b,
        &opts,
        &stores,
        &bopts(vec![]),
    )
    .unwrap();
    let bd = Bundle::open(&c.to_zip().unwrap()).unwrap();
    let grid = TileGrid {
        m: A.len(),
        n: B.len(),
        tile: 8,
    };
    let bs = bd.store(&r.run_id).unwrap();
    bs.set_meta(TileMeta {
        mode: Mode::Local,
        gaps: r.gaps,
    });
    for ti in 0..grid.tiles_r() {
        for tj in 0..grid.tiles_c() {
            assert!(bs.contains(ti, tj));
            assert_eq!(bs.bottom(ti, tj).unwrap(), mem.bottom(ti, tj).unwrap());
            assert_eq!(bs.right(ti, tj).unwrap(), mem.right(ti, tj).unwrap());
        }
    }
    let n = names(&bd);
    assert_has(&n, &format!("dp/{}/h.tsv", r.run_id));
    assert_has(&n, &format!("plots/dp_heatmap_local_{}.svg", r.run_id));
}

// ---------- reader hardening (fix round 1) ----------

/// Replace every occurrence of `from` by `to` (same length) in `bytes`.
fn splice(bytes: &mut [u8], from: &[u8], to: &[u8]) -> usize {
    assert_eq!(from.len(), to.len());
    let mut n = 0;
    let mut i = 0;
    while i + from.len() <= bytes.len() {
        if &bytes[i..i + from.len()] == from {
            bytes[i..i + from.len()].copy_from_slice(to);
            n += 1;
            i += from.len();
        } else {
            i += 1;
        }
    }
    n
}

#[test]
fn duplicate_entry_names_are_rejected() {
    let mut bytes = raw_zip(&["report/aaaa.txt", "report/bbbb.txt"]);
    // Local header and central directory name of the second entry.
    assert_eq!(
        splice(&mut bytes, b"report/bbbb.txt", b"report/aaaa.txt"),
        2
    );
    match Bundle::open(&bytes) {
        Err(AwError::InvalidInput(m)) => assert!(m.contains("twice"), "{m}"),
        other => panic!("{:?}", other.map(|_| ())),
    }
}

fn bomb_zip(len: usize) -> Vec<u8> {
    let mut z = zip::ZipWriter::new(Cursor::new(Vec::new()));
    let o = zip::write::SimpleFileOptions::default()
        .compression_method(zip::CompressionMethod::Deflated);
    z.start_file("manifest.json", o).unwrap();
    z.write_all(&serde_json::to_vec(&Manifest::new("", "")).unwrap())
        .unwrap();
    z.start_file("report/zeros.bin", o).unwrap();
    let chunk = vec![0u8; 1 << 20];
    let mut left = len;
    while left > 0 {
        let k = left.min(chunk.len());
        z.write_all(&chunk[..k]).unwrap();
        left -= k;
    }
    z.finish().unwrap().into_inner()
}

#[test]
fn deflate_bomb_is_refused_by_declared_and_by_actual_size() {
    const LIMIT: u64 = 1 << 20;
    let len = 8 << 20; // 8 MiB of zeros, a few KB compressed
    let bytes = bomb_zip(len);
    assert!(bytes.len() < 64 << 10, "{}", bytes.len());
    // Within the default limit it reads.
    let b = Bundle::open(&bytes).unwrap();
    assert_eq!(b.read("report/zeros.bin").unwrap().len(), len);
    // Declared size over the limit.
    let b = Bundle::open_with_entry_limit(&bytes, LIMIT).unwrap();
    match b.read("report/zeros.bin") {
        Err(AwError::InvalidInput(m)) => assert!(m.contains("limit"), "{m}"),
        other => panic!("{:?}", other.map(|v| v.len())),
    }
    assert!(b.file("report/zeros.bin").is_none());
    // A forged (small) declared size: zip's own check of the declared size
    // stops it (the bounded read is the second line of defence).
    let mut forged = bytes.clone();
    let size = (len as u32).to_le_bytes();
    let small = 100u32.to_le_bytes();
    assert!(splice(&mut forged, &size, &small) >= 1);
    let b = Bundle::open_with_entry_limit(&forged, LIMIT).unwrap();
    match b.read("report/zeros.bin") {
        Err(AwError::InvalidInput(m)) => assert!(
            m.contains("bundle entry 'report/zeros.bin' is corrupt")
                && m.contains("larger than its declared uncompressed size"),
            "{m}"
        ),
        other => panic!(
            "expected the size-limit error, got {:?}",
            other.map(|v| v.len())
        ),
    }
    // The limits are what the docs say.
    assert_eq!(alignwave_core::bundle::MAX_ENTRY_BYTES, 256 << 20);
    assert_eq!(
        alignwave_core::bundle::MAX_DP_ENTRY_BYTES,
        alignwave_core::io::MAX_TILE_BYTES
    );
}

#[test]
fn compressed_dp_entries_are_rejected() {
    let mut z = zip::ZipWriter::new(Cursor::new(Vec::new()));
    let o = zip::write::SimpleFileOptions::default()
        .compression_method(zip::CompressionMethod::Deflated);
    z.start_file("manifest.json", o).unwrap();
    z.write_all(&serde_json::to_vec(&Manifest::new("", "")).unwrap())
        .unwrap();
    z.start_file("dp/r/t_0_0.awdp", o).unwrap();
    z.write_all(b"AWDP").unwrap();
    let bytes = z.finish().unwrap().into_inner();
    match Bundle::open(&bytes) {
        Err(AwError::InvalidInput(m)) => assert!(m.contains("Stored"), "{m}"),
        other => panic!("{:?}", other.map(|_| ())),
    }
}

fn chars(mode: Mode, a: &[u8], b: &[u8]) -> String {
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    let (rs, ls) = (ResidueScorer::new(a, b, &m), LcsScorer::new(a, b));
    let sc: &dyn CellScorer = if mode == Mode::Lcs { &ls } else { &rs };
    let gaps = if mode == Mode::Lcs {
        GapModel { open: 0, extend: 0 }
    } else {
        GapModel::new(-5.0, -1.0).unwrap()
    };
    let p = DpProblem {
        mode,
        gaps,
        scorer: sc,
        kernel: KernelKind::Auto,
    };
    let grid = TileGrid {
        m: a.len(),
        n: b.len(),
        tile: 1,
    };
    let store = MemStore::new();
    let sum = run_forward(&p, grid, &store, &NoProgress).unwrap();
    let c = alignwave_core::dp::traceback_chars(&p, &sum, &store).unwrap();
    let mut out = Vec::new();
    alignwave_core::io::write_traceback_tsv(&c, &mut out).unwrap();
    String::from_utf8(out).unwrap()
}

#[test]
fn traceback_matrix_hand_cases() {
    // a = A, b = AA, EDNAFULL (match 5, mismatch -4), gaps -5 / -1.
    // H row 0: 0 -5 -6; row 1: -5, 5 (diag 0+5), 0 (diag -5+5 = 0 ties
    // E = 5-5 = 0: Diag wins the tie).
    assert_eq!(chars(Mode::Global, b"A", b"AA"), "S\tL\tL\nU\tD\tD\n");
    // Local: edges start; (1,2) diag 0+5 = 5.
    assert_eq!(chars(Mode::Local, b"A", b"AA"), "S\tS\tS\nS\tD\tD\n");
    // Local stop at H = 0: A vs C mismatches to max(.., 0) = 0.
    assert_eq!(chars(Mode::Local, b"A", b"C"), "S\tS\nS\tS\n");
    // SemiGlobal edges are free starts.
    assert_eq!(chars(Mode::SemiGlobal, b"A", b"C"), "S\tS\nS\tD\n");
    // Global, a = AC, b = A: (1,1) D; (2,1): diag H(1,0)=-5 + (C,A)=-4 =
    // -9, F = H(1,1) - 5 = 0: Up.
    assert_eq!(chars(Mode::Global, b"AC", b"A"), "S\tL\nU\tD\nU\tU\n");
    // Lcs: Diag only on a match; A vs C has H = 0 = F (Up) = E: Up.
    assert_eq!(chars(Mode::Lcs, b"A", b"C"), "S\tL\nU\tU\n");
}

/// Several pairs in one bundle (`--pair-all`): every run keeps its files,
/// the summary and options list the pairs; one pair equals
/// `write_pairwise_bundle` byte for byte.
#[test]
fn several_pairs_share_one_bundle() {
    let (a, b, c) = (rec("seqA", A), rec("seqB", B), rec("seqC", &B[4..]));
    let mut opts = PairwiseOptions::defaults(Alphabet::Dna, Mode::Global);
    opts.playback = false;
    let none = |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
    let ab = vec![align(&a, &b, &opts, &none, &NoProgress).unwrap()];
    let ac = vec![align(&a, &c, &opts, &none, &NoProgress).unwrap()];
    let bo = bopts(pair_inputs());
    let stores = RunStores::new();

    let one = write_pairwise_bundle(&ab, &a, &b, &opts, &stores, &bo).unwrap();
    let one_p = write_pairwise_bundle_pairs(
        &[PairResults {
            a: &a,
            b: &b,
            results: &ab,
        }],
        &opts,
        &stores,
        &bo,
    )
    .unwrap();
    assert_eq!(one.to_zip().unwrap(), one_p.to_zip().unwrap());

    let pairs = [
        PairResults {
            a: &a,
            b: &b,
            results: &ab,
        },
        PairResults {
            a: &a,
            b: &c,
            results: &ac,
        },
    ];
    let c2 = write_pairwise_bundle_pairs(&pairs, &opts, &stores, &bo).unwrap();
    let bundle = Bundle::open(&c2.to_zip().unwrap()).unwrap();
    let ids: Vec<&str> = bundle
        .manifest()
        .runs
        .iter()
        .map(|r| r.run_id.as_str())
        .collect();
    assert_eq!(ids, ["pair-global-seqA-seqB", "pair-global-seqA-seqC"]);
    for id in &ids {
        assert!(bundle.file(&format!("alignment/{id}.fasta")).is_some());
    }
    let sum: serde_json::Value =
        serde_json::from_slice(&bundle.read("report/summary.json").unwrap()).unwrap();
    assert_eq!(sum["pairs"][1]["b"]["id"], "seqC");
    assert_eq!(sum["results"][1]["b"], "seqC");
    assert!(sum.get("a").is_none());
    let o = &bundle.manifest().options;
    assert_eq!(
        o["pairs"],
        serde_json::json!([["seqA", "seqB"], ["seqA", "seqC"]])
    );
    assert_eq!(o["modes"], serde_json::json!(["global"]));
}
