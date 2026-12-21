//! Plots (`alignwave_core::plots`): every plot function renders PDF and SVG
//! (and PNG only on request), byte-identically across runs; degenerate data
//! gives a valid "no data" plot; the DP heatmap of a 10 000 x 10 000 LOD
//! mosaic renders in under 5 s (release builds only).
//!
//! Inputs come from the real pipeline on small fixtures of `tests/data`:
//! a Global protein alignment (prot3 vs prot4, tile 64, playback into a
//! `DirStore`) and one `run_msa` with the gap-penalty grid search on three
//! 40-residue protein fragments.

use std::path::PathBuf;
use std::sync::OnceLock;
use std::time::Instant;

use alignwave_core::msa::{run_msa, GapGrid, MsaOptions, MsaResult};
use alignwave_core::plots::{
    blocks_comparison, builder_comparison, conservation_track, dendrogram, dp_heatmap,
    gap_grid_surface, identity_heatmap, lod_mosaic, method_comparison, msa_plots, palette_json,
    refine_trace, residue_support_panel, style, substitution_heatmap, LodMosaic, PlotFormat,
    PlotSet,
};
use alignwave_core::*;

// ---------- fixtures ----------

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data")
        .join(name)
}

fn fixture(name: &str) -> SeqRecord {
    let (mut recs, _) = read_fasta(&data(&format!("{name}.fasta"))).unwrap();
    recs.remove(0)
}

struct Pair {
    a: SeqRecord,
    b: SeqRecord,
    opts: PairwiseOptions,
    global: PairwiseResult,
    local: PairwiseResult,
    lcs: PairwiseResult,
    mosaic: LodMosaic,
    _dir: tempfile::TempDir,
}

const PAIR_TILE: usize = 64;

fn pair() -> &'static Pair {
    static P: OnceLock<Pair> = OnceLock::new();
    P.get_or_init(|| {
        let a = fixture("prot3");
        let b = fixture("prot4");
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().to_path_buf();
        let store_for = |id: &str| -> Result<Box<dyn CheckpointStore>> {
            Ok(Box::new(DirStore::new(root.join(id))?))
        };
        let run = |mode| {
            let mut o = PairwiseOptions::defaults(Alphabet::Protein, mode);
            o.tile = PAIR_TILE;
            o.anchoring = AnchorPolicy::Off;
            o.playback = true;
            let r = align(&a, &b, &o, &store_for, &NoProgress).unwrap();
            (o, r)
        };
        let (opts, global) = run(Mode::Global);
        let (_, local) = run(Mode::Local);
        let (_, lcs) = run(Mode::Lcs);
        let grid = TileGrid {
            m: a.seq.len(),
            n: b.seq.len(),
            tile: PAIR_TILE,
        };
        let store = DirStore::new(root.join(&global.run_id)).unwrap();
        let mosaic = lod_mosaic(&store, grid).unwrap();
        Pair {
            a,
            b,
            opts,
            global,
            local,
            lcs,
            mosaic,
            _dir: dir,
        }
    })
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

fn msa_result() -> &'static MsaResult {
    static M: OnceLock<MsaResult> = OnceLock::new();
    M.get_or_init(|| {
        let seqs: Vec<SeqRecord> = ["prot1", "prot2", "prot3"]
            .iter()
            .map(|n| {
                let r = fixture(n);
                rec(n, &r.seq[..40])
            })
            .collect();
        let mut o = MsaOptions::new(Alphabet::Protein).unwrap();
        o.refine_rounds = 2;
        o.refine_iters = 3;
        let store_for =
            |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
        let r = run_msa(seqs, &o, &store_for, &NoProgress).unwrap();
        assert!(r.grid.is_some(), "gap search ran");
        r
    })
}

// ---------- checks ----------

const PDF_SVG: &[PlotFormat] = &[PlotFormat::Pdf, PlotFormat::Svg];
const ALL: &[PlotFormat] = &[PlotFormat::Pdf, PlotFormat::Svg, PlotFormat::Png];
const PNG_MAGIC: &[u8] = b"\x89PNG\r\n\x1a\n";

fn file<'a>(set: &'a PlotSet, path: &str) -> &'a [u8] {
    &set.files
        .iter()
        .find(|(p, _)| p == path)
        .unwrap_or_else(|| {
            panic!(
                "no {path} in {:?}",
                set.files.iter().map(|f| &f.0).collect::<Vec<_>>()
            )
        })
        .1
}

/// `set` holds exactly `plots/<name>.pdf` and `.svg` (and `.png` when
/// `png`), each well-formed.
fn check(set: &PlotSet, name: &str, png: bool) {
    let mut want = vec![format!("plots/{name}.pdf"), format!("plots/{name}.svg")];
    if png {
        want.push(format!("plots/{name}.png"));
    }
    let got: Vec<&String> = set.files.iter().map(|f| &f.0).collect();
    assert_eq!(got, want.iter().collect::<Vec<_>>(), "{name}: file list");
    let pdf = file(set, &want[0]);
    assert!(pdf.starts_with(b"%PDF"), "{name}: PDF magic");
    assert!(pdf.len() > 200, "{name}: PDF too small");
    let svg = std::str::from_utf8(file(set, &want[1])).expect("SVG is UTF-8");
    assert!(svg.contains("<svg"), "{name}: SVG root");
    if png {
        assert!(
            file(set, &want[2]).starts_with(PNG_MAGIC),
            "{name}: PNG magic"
        );
    }
}

/// Renders twice with PDF + SVG and once more with PNG; checks every set
/// and byte identity across the two PDF + SVG runs.
fn check_all(name: &str, render: impl Fn(&[PlotFormat]) -> Result<PlotSet>) {
    let first = render(PDF_SVG).unwrap();
    check(&first, name, false);
    let second = render(PDF_SVG).unwrap();
    assert_eq!(first.files, second.files, "{name}: not byte-identical");
    let with_png = render(ALL).unwrap();
    check(&with_png, name, true);
    // PNG adds a file; it does not change the others.
    assert_eq!(
        &with_png.files[..2],
        &first.files[..],
        "{name}: PNG changed PDF/SVG"
    );
    assert!(
        render(&[]).is_err_and(|e| matches!(e, AwError::InvalidInput(_))),
        "{name}: empty fmts must be InvalidInput"
    );
}

// ---------- pairwise plots ----------

#[test]
fn dp_heatmap_renders_with_path() {
    let p = pair();
    check_all("dp_heatmap", |f| {
        dp_heatmap(&p.mosaic, &p.global.path, "prot3 vs prot4", f)
    });
}

#[test]
fn lod_mosaic_layout_follows_tiles() {
    let p = pair();
    let (m, n) = (p.a.seq.len(), p.b.seq.len());
    let bins = |len: usize| {
        (0..len.div_ceil(PAIR_TILE))
            .map(|t| (len - t * PAIR_TILE).min(PAIR_TILE).min(dp::types::LOD_MAX))
            .sum::<usize>()
    };
    let mo = &p.mosaic;
    assert_eq!((mo.rows, mo.cols), (bins(m), bins(n)));
    assert_eq!(mo.values.len(), mo.rows * mo.cols);
    assert_eq!((mo.m, mo.n), (m, n));
    assert_eq!(mo.row_start.len(), mo.rows);
    assert_eq!(mo.col_start.len(), mo.cols);
    assert_eq!((mo.row_start[0], mo.col_start[0]), (1, 1));
    assert!(mo.row_start.windows(2).all(|w| w[0] < w[1]));
    assert!(*mo.row_start.last().unwrap() <= m);
    // The global maximum of the mosaic is the best H of any tile, and a
    // Global run's final score is at most that.
    let max = mo.values.iter().copied().fold(f32::MIN, f32::max);
    assert!(max as f64 >= p.global.score, "{max} < {}", p.global.score);
    assert!(mo.values.iter().all(|v| v.is_finite()));
}

#[test]
fn lod_mosaic_rejects_missing_tiles() {
    let grid = TileGrid {
        m: 40,
        n: 40,
        tile: 16,
    };
    assert!(lod_mosaic(&MemStore::new(), grid).is_err());
}

#[test]
fn residue_support_panel_renders() {
    let p = pair();
    let rep = residue_support(&p.global, &p.a.seq, &p.b.seq, &p.opts, None, 5).unwrap();
    check_all("residue_support", |f| {
        residue_support_panel(&rep.rows, "residue support", f)
    });
}

#[test]
fn blocks_comparison_renders() {
    let p = pair();
    let g = conserved_blocks(&p.global, 5, 0.5);
    let l = conserved_blocks(&p.local, 5, 0.5);
    let c = conserved_blocks(&p.lcs, 5, 0.5);
    let sets: Vec<(&str, &[Block])> = vec![("global", &g), ("local", &l), ("lcs", &c)];
    check_all("blocks_comparison", |f| {
        blocks_comparison(&sets, "conserved blocks", f)
    });
}

#[test]
fn method_comparison_renders() {
    let p = pair();
    let rows = compare_methods(&[p.global.clone(), p.local.clone(), p.lcs.clone()]);
    check_all("method_comparison", |f| {
        method_comparison(&rows, "methods", f)
    });
}

#[test]
fn substitution_heatmap_renders() {
    let p = pair();
    let counts = substitution_counts(&p.global);
    check_all("substitution_heatmap", |f| {
        substitution_heatmap(&counts, "substitutions", f)
    });
}

// ---------- MSA plots ----------

#[test]
fn identity_heatmap_renders() {
    check_all("identity_heatmap", |f| {
        identity_heatmap(msa_result(), "identity", f)
    });
}

#[test]
fn dendrogram_renders() {
    let r = msa_result();
    check_all("dendrogram", |f| dendrogram(r, "guide tree", f));
    let svg = file(
        &dendrogram(r, "guide tree", &[PlotFormat::Svg]).unwrap(),
        "plots/dendrogram.svg",
    )
    .to_vec();
    let svg = String::from_utf8(svg).unwrap();
    for id in &r.msa.ids {
        assert!(svg.contains(id.as_str()), "leaf label {id} missing");
    }
}

#[test]
fn conservation_track_renders() {
    let r = msa_result();
    check_all("conservation", |f| {
        conservation_track(&r.conservation, "conservation", f)
    });
}

#[test]
fn gap_grid_surface_renders() {
    let grid = msa_result().grid.as_ref().unwrap();
    // The real grid has skipped points (i64::MIN).
    assert!(grid.sp.iter().flatten().any(|&s| s == i64::MIN));
    check_all("gap_grid", |f| gap_grid_surface(grid, "gap search", f));
}

#[test]
fn builder_comparison_renders() {
    let r = msa_result();
    check_all("builder_comparison", |f| {
        builder_comparison(&r.builder_scores, r.chosen, "builders", f)
    });
}

#[test]
fn refine_trace_renders() {
    let r = msa_result();
    assert!(!r.refine_trace.is_empty());
    check_all("refine_trace", |f| {
        refine_trace(&r.refine_trace, "refinement", f)
    });
}

#[test]
fn msa_plots_bundle_every_msa_plot() {
    let r = msa_result();
    let set = msa_plots(r, PDF_SVG).unwrap();
    let names: Vec<&str> = set.files.iter().map(|f| f.0.as_str()).collect();
    for n in [
        "identity_heatmap",
        "dendrogram",
        "conservation",
        "gap_grid",
        "builder_comparison",
        "refine_trace",
    ] {
        assert!(
            names.contains(&format!("plots/{n}.pdf").as_str()),
            "{n}.pdf"
        );
        assert!(
            names.contains(&format!("plots/{n}.svg").as_str()),
            "{n}.svg"
        );
    }
    // No grid (explicit gaps): the gap-grid plot is left out, no panic.
    let mut no_grid = r.clone();
    no_grid.grid = None;
    let set = msa_plots(&no_grid, PDF_SVG).unwrap();
    assert!(set.files.iter().all(|f| !f.0.contains("gap_grid")));
    assert_eq!(set.files.len(), 10);
}

// ---------- formats ----------

#[test]
fn formats_are_deduplicated_in_fixed_order() {
    let r = msa_result();
    let set = refine_trace(
        &r.refine_trace,
        "t",
        &[
            PlotFormat::Svg,
            PlotFormat::Png,
            PlotFormat::Pdf,
            PlotFormat::Svg,
        ],
    )
    .unwrap();
    check(&set, "refine_trace", true);
    let svg_only = refine_trace(&r.refine_trace, "t", &[PlotFormat::Svg]).unwrap();
    assert_eq!(svg_only.files.len(), 1);
    assert_eq!(svg_only.files[0].0, "plots/refine_trace.svg");
}

#[test]
fn titles_are_escaped() {
    let r = msa_result();
    let set = refine_trace(&r.refine_trace, "a < b & \"c\"", PDF_SVG).unwrap();
    check(&set, "refine_trace", false);
    let set = dendrogram(r, "a < b & \"c\"", PDF_SVG).unwrap();
    check(&set, "dendrogram", false);
}

// ---------- degenerate data ----------

fn no_data(name: &str, render: impl Fn(&[PlotFormat]) -> Result<PlotSet>) {
    let set = render(ALL).unwrap();
    check(&set, name, true);
    let again = render(ALL).unwrap();
    assert_eq!(
        set.files, again.files,
        "{name}: no-data plot not deterministic"
    );
}

#[test]
fn empty_inputs_give_valid_plots() {
    let path = dp::Path {
        start: (0, 0),
        end: (0, 0),
        ops: vec![],
    };
    let empty = LodMosaic::uniform(0, 0, vec![]).unwrap();
    no_data("dp_heatmap", |f| dp_heatmap(&empty, &path, "empty", f));
    no_data("residue_support", |f| {
        residue_support_panel(&[], "empty", f)
    });
    no_data("blocks_comparison", |f| blocks_comparison(&[], "empty", f));
    let none: &[Block] = &[];
    no_data("blocks_comparison", |f| {
        blocks_comparison(&[("global", none)], "no blocks", f)
    });
    no_data("method_comparison", |f| method_comparison(&[], "empty", f));
    no_data("substitution_heatmap", |f| {
        substitution_heatmap(&[], "empty", f)
    });
    no_data("conservation", |f| conservation_track(&[], "empty", f));
    no_data("refine_trace", |f| refine_trace(&[], "empty", f));
    no_data("builder_comparison", |f| {
        builder_comparison(&[], msa::Builder::Progressive, "empty", f)
    });
    let grid = GapGrid {
        open: vec![],
        extend: vec![],
        sp: vec![],
    };
    no_data("gap_grid", |f| gap_grid_surface(&grid, "empty", f));
    let skipped = GapGrid {
        open: vec![-10.0],
        extend: vec![-5.0],
        sp: vec![vec![i64::MIN]],
    };
    no_data("gap_grid", |f| gap_grid_surface(&skipped, "all skipped", f));
}

#[test]
fn all_nan_support_rows_give_a_valid_plot() {
    let rows: Vec<SupportRow> = (0..20)
        .map(|k| SupportRow {
            a_pos: k,
            dp_score: f64::NAN,
            local_support: f64::NAN,
            in_strong_block: false,
            gap_distance: usize::MAX,
            gap_proximity: 0,
        })
        .collect();
    no_data("residue_support", |f| {
        residue_support_panel(&rows, "nan", f)
    });
}

#[test]
fn empty_local_path_support_gives_a_valid_plot() {
    // Two unrelated sequences: the Local path may be empty, its support
    // rows all NaN; the panel must still render.
    let a = rec("a", b"WWWWWWWWWW");
    let b = rec("b", b"PPPPPPPPPP");
    let o = PairwiseOptions::defaults(Alphabet::Protein, Mode::Local);
    let store_for = |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
    let r = align(&a, &b, &o, &store_for, &NoProgress).unwrap();
    let rep = residue_support(&r, &a.seq, &b.seq, &o, None, 5).unwrap();
    no_data("residue_support", |f| {
        residue_support_panel(&rep.rows, "local", f)
    });
}

fn with_tree(nodes: Vec<msa::TreeNode>, ids: &[&str]) -> MsaResult {
    let mut r = msa_result().clone();
    r.tree = msa::Tree { nodes };
    r.msa.ids = ids.iter().map(|s| s.to_string()).collect();
    r.msa.rows.truncate(ids.len());
    r.identity = vec![vec![1.0; ids.len()]; ids.len()];
    r
}

fn leaf(t: usize, len: f64) -> msa::TreeNode {
    msa::TreeNode {
        children: None,
        leaf: Some(t),
        branch_len: len,
    }
}

#[test]
fn small_and_malformed_trees() {
    let one = with_tree(vec![leaf(0, 0.0)], &["only"]);
    no_data("dendrogram", |f| dendrogram(&one, "one leaf", f));
    no_data("identity_heatmap", |f| identity_heatmap(&one, "one", f));
    let two = with_tree(
        vec![
            leaf(0, 0.25),
            leaf(1, 0.25),
            msa::TreeNode {
                children: Some((0, 1)),
                leaf: None,
                branch_len: 0.0,
            },
        ],
        &["x", "y"],
    );
    no_data("dendrogram", |f| dendrogram(&two, "two leaves", f));
    let empty = with_tree(vec![], &[]);
    no_data("dendrogram", |f| dendrogram(&empty, "no tree", f));
    no_data("identity_heatmap", |f| identity_heatmap(&empty, "none", f));
    // A child index out of range, and a cycle, are InvalidInput, not panics.
    let bad = with_tree(
        vec![
            leaf(0, 0.1),
            msa::TreeNode {
                children: Some((0, 7)),
                leaf: None,
                branch_len: 0.0,
            },
        ],
        &["x", "y"],
    );
    assert!(matches!(
        dendrogram(&bad, "bad", PDF_SVG),
        Err(AwError::InvalidInput(_))
    ));
    let cyc = with_tree(
        vec![
            leaf(0, 0.1),
            msa::TreeNode {
                children: Some((0, 1)),
                leaf: None,
                branch_len: 0.0,
            },
        ],
        &["x"],
    );
    assert!(matches!(
        dendrogram(&cyc, "cycle", PDF_SVG),
        Err(AwError::InvalidInput(_))
    ));
}

#[test]
fn mosaic_and_path_validation() {
    assert!(LodMosaic::uniform(2, 2, vec![0.0; 3]).is_err());
    let mo = LodMosaic::uniform(3, 3, vec![1.0; 9]).unwrap();
    let off = dp::Path {
        start: (0, 0),
        end: (4, 4),
        ops: vec![dp::Op::Diag; 4],
    };
    assert!(matches!(
        dp_heatmap(&mo, &off, "t", PDF_SVG),
        Err(AwError::InvalidInput(_))
    ));
    // NaN cells (no data) are fine.
    let nan = LodMosaic::uniform(2, 2, vec![f32::NAN, 1.0, 2.0, f32::NAN]).unwrap();
    let p = dp::Path {
        start: (0, 0),
        end: (2, 2),
        ops: vec![dp::Op::Diag; 2],
    };
    check(
        &dp_heatmap(&nan, &p, "nan", PDF_SVG).unwrap(),
        "dp_heatmap",
        false,
    );
}

// ---------- style ----------

#[test]
fn palette_json_has_expected_keys() {
    let v: serde_json::Value = serde_json::from_str(&palette_json()).unwrap();
    let cat = v["categorical"].as_array().unwrap();
    assert_eq!(cat.len(), 8);
    assert_eq!(cat.len(), style::OKABE_ITO.len());
    assert_eq!(cat[0], "#000000");
    assert_eq!(v["categorical_name"], "okabe-ito");
    let ramp = v["sequential"].as_array().unwrap();
    assert_eq!(ramp.len(), style::VIRIDIS.len());
    assert_eq!(ramp[0], "#440154");
    assert_eq!(ramp[ramp.len() - 1], "#fde725");
    assert_eq!(v["sequential_name"], "viridis");
    assert!(v["missing"].is_string());
    assert!(v["font_family"].is_string());
    for c in cat.iter().chain(ramp) {
        let s = c.as_str().unwrap();
        assert!(s.len() == 7 && s.starts_with('#'), "{s}");
    }
}

// ---------- large mosaic (release only) ----------

#[test]
#[cfg_attr(debug_assertions, ignore = "release-only: run with --release")]
fn dp_heatmap_10k_mosaic_under_5s() {
    let n = 10_000usize;
    let values: Vec<f32> = (0..n * n)
        .map(|k| ((k / n) as f32 - (k % n) as f32).abs() * -0.25)
        .collect();
    let mo = LodMosaic::uniform(n, n, values).unwrap();
    // Diag steps with an Up + Left detour every 7th step: ends at (n, n).
    let mut ops = Vec::with_capacity(2 * n);
    for k in 0..n {
        if k % 7 == 6 {
            ops.extend([dp::Op::Up, dp::Op::Left]);
        } else {
            ops.push(dp::Op::Diag);
        }
    }
    let path = dp::Path {
        start: (0, 0),
        end: (n, n),
        ops,
    };
    let t = Instant::now();
    let set = dp_heatmap(&mo, &path, "10k x 10k", ALL).unwrap();
    let dt = t.elapsed();
    eprintln!("dp_heatmap of a {n} x {n} mosaic (PDF + SVG + PNG): {dt:?}");
    check(&set, "dp_heatmap", true);
    assert!(dt.as_secs_f64() < 5.0, "10k mosaic took {dt:?}");
}
