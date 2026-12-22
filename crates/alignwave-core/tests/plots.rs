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
    gap_grid_surface, identity_heatmap, identity_order, lod_mosaic, method_comparison, msa_plots,
    palette_json, refine_trace, residue_support_panel, style, substitution_heatmap, LodMosaic,
    PlotFormat, PlotSet, IDENTITY_CELLS_MAX_SEQS,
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
    /// Mosaic of the Global run.
    mosaic: LodMosaic,
    /// Mosaics of the Local and Lcs runs.
    local_mosaic: LodMosaic,
    lcs_mosaic: LodMosaic,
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
        let mosaic_of = |r: &PairwiseResult| {
            let store = DirStore::new(root.join(&r.run_id)).unwrap();
            lod_mosaic(&store, grid, None).unwrap()
        };
        let mosaic = mosaic_of(&global);
        let local_mosaic = mosaic_of(&local);
        let lcs_mosaic = mosaic_of(&lcs);
        Pair {
            a,
            b,
            opts,
            global,
            local,
            lcs,
            mosaic,
            local_mosaic,
            lcs_mosaic,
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
    check_all("dp_heatmap_global", |f| {
        dp_heatmap(&p.mosaic, &p.global.path, Mode::Global, "prot3 vs prot4", f)
    });
}

#[test]
fn one_dp_heatmap_per_mode() {
    let p = pair();
    for (mo, r) in [
        (&p.mosaic, &p.global),
        (&p.local_mosaic, &p.local),
        (&p.lcs_mosaic, &p.lcs),
    ] {
        let name = format!("dp_heatmap_{}", r.mode.name());
        let set = dp_heatmap(mo, &r.path, r.mode, &name, PDF_SVG).unwrap();
        check(&set, &name, false);
    }
    // SemiGlobal: the name only depends on the mode.
    let set = dp_heatmap(
        &p.mosaic,
        &p.global.path,
        Mode::SemiGlobal,
        "s",
        &[PlotFormat::Svg],
    )
    .unwrap();
    assert_eq!(set.files[0].0, "plots/dp_heatmap_semiglobal.svg");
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
    assert!(lod_mosaic(&MemStore::new(), grid, None).is_err());
}

/// A stored tile whose only content is its LOD grid.
fn lod_tile(store: &MemStore, grid: TileGrid, ti: usize, tj: usize, lod: Vec<i32>) {
    let t = grid.coords(ti, tj);
    let r = TileResult {
        lod,
        ..Default::default()
    };
    store.put(t, &r).unwrap();
}

/// LOD value of bin `(r, c)` of tile `(ti, tj)`, quarter units.
fn lod_value(ti: usize, tj: usize, r: usize, c: usize) -> i32 {
    (1000 * ti + 100 * tj + 10 * r + c) as i32 * 4
}

#[test]
fn lod_mosaic_exact_values_and_bins() {
    // m = 40, n = 20, tile 32: tile rows of 32 and 8 rows (16 and 8 bins),
    // one tile column of 20 columns (16 bins).
    let grid = TileGrid {
        m: 40,
        n: 20,
        tile: 32,
    };
    let store = MemStore::new();
    let shape = [(16, 16), (8, 16)];
    for (ti, &(gh, gw)) in shape.iter().enumerate() {
        let mut lod: Vec<i32> = (0..gh * gw)
            .map(|k| lod_value(ti, 0, k / gw, k % gw))
            .collect();
        if ti == 1 {
            lod[5] = NEG_INF; // no finite H: NaN
        }
        lod_tile(&store, grid, ti, 0, lod);
    }
    let mo = lod_mosaic(&store, grid, None).unwrap();
    assert_eq!((mo.rows, mo.cols, mo.m, mo.n), (24, 16, 40, 20));
    // Full tile of 32 rows in 16 bins: bin b starts at local row 2b.
    // Edge tile of 8 rows in 8 bins: one row per bin, from row 33.
    let mut rows: Vec<usize> = (0..16).map(|b| 1 + 2 * b).collect();
    rows.extend(33..=40);
    assert_eq!(mo.row_start, rows);
    // 20 columns in 16 bins: bin b starts at ceil(20 b / 16).
    assert_eq!(
        mo.col_start,
        [1, 3, 4, 5, 6, 8, 9, 10, 11, 13, 14, 15, 16, 18, 19, 20]
    );
    for r in 0..24 {
        for c in 0..16 {
            let (ti, lr) = if r < 16 { (0, r) } else { (1, r - 16) };
            let got = mo.values[r * 16 + c];
            if ti == 1 && lr == 0 && c == 5 {
                assert!(got.is_nan());
            } else {
                assert_eq!(got, (1000 * ti + 10 * lr + c) as f32, "bin ({r},{c})");
            }
        }
    }
}

#[test]
fn lod_mosaic_with_band_mask() {
    // 4 x 4 tiles of 16; a band of +-5 diagonals computes only tiles with
    // |ti - tj| <= 1; the others are never stored and become NaN.
    let grid = TileGrid {
        m: 64,
        n: 64,
        tile: 16,
    };
    let mask = dp::TileMask::band(grid, -5, 5);
    let store = MemStore::new();
    let mut skipped = 0;
    for ti in 0..4 {
        for tj in 0..4 {
            if mask.computed(ti, tj) {
                let lod = (0..256)
                    .map(|k| lod_value(ti, tj, k / 16, k % 16))
                    .collect();
                lod_tile(&store, grid, ti, tj, lod);
            } else {
                skipped += 1;
            }
        }
    }
    assert!(skipped > 0);
    let mo = lod_mosaic(&store, grid, Some(&mask)).unwrap();
    assert_eq!((mo.rows, mo.cols), (64, 64));
    for r in 0..64 {
        for c in 0..64 {
            let (ti, tj) = (r / 16, c / 16);
            let v = mo.values[r * 64 + c];
            if mask.computed(ti, tj) {
                assert_eq!(v, lod_value(ti, tj, r % 16, c % 16) as f32 / 4.0);
            } else {
                assert!(v.is_nan(), "skipped tile ({ti},{tj}) must be NaN");
            }
        }
    }
    // Without the mask the skipped tiles are missing: a store error.
    assert!(matches!(
        lod_mosaic(&store, grid, None),
        Err(AwError::Store(_))
    ));
    // A mask of another grid is InvalidInput.
    let other = dp::TileMask::all(TileGrid {
        m: 16,
        n: 16,
        tile: 16,
    });
    assert!(matches!(
        lod_mosaic(&store, grid, Some(&other)),
        Err(AwError::InvalidInput(_))
    ));
    // The masked mosaic renders (NaN bins grey).
    let path = dp::Path {
        start: (0, 0),
        end: (64, 64),
        ops: vec![dp::Op::Diag; 64],
    };
    check(
        &dp_heatmap(&mo, &path, Mode::Global, "banded", PDF_SVG).unwrap(),
        "dp_heatmap_global",
        false,
    );
}

#[test]
fn residue_support_panel_renders() {
    let p = pair();
    let rep = residue_support(&p.global, &p.a.seq, &p.b.seq, &p.opts, None, 5).unwrap();
    assert!(rep.rows.iter().any(|r| r.gap_proximity > 0));
    check_all("residue_support", |f| {
        residue_support_panel(&rep.rows, "residue support", f)
    });
    // Both panels: the scores and the gap proximity.
    let set = residue_support_panel(&rep.rows, "residue support", &[PlotFormat::Svg]).unwrap();
    let svg = svg_text(&set, "residue_support");
    for text in ["dp_score", "local_support", "gap proximity"] {
        assert!(svg.contains(text), "missing {text}");
    }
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
    assert!(grid.sp_ref.iter().flatten().any(|&s| s == i64::MIN));
    check_all("gap_grid", |f| gap_grid_surface(grid, "gap search", f));
    // msa_plots names the reference model in the title.
    let set = msa_plots(msa_result(), PDF_SVG).unwrap();
    let svg = set
        .files
        .iter()
        .find(|f| f.0 == "plots/gap_grid.svg")
        .map(|f| String::from_utf8(f.1.clone()).unwrap())
        .unwrap();
    assert!(
        svg.contains("SP under reference gaps -11 / -1"),
        "title names the reference model"
    );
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
    let title = "a < b & \"c\" \u{1}";
    for (name, set) in [
        (
            "refine_trace",
            refine_trace(&r.refine_trace, title, PDF_SVG).unwrap(),
        ),
        ("dendrogram", dendrogram(r, title, PDF_SVG).unwrap()),
    ] {
        check(&set, name, false);
        let svg = svg_text(&set, name);
        assert!(svg.contains("a &lt; b &amp;"), "{name}: title not escaped");
        assert_parses(&svg, name);
    }
}

fn svg_text(set: &PlotSet, name: &str) -> String {
    String::from_utf8(file(set, &format!("plots/{name}.svg")).to_vec()).unwrap()
}

/// `svg` is well-formed XML.
fn assert_parses(svg: &str, name: &str) {
    if let Err(e) = roxmltree::Document::parse(svg) {
        panic!("{name}: SVG is not well-formed: {e}");
    }
}

#[test]
fn control_characters_in_ids_are_cleaned() {
    let mut r = msa_result().clone();
    r.msa.ids[0] = "seq\u{1}<&\"x".into();
    let set = identity_heatmap(&r, "ids", PDF_SVG).unwrap();
    check(&set, "identity_heatmap", false);
    let svg = svg_text(&set, "identity_heatmap");
    assert_parses(&svg, "identity_heatmap");
    assert!(svg.contains("&lt;"));
    assert!(!svg.contains('\u{1}'));
    // The whole MSA set renders too (the dendrogram labels the same id).
    let all = msa_plots(&r, PDF_SVG).unwrap();
    for (path, bytes) in &all.files {
        if path.ends_with(".svg") {
            assert_parses(std::str::from_utf8(bytes).unwrap(), path);
        }
    }
    // Block-set and method names too.
    let none: &[Block] = &[Block {
        a_start: 0,
        b_start: 0,
        len: 5,
        identity: 1.0,
    }];
    let set = blocks_comparison(&[("m\u{1}<", none)], "t\u{2}", PDF_SVG).unwrap();
    assert_parses(&svg_text(&set, "blocks_comparison"), "blocks_comparison");
}

/// A 3-taxon tree `((2, 0), 1)`: leaf order 2, 0, 1 (input order 0, 1, 2).
fn tree_201() -> msa::Tree {
    let node = |children: Option<(usize, usize)>, leaf: Option<usize>| msa::TreeNode {
        children,
        leaf,
        branch_len: 0.1,
    };
    msa::Tree {
        nodes: vec![
            node(None, Some(0)),
            node(None, Some(1)),
            node(None, Some(2)),
            node(Some((2, 0)), None),
            node(Some((3, 1)), None),
        ],
    }
}

#[test]
fn identity_heatmap_follows_the_guide_tree() {
    let mut r = msa_result().clone();
    assert_eq!(r.msa.ids.len(), 3);
    r.tree = tree_201();
    assert_eq!(identity_order(&r), [2, 0, 1]);
    let svg = svg_text(
        &identity_heatmap(&r, "ordered", &[PlotFormat::Svg]).unwrap(),
        "identity_heatmap",
    );
    // The x tick labels come in domain order.
    let pos = |id: &str| svg.find(&format!(">{id}<")).unwrap();
    let (a, b, c) = (pos(&r.msa.ids[2]), pos(&r.msa.ids[0]), pos(&r.msa.ids[1]));
    assert!(a < b && b < c, "x labels not in tree order");
    // The dendrogram draws its leaves in the same order, top to bottom.
    let d = svg_text(
        &dendrogram(&r, "t", &[PlotFormat::Svg]).unwrap(),
        "dendrogram",
    );
    let dp = |id: &str| d.find(&format!(">{id}<")).unwrap();
    assert!(dp(&r.msa.ids[2]) < dp(&r.msa.ids[0]) && dp(&r.msa.ids[0]) < dp(&r.msa.ids[1]));
    // A tree that does not cover the ids, or no tree: input order.
    r.tree.nodes.clear();
    assert_eq!(identity_order(&r), [0, 1, 2]);
    r.tree = tree_201();
    r.msa.ids.push("extra".into());
    assert_eq!(identity_order(&r), [0, 1, 2, 3]);
}

#[test]
fn identity_heatmap_rasters_above_128_sequences() {
    let n = IDENTITY_CELLS_MAX_SEQS + 2;
    let mut r = msa_result().clone();
    r.msa.ids = (0..n).map(|k| format!("s{k}")).collect();
    r.msa.rows = vec![b"A".to_vec(); n];
    r.tree.nodes.clear();
    r.identity = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    if i == j {
                        1.0
                    } else {
                        ((i * j) % 10) as f64 / 10.0
                    }
                })
                .collect()
        })
        .collect();
    r.identity[1][2] = f64::NAN;
    let set = identity_heatmap(&r, "many", ALL).unwrap();
    check(&set, "identity_heatmap", true);
    let svg = svg_text(&set, "identity_heatmap");
    assert_parses(&svg, "identity_heatmap");
    assert_eq!(embedded_png_size(&svg), (n as u32, n as u32));
    // Labels are thinned to every ceil(130 / 40) = 4th sequence.
    assert!(svg.contains(">s0<") && svg.contains(">s4<"));
    assert!(!svg.contains(">s1<") && !svg.contains(">s3<"));
    // At 128 sequences it stays a charton heatmap (no raster).
    let k = IDENTITY_CELLS_MAX_SEQS;
    r.msa.ids.truncate(k);
    r.msa.rows.truncate(k);
    r.identity.truncate(k);
    r.identity.iter_mut().for_each(|row| row.truncate(k));
    r.identity[1][2] = 0.5;
    let svg = svg_text(
        &identity_heatmap(&r, "128", &[PlotFormat::Svg]).unwrap(),
        "identity_heatmap",
    );
    assert!(!svg.contains("data:image/png"));
}

/// Width and height of the PNG embedded in `svg` (from its IHDR chunk).
fn embedded_png_size(svg: &str) -> (u32, u32) {
    use base64::Engine;
    let start = svg.find("data:image/png;base64,").expect("embedded PNG") + 22;
    let end = start + svg[start..].find('"').unwrap();
    let png = base64::engine::general_purpose::STANDARD
        .decode(&svg[start..end])
        .unwrap();
    assert!(png.starts_with(PNG_MAGIC));
    assert_eq!(&png[12..16], b"IHDR");
    let be = |k: usize| u32::from_be_bytes(png[k..k + 4].try_into().unwrap());
    (be(16), be(20))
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
    no_data("dp_heatmap_local", |f| {
        dp_heatmap(&empty, &path, Mode::Local, "empty", f)
    });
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
        sp_ref: vec![],
        sp_self: vec![],
        ref_gaps: GapModel::new(-11.0, -1.0).unwrap(),
    };
    no_data("gap_grid", |f| gap_grid_surface(&grid, "empty", f));
    let skipped = GapGrid {
        open: vec![-10.0],
        extend: vec![-5.0],
        sp_ref: vec![vec![i64::MIN]],
        sp_self: vec![vec![i64::MIN]],
        ref_gaps: GapModel::new(-11.0, -1.0).unwrap(),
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
        dp_heatmap(&mo, &off, Mode::Global, "t", PDF_SVG),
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
        &dp_heatmap(&nan, &p, Mode::Global, "nan", PDF_SVG).unwrap(),
        "dp_heatmap_global",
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
    let set = dp_heatmap(&mo, &path, Mode::Global, "10k x 10k", ALL).unwrap();
    let dt = t.elapsed();
    eprintln!("dp_heatmap of a {n} x {n} mosaic (PDF + SVG + PNG): {dt:?}");
    check(&set, "dp_heatmap_global", true);
    // Max-pooled to 512 x 512 bins: the embedded raster is 512 x 512.
    assert_eq!(
        embedded_png_size(&svg_text(&set, "dp_heatmap_global")),
        (512, 512)
    );
    assert!(dt.as_secs_f64() < 5.0, "10k mosaic took {dt:?}");
}
