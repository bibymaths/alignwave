//! Plot smoke test that also runs on wasm32 (under wasm-bindgen-test in
//! Node, as in CI): PDF, SVG and PNG are produced there exactly as on
//! native targets. The full plot tests are in `tests/plots.rs`.

#[cfg(target_arch = "wasm32")]
use wasm_bindgen_test::wasm_bindgen_test as test;

use alignwave_core::dp::{Mode, Op, Path};
use alignwave_core::plots::{dp_heatmap, refine_trace, LodMosaic, PlotFormat};

const ALL: &[PlotFormat] = &[PlotFormat::Pdf, PlotFormat::Svg, PlotFormat::Png];

fn check(files: &[(String, Vec<u8>)], name: &str) {
    let names: Vec<&str> = files.iter().map(|f| f.0.as_str()).collect();
    assert_eq!(
        names,
        [
            format!("plots/{name}.pdf"),
            format!("plots/{name}.svg"),
            format!("plots/{name}.png")
        ]
    );
    assert!(files[0].1.starts_with(b"%PDF"));
    assert!(String::from_utf8_lossy(&files[1].1).contains("<svg"));
    assert!(files[2].1.starts_with(b"\x89PNG\r\n\x1a\n"));
}

#[test]
fn charton_plot_renders_all_formats() {
    let a = refine_trace(&[40, 44, 52], "refinement", ALL).unwrap();
    check(&a.files, "refine_trace");
    let b = refine_trace(&[40, 44, 52], "refinement", ALL).unwrap();
    assert_eq!(a, b);
}

#[test]
fn direct_svg_plot_renders_all_formats() {
    let mo = LodMosaic::uniform(3, 4, (0..12).map(|v| v as f32).collect()).unwrap();
    let path = Path {
        start: (0, 0),
        end: (3, 4),
        ops: vec![Op::Diag, Op::Left, Op::Diag, Op::Diag],
    };
    let set = dp_heatmap(&mo, &path, Mode::Global, "tiny", ALL).unwrap();
    check(&set.files, "dp_heatmap_global");
}
