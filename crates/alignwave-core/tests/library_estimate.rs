//! The Library builder's memory estimate against the peaks recorded in
//! docs/benchmarks.md ("Library builder memory", `examples/library_mem.rs`):
//! the estimate (expected-case model x 2, capped by the worst-case bound)
//! and the worst-case bound are at least every recorded peak, and
//! `library_recommended` flips at the documented counts.

use alignwave_core::msa::{
    library_memory_estimate, library_memory_expected, library_memory_worst_case,
    library_recommended, LIBRARY_ESTIMATE_MARGIN, MSA_TILE,
};
use alignwave_core::SeqRecord;

fn rec(id: String, seq: Vec<u8>) -> SeqRecord {
    SeqRecord {
        original_header: id.clone(),
        id,
        description: String::new(),
        seq,
        source_file: String::new(),
    }
}

/// The peaks recorded in docs/benchmarks.md ("Library builder memory"):
/// `(set, N, total length, peak bytes)`, tile 64.
const RECORDED: &[(&str, usize, usize, u64)] = &[
    ("family", 4, 1_200, 430_188),
    ("random", 4, 1_200, 495_666),
    ("family", 8, 2_400, 806_188),
    ("random", 8, 2_400, 1_274_188),
    ("family", 16, 4_800, 2_608_520),
    ("random", 16, 4_800, 9_069_860),
    ("family", 32, 9_600, 10_773_000),
    ("random", 32, 9_600, 70_042_180),
    ("family", 64, 19_200, 43_776_776),
    ("random", 64, 19_200, 408_272_423),
    ("family", 128, 38_400, 176_483_592),
    ("random", 128, 38_400, 2_411_834_540),
    ("family", 256, 76_800, 708_708_008),
    ("random", 256, 76_800, 11_801_120_313),
    ("long2000", 2, 4_000, 4_256_792),
    ("long2000", 3, 6_000, 4_485_452),
    ("long2000", 4, 8_000, 4_826_160),
    ("long5000", 2, 10_000, 20_501_204),
    ("long5000", 3, 15_000, 21_075_008),
    ("long5000", 4, 20_000, 21_928_860),
    ("long10000", 2, 20_000, 75_807_108),
    ("long10000", 3, 30_000, 76_954_104),
    ("long10000", 4, 40_000, 78_661_148),
    ("family", 8, 800, 295_448),
    ("random", 8, 800, 460_835),
    ("family", 32, 3_200, 3_630_600),
    ("random", 32, 3_200, 16_886_751),
    ("family", 64, 6_400, 14_746_376),
    ("random", 64, 6_400, 87_377_650),
    ("family", 128, 12_800, 59_440_392),
    ("random", 128, 12_800, 524_782_688),
    ("family", 4, 4_000, 1_710_416),
    ("random", 4, 4_000, 2_030_433),
    ("family", 8, 8_000, 2_953_664),
    ("random", 8, 8_000, 4_618_832),
    ("family", 16, 16_000, 8_656_520),
    ("random", 16, 16_000, 32_787_877),
    ("family", 32, 32_000, 35_771_400),
    ("random", 32, 32_000, 225_217_996),
    ("family", 64, 64_000, 145_383_176),
    ("random", 64, 64_000, 1_697_987_399),
];

#[test]
fn library_estimate_covers_every_recorded_peak() {
    let mut smallest = f64::INFINITY;
    let mut fit = (f64::INFINITY, 0f64);
    for &(set, n, total, peak) in RECORDED {
        let est = library_memory_estimate(n, total, MSA_TILE);
        let worst = library_memory_worst_case(n, total, MSA_TILE);
        let expected = library_memory_expected(n, total, MSA_TILE);
        assert!(est >= peak, "{set} N {n}: estimate {est} < peak {peak}");
        assert!(
            worst >= peak,
            "{set} N {n}: worst case {worst} < peak {peak}"
        );
        assert!(est <= worst && est <= expected * LIBRARY_ESTIMATE_MARGIN);
        smallest = smallest.min(est as f64 / peak as f64);
        if set != "family" {
            // the sets the model is fitted to
            let r = expected as f64 / peak as f64;
            fit = (fit.0.min(r), fit.1.max(r));
        }
    }
    // docs/benchmarks.md states these: the smallest estimate / peak, and
    // the model's spread over the sets it is fitted to.
    assert!(
        (1.52..1.54).contains(&smallest),
        "smallest ratio {smallest}"
    );
    assert!(fit.0 > 0.85 && fit.1 < 1.21, "fit {fit:?}");
}

#[test]
fn library_recommended_flips_at_the_documented_counts() {
    // 300 residues, tile 64: recommended up to 71 sequences.
    let at = |n: usize| {
        (0..n)
            .map(|k| rec(format!("s{k}"), vec![b'A'; 300]))
            .collect::<Vec<_>>()
    };
    assert!(library_recommended(&at(71), MSA_TILE));
    assert!(!library_recommended(&at(72), MSA_TILE));
    // Two sequences: up to 34 176 residues each (the worst-case bound is
    // the smaller there).
    let pair = |len: usize| {
        vec![
            rec("x".into(), vec![b'A'; len]),
            rec("y".into(), vec![b'C'; len]),
        ]
    };
    assert!(library_recommended(&pair(TWO_SEQ_MAX), MSA_TILE));
    assert!(!library_recommended(&pair(TWO_SEQ_MAX + 1), MSA_TILE));
}

/// The longest two equal sequences `library_recommended` accepts at tile 64.
const TWO_SEQ_MAX: usize = 34_176;
