//! Tile kernel throughput: DP cells per second for every kernel available
//! on this machine, one 256 × 256 tile at the DP origin, protein (BLOSUM62)
//! and DNA (EDNAFULL), Global and Local, gaps open −5 / extend −1.
//!
//! `cargo bench -p alignwave-core --bench kernels`

use std::time::Duration;

use alignwave_core::*;
use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion, Throughput};

const TILE: usize = 256;

/// Deterministic pseudo-random sequence (SplitMix64, fixed seed).
fn seq(alpha: &[u8], len: usize, seed: u64) -> Vec<u8> {
    let mut x = seed;
    (0..len)
        .map(|_| {
            x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = x;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            alpha[((z ^ (z >> 31)) % alpha.len() as u64) as usize]
        })
        .collect()
}

fn bench_kernels(c: &mut Criterion) {
    let gaps = GapModel::new(-5.0, -1.0).unwrap();
    let t = TileCoords {
        ti: 0,
        tj: 0,
        r0: 1,
        r1: TILE + 1,
        c0: 1,
        c1: TILE + 1,
    };
    for (name, alpha, matrix) in [
        ("protein", &b"ARNDCQEGHILKMFPSTWYV"[..], "BLOSUM62"),
        ("dna", &b"ACGT"[..], "EDNAFULL"),
    ] {
        let mat = SubstMatrix::builtin(matrix).unwrap();
        let (a, b) = (seq(alpha, TILE, 1), seq(alpha, TILE, 2));
        let s = ResidueScorer::new(&a, &b, &mat);
        for mode in [Mode::Global, Mode::Local] {
            let top = initial_top(mode, gaps, t.c0, t.c1);
            let left = initial_left(mode, gaps, t.r0, t.r1);
            let mut g = c.benchmark_group(format!("tile256/{name}/{mode:?}"));
            g.throughput(Throughput::Elements((TILE * TILE) as u64));
            for kind in KernelKind::available() {
                g.bench_function(BenchmarkId::from_parameter(kind.name()), |bch| {
                    bch.iter(|| {
                        fill_tile(
                            kind,
                            mode,
                            gaps,
                            std::hint::black_box(&s),
                            t,
                            &top,
                            &left,
                            None,
                        )
                    })
                });
            }
            g.finish();
        }
    }
}

criterion_group! {
    name = benches;
    config = Criterion::default()
        .warm_up_time(Duration::from_secs(1))
        .measurement_time(Duration::from_secs(3))
        .sample_size(50);
    targets = bench_kernels
}
criterion_main!(benches);
