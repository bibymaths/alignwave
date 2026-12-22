//! Seed index comparison behind `docs/fmindex-choice.md`: build and locate
//! times of [`FmIndexSeed`] (`fm-index`), [`AwrySeed`] (`awry`) and, for
//! reference, the unused `sview-fmindex` crate.
//!
//! `cargo bench -p alignwave-core --features awry --bench fm`
//!
//! Native only (awry does not build for wasm32), and only with the `awry`
//! feature (`required-features` in Cargo.toml).

#[cfg(not(target_arch = "wasm32"))]
mod native {
    use std::path::PathBuf;
    use std::time::Duration;

    use alignwave_core::align::default_kmer;
    use alignwave_core::*;
    use criterion::{black_box, Criterion};
    use sview_fmindex::blocks::{Block3, Block5};
    use sview_fmindex::text_encoders::EncodingTable;
    use sview_fmindex::{FmIndex as SvFm, FmIndexBuilder};

    /// 64-bit LCG, top two bits.
    fn lcg_dna(n: usize, seed: u64) -> Vec<u8> {
        let mut s = seed;
        (0..n)
            .map(|_| {
                s = s
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(s >> 62) as usize]
            })
            .collect()
    }

    fn fixture(name: &str) -> Vec<u8> {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/data")
            .join(format!("{name}.fasta"));
        let (mut recs, _) = read_fasta(&path).unwrap();
        recs.remove(0).seq
    }

    /// `sview-fmindex` with the block type of its alphabet, kept as the blob
    /// it builds into; each locate includes `FmIndex::load` from the blob.
    struct Sv {
        blob: Vec<u8>,
        protein: bool,
    }

    impl Sv {
        fn build(text: &[u8], protein: bool) -> Sv {
            let blob = if protein {
                let syms: Vec<[u8; 1]> = b"ARNDCQEGHILKMFPSTWYV".iter().map(|&c| [c]).collect();
                let et = EncodingTable::from_symbols_with_wildcard(&syms);
                let b = FmIndexBuilder::<u32, Block5<u64>, EncodingTable>::new(
                    text.len(),
                    et.symbol_count(),
                    et,
                )
                .unwrap();
                let mut blob = vec![0; b.blob_size()];
                b.build(text.to_vec(), &mut blob).unwrap();
                blob
            } else {
                let et = EncodingTable::from_symbols_with_wildcard(&[b"A", b"C", b"G", b"T"]);
                let b = FmIndexBuilder::<u32, Block3<u64>, EncodingTable>::new(
                    text.len(),
                    et.symbol_count(),
                    et,
                )
                .unwrap();
                let mut blob = vec![0; b.blob_size()];
                b.build(text.to_vec(), &mut blob).unwrap();
                blob
            };
            Sv { blob, protein }
        }

        fn locate(&self, p: &[u8]) -> usize {
            if self.protein {
                SvFm::<u32, Block5<u64>, EncodingTable>::load(&self.blob)
                    .unwrap()
                    .locate(p)
                    .len()
            } else {
                SvFm::<u32, Block3<u64>, EncodingTable>::load(&self.blob)
                    .unwrap()
                    .locate(p)
                    .len()
            }
        }
    }

    /// 5 Mb random DNA (LCG seed 42); locate 10,000 20-mers taken from it.
    pub fn dna(c: &mut Criterion) {
        let text = lcg_dna(5_000_000, 42);
        let pats: Vec<&[u8]> = (0..10_000)
            .map(|i| {
                let p = (i * 499_979) % (text.len() - 20);
                &text[p..p + 20]
            })
            .collect();
        let mut g = c.benchmark_group("dna5mb");
        g.sample_size(10)
            .measurement_time(Duration::from_secs(20))
            .warm_up_time(Duration::from_secs(1));
        g.bench_function("build/fm-index", |b| {
            b.iter(|| FmIndexSeed::build(black_box(&text), Alphabet::Dna).unwrap())
        });
        g.bench_function("build/awry", |b| {
            b.iter(|| AwrySeed::build(black_box(&text), Alphabet::Dna).unwrap())
        });
        g.bench_function("build/sview-fmindex", |b| {
            b.iter(|| Sv::build(black_box(&text), false))
        });
        let f = FmIndexSeed::build(&text, Alphabet::Dna).unwrap();
        let a = AwrySeed::build(&text, Alphabet::Dna).unwrap();
        let s = Sv::build(&text, false);
        let want: usize = pats.iter().map(|p| f.locate(p).len()).sum();
        assert_eq!(want, pats.iter().map(|p| a.locate(p).len()).sum::<usize>());
        assert_eq!(want, pats.iter().map(|p| s.locate(p)).sum::<usize>());
        g.bench_function("locate10k_20mer/fm-index", |b| {
            b.iter(|| pats.iter().map(|p| f.locate(p).len()).sum::<usize>())
        });
        g.bench_function("locate10k_20mer/awry", |b| {
            b.iter(|| pats.iter().map(|p| a.locate(p).len()).sum::<usize>())
        });
        g.bench_function("locate10k_20mer/sview-fmindex", |b| {
            b.iter(|| pats.iter().map(|p| s.locate(p)).sum::<usize>())
        });
        g.finish();
    }

    /// Index P08581 and locate the k-mers of P00533 the way `seeds()` does
    /// (k = 8, step 4); each sample is one build plus all locates.
    pub fn prot(c: &mut Criterion) {
        let q = fixture("P00533");
        let t = fixture("P08581");
        let k = default_kmer(Mode::Global, q.len(), t.len());
        let step = (k / 2).max(1);
        let kmers: Vec<&[u8]> = (0..=q.len() - k)
            .step_by(step)
            .map(|i| &q[i..i + k])
            .collect();
        eprintln!(
            "P00533 {} aa, P08581 {} aa, k = {k}, {} k-mers",
            q.len(),
            t.len(),
            kmers.len()
        );
        let mut g = c.benchmark_group("P00533_vs_P08581");
        g.sample_size(20);
        g.bench_function("build+locate/fm-index", |b| {
            b.iter(|| {
                let f = FmIndexSeed::build(&t, Alphabet::Protein).unwrap();
                kmers.iter().map(|p| f.locate(p).len()).sum::<usize>()
            })
        });
        g.bench_function("build+locate/awry", |b| {
            b.iter(|| {
                let a = AwrySeed::build(&t, Alphabet::Protein).unwrap();
                kmers.iter().map(|p| a.locate(p).len()).sum::<usize>()
            })
        });
        g.bench_function("build+locate/sview-fmindex", |b| {
            b.iter(|| {
                let s = Sv::build(&t, true);
                kmers.iter().map(|p| s.locate(p)).sum::<usize>()
            })
        });
        g.finish();
    }
}

#[cfg(not(target_arch = "wasm32"))]
criterion::criterion_group!(benches, native::dna, native::prot);
#[cfg(not(target_arch = "wasm32"))]
criterion::criterion_main!(benches);

#[cfg(target_arch = "wasm32")]
fn main() {}
