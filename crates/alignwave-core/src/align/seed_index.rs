//! Exact-match indexes over the target sequence, for seeding.
//!
//! The index is never hand-rolled: [`FmIndexSeed`] wraps the `fm-index`
//! crate (all targets, wasm32 included) and [`AwrySeed`] wraps `awry`
//! (native only, optional feature `awry`). See `docs/fmindex-choice.md`.

use fm_index::{FMIndexWithLocate, MatchWithLocate, Search, Text};

use crate::{Alphabet, AwError, Result};

/// An exact substring index over one text.
pub trait SeedIndex: Send + Sync {
    /// Index `text`. `alpha` is the text's alphabet; every byte value is
    /// accepted whatever the alphabet (FASTA input is uppercase letters and
    /// `*`, which includes `N`, `X` and other ambiguity codes).
    fn build(text: &[u8], alpha: Alphabet) -> Result<Self>
    where
        Self: Sized;

    /// Every start position of `pattern` in the text, ascending (overlapping
    /// occurrences included). An empty pattern has no occurrences.
    fn locate(&self, pattern: &[u8]) -> Vec<usize>;

    /// Number of occurrences of `pattern`, `== locate(pattern).len()`, but
    /// without locating them (cheap even for very repetitive patterns).
    fn count(&self, pattern: &[u8]) -> usize;
}

/// FM-index from the `fm-index` crate (SA-IS construction, wavelet matrix
/// over the BWT, suffix array sampled every `2^2` positions).
///
/// The crate needs a text over `1..=sigma` terminated by a single `0`, so
/// the bytes present in the text are remapped to a dense alphabet
/// `1..=sigma` in byte order. A pattern byte that does not occur in the text
/// cannot match, so such a pattern has no occurrences.
pub struct FmIndexSeed {
    /// `None` for an empty text.
    index: Option<FMIndexWithLocate<u8>>,
    /// Byte -> dense code, 0 for bytes absent from the text.
    code: [u8; 256],
}

/// Suffix array sampling level of [`FmIndexSeed`] (keep every 4th entry).
const FM_SAMPLING_LEVEL: usize = 2;

impl SeedIndex for FmIndexSeed {
    fn build(text: &[u8], _alpha: Alphabet) -> Result<Self> {
        let mut seen = [false; 256];
        for &c in text {
            seen[c as usize] = true;
        }
        if seen.iter().all(|&s| s) {
            // Codes 1..=256 do not fit in u8; FASTA input never gets here.
            return Err(AwError::InvalidInput(
                "seed index: the text uses all 256 byte values".into(),
            ));
        }
        let mut code = [0u8; 256];
        let mut sigma = 0u8;
        for (c, _) in seen.iter().enumerate().filter(|(_, &s)| s) {
            sigma += 1;
            code[c] = sigma;
        }
        if text.is_empty() {
            return Ok(FmIndexSeed { index: None, code });
        }
        let mut t: Vec<u8> = Vec::with_capacity(text.len() + 1);
        t.extend(text.iter().map(|&c| code[c as usize]));
        t.push(0);
        let index = FMIndexWithLocate::new(&Text::with_max_character(t, sigma), FM_SAMPLING_LEVEL)
            .map_err(|e| AwError::InvalidInput(format!("seed index: {e}")))?;
        Ok(FmIndexSeed {
            index: Some(index),
            code,
        })
    }

    fn locate(&self, pattern: &[u8]) -> Vec<usize> {
        let Some(index) = &self.index else {
            return Vec::new();
        };
        if pattern.is_empty() || pattern.iter().any(|&c| self.code[c as usize] == 0) {
            return Vec::new();
        }
        let search = index.search(self.encode(pattern));
        let mut hits: Vec<usize> = search.iter_matches().map(|m| m.locate()).collect();
        hits.sort_unstable();
        hits
    }

    fn count(&self, pattern: &[u8]) -> usize {
        let Some(index) = &self.index else {
            return 0;
        };
        if pattern.is_empty() || pattern.iter().any(|&c| self.code[c as usize] == 0) {
            return 0;
        }
        index.search(self.encode(pattern)).count()
    }
}

impl FmIndexSeed {
    /// `pattern` in dense codes; every byte must occur in the text.
    fn encode(&self, pattern: &[u8]) -> Vec<u8> {
        pattern.iter().map(|&c| self.code[c as usize]).collect()
    }
}

#[cfg(all(not(target_arch = "wasm32"), feature = "awry"))]
pub use awry_seed::AwrySeed;

#[cfg(all(not(target_arch = "wasm32"), feature = "awry"))]
mod awry_seed {
    use awry::alphabet::SymbolAlphabet;
    use awry::fm_index::{FmBuildArgs, FmIndex};

    use super::SeedIndex;
    use crate::{Alphabet, AwError, Result};

    const DNA_CORE: &[u8] = b"ACGT";
    const AA_CORE: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";

    /// FM-index from the `awry` crate (AVX2/NEON rank, k-mer lookup table).
    /// Native only, feature `awry`.
    ///
    /// awry builds from a FASTA file and knows only `ACGT` (+ `N`) or the 20
    /// amino acids (+ `X`), so:
    /// - the text is written to a private temporary directory
    ///   (`tempfile::tempdir`, unpredictable name; removed
    ///   again before `build` returns), with every byte outside the core
    ///   alphabet replaced by the ambiguity code (`U` counts as `T` for
    ///   DNA/RNA), and padded with core symbols to at least 64 bytes
    ///   (awry's suffix array builder panics on very short texts);
    /// - every hit is verified against the original text, so `locate` never
    ///   reports a false occurrence;
    /// - a pattern with a byte outside the core alphabet has no occurrences
    ///   here (a deliberate difference from [`super::FmIndexSeed`]: such
    ///   k-mers are useless as anchors anyway).
    ///
    /// On x86_64 awry's kernels use AVX2 unconditionally. A text made almost
    /// entirely of ambiguity codes made awry 0.3.1 hang while building
    /// (seen with 1 base + 63 `N`), so prefer [`super::FmIndexSeed`] for such
    /// input.
    pub struct AwrySeed {
        index: Option<FmIndex>,
        text: Vec<u8>,
        core: &'static [u8],
        rna_to_dna: bool,
    }

    /// Texts are padded to at least this length for awry.
    const AWRY_MIN_TEXT: usize = 64;

    impl SeedIndex for AwrySeed {
        fn build(text: &[u8], alpha: Alphabet) -> Result<Self> {
            let (core, amb, sym, rna_to_dna) = match alpha {
                Alphabet::Dna | Alphabet::Rna => (DNA_CORE, b'N', SymbolAlphabet::Nucleotide, true),
                Alphabet::Protein => (AA_CORE, b'X', SymbolAlphabet::Amino, false),
            };
            let norm = |c: u8| {
                let c = if rna_to_dna && c == b'U' { b'T' } else { c };
                if core.contains(&c) {
                    c
                } else {
                    amb
                }
            };
            if text.is_empty() {
                return Ok(AwrySeed {
                    index: None,
                    text: Vec::new(),
                    core,
                    rna_to_dna,
                });
            }
            let err = |e: &dyn std::fmt::Display| AwError::Store(format!("awry seed index: {e}"));
            // An unpredictable, freshly created private directory.
            let tmp = tempfile::tempdir().map_err(|e| err(&e))?;
            let dir = tmp.path();
            let built = (|| {
                let fa = dir.join("text.fa");
                let mut s = b">t\n".to_vec();
                s.extend(text.iter().map(|&c| norm(c)));
                // libsufr panics on very short texts: pad with the core
                // symbols in turn (an ambiguity-code padding made awry hang).
                // Hits are verified against `text`, so padding never matches.
                s.extend(
                    core.iter()
                        .cycle()
                        .take(AWRY_MIN_TEXT.saturating_sub(text.len())),
                );
                s.push(b'\n');
                std::fs::write(&fa, s).map_err(|e| err(&e))?;
                let args = FmBuildArgs {
                    input_file_src: fa,
                    suffix_array_output_src: Some(dir.join("text.sufr")),
                    suffix_array_compression_ratio: None,
                    lookup_table_kmer_len: None,
                    alphabet: sym,
                    max_query_len: None,
                    remove_intermediate_suffix_array_file: true,
                };
                FmIndex::new(&args).map_err(|e| err(&e))
            })();
            let _ = tmp.close();
            Ok(AwrySeed {
                index: Some(built?),
                text: text.to_vec(),
                core,
                rna_to_dna,
            })
        }

        fn locate(&self, pattern: &[u8]) -> Vec<usize> {
            let (Some(index), Some(q)) = (&self.index, self.query(pattern)) else {
                return Vec::new();
            };
            let mut hits: Vec<usize> = index
                .locate_string(&q)
                .into_iter()
                .map(|l| l.local_position())
                .filter(|&p| self.text.get(p..p + pattern.len()) == Some(pattern))
                .collect();
            hits.sort_unstable();
            hits.dedup();
            hits
        }

        /// awry's `count_string`. A core-only pattern cannot match an
        /// ambiguity code, so the normalised text has exactly the original
        /// occurrences, except in the padding of a short text: there (text
        /// shorter than 64) the count comes from [`SeedIndex::locate`].
        fn count(&self, pattern: &[u8]) -> usize {
            let (Some(index), Some(q)) = (&self.index, self.query(pattern)) else {
                return 0;
            };
            if self.text.len() < AWRY_MIN_TEXT {
                return self.locate(pattern).len();
            }
            index.count_string(&q) as usize
        }
    }

    impl AwrySeed {
        /// The pattern as awry sees it (`U` -> `T` for DNA/RNA), or `None`
        /// when it is empty or has a byte outside the core alphabet.
        fn query(&self, pattern: &[u8]) -> Option<String> {
            let q: Vec<u8> = pattern
                .iter()
                .map(|&c| {
                    if self.rna_to_dna && c == b'U' {
                        b'T'
                    } else {
                        c
                    }
                })
                .collect();
            if q.is_empty() || q.iter().any(|c| !self.core.contains(c)) {
                return None;
            }
            Some(String::from_utf8(q).expect("core alphabet is ASCII"))
        }
    }
}
