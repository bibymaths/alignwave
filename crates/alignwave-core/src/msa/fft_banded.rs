//! FFT-seeded diagonal bands for [`super::Builder::FftBanded`].
//!
//! Each merge (upstream SequenceMSAligner `build_profile_fft`,
//! `src/main.cpp` at c56be4d, lines 1821–1857):
//!
//! 1. Consensus of each profile ([`consensus`], upstream
//!    `generate_consensus`, lines 1256–1283).
//! 2. Numeric signals of both consensus sequences ([`residue_signal`],
//!    upstream `encodeSequence`, lines 270–313).
//! 3. Cross-correlation by FFT ([`fft_diagonal`], upstream
//!    `fftCrossCorrelation`, lines 338–375) gives the best diagonal.
//! 4. A band of half-width [`fft_half_width`] around it ([`fft_band`],
//!    upstream `computeBandedAlignment`, lines 1668–1782, band test
//!    `|j − i − seed_offset| <= bw` at line 1720), widened so that it
//!    connects `(0, 0)` with `(m, n)`.
//! 5. The profile DP over the tiles touching the band
//!    ([`crate::TileMask::band`]); see [`super::build`].
//!
//! Deviations from upstream, each the smallest change that keeps the
//! band's meaning:
//!
//! - Sign of the offset. Upstream's peak index `k` satisfies
//!   `a[i + k] ≈ b[i]`, i.e. matching cells lie on diagonal `j − i = −k`, but
//!   upstream centres the band on `j − i = k`. [`fft_diagonal`] returns
//!   `−k`, the diagonal upstream documents (`seed_offset`, "diagonal offset
//!   (j − i)").
//! - Unreachable corner. Upstream falls back to the full DP when the band
//!   misses `(m, n)` (lines 1745–1747) and runs the full DP for sequences
//!   over 2000 residues (lines 1686–1690). Here the band is widened
//!   minimally instead, to the smallest diagonal range that also holds
//!   diagonals `0` and `n − m`, and sequences of any length are banded.
//! - Determinism. Correlations are rounded to 0.01 before taking the peak.
//!   Both encodings have at most one decimal, so every exact correlation is
//!   a multiple of 0.01 and the rounding only removes FFT round-off; ties go
//!   to the lowest index, as upstream's strict `>`. `rustfft` is built
//!   without its SIMD features, so every target computes the same values.

use super::{Msa, GAP};
use crate::{detect_alphabet, Alphabet, SeqRecord};
use rustfft::num_complex::Complex;
use rustfft::FftPlanner;

/// Minimum band half-width in diagonals: the `50` of upstream's MSA call
/// site `max(50, max(len) / 4)` (see [`fft_half_width`]).
pub const FFT_HALF_WIDTH: i64 = 50;

/// Band half-width of an `m x n` merge (`m`, `n` the two profiles' column
/// counts, i.e. their consensus lengths):
/// `min(max(`[`FFT_HALF_WIDTH`]`, max(m, n) / 4), max(m, n))`, integer
/// division. The inner term is upstream's MSA call site in
/// `build_profile_fft` (`src/main.cpp` at c56be4d, lines 1845–1847:
/// `std::max(50, std::max(consA.size(), consB.size()) / 4)`); the cap at
/// `max(m, n)` is `computeBandedAlignment`'s (lines 1680–1681).
pub fn fft_half_width(m: usize, n: usize) -> i64 {
    let mx = m.max(n) as i64;
    FFT_HALF_WIDTH.max(mx / 4).min(mx)
}

/// Upstream `encodeSequence` (lines 270–313): Kyte–Doolittle hydrophobicity
/// for proteins; for DNA and RNA purines `A`, `G` → +1 and pyrimidines `C`,
/// `T`, `U` → −1. Any other byte (gaps, ambiguity codes, lower case) is 0.
pub fn residue_signal(seq: &[u8], alphabet: Alphabet) -> Vec<f64> {
    seq.iter()
        .map(|&c| match alphabet {
            Alphabet::Protein => hydrophobicity(c),
            Alphabet::Dna | Alphabet::Rna => match c {
                b'A' | b'G' => 1.0,
                b'C' | b'T' | b'U' => -1.0,
                _ => 0.0,
            },
        })
        .collect()
}

fn hydrophobicity(c: u8) -> f64 {
    match c {
        b'A' => 1.8,
        b'R' => -4.5,
        b'N' => -3.5,
        b'D' => -3.5,
        b'C' => 2.5,
        b'Q' => -3.5,
        b'E' => -3.5,
        b'G' => -0.4,
        b'H' => -3.2,
        b'I' => 4.5,
        b'L' => 3.8,
        b'K' => -3.9,
        b'M' => 1.9,
        b'F' => 2.8,
        b'P' => -1.6,
        b'S' => -0.8,
        b'T' => -0.7,
        b'W' => -0.9,
        b'Y' => -1.3,
        b'V' => 4.2,
        _ => 0.0,
    }
}

/// The diagonal `j − i` (row `i` of `a`, column `j` of `b`) on which the
/// signals `a` and `b` correlate best.
///
/// As upstream `fftCrossCorrelation` (lines 338–375): both signals are
/// zero-padded to the smallest power of two `N >= a.len() + b.len()`,
/// `c = IFFT(FFT(a) · conj(FFT(b)))` so `c[k] = Σ a[i + k] · b[i]`, the
/// peak `k` is the first maximum (after rounding to 0.01, see the module
/// docs) and `k > N / 2` is read as `k − N`. Matching cells `(i + k, i)` lie
/// on diagonal `−k`, which is returned. Empty input gives 0.
pub fn fft_diagonal(a: &[f64], b: &[f64]) -> i64 {
    let len = a.len() + b.len();
    if a.is_empty() || b.is_empty() {
        return 0;
    }
    let mut n = 1usize;
    while n < len {
        n <<= 1;
    }
    let mut planner = FftPlanner::<f64>::new();
    let fwd = planner.plan_fft_forward(n);
    let inv = planner.plan_fft_inverse(n);
    let pad = |x: &[f64]| -> Vec<Complex<f64>> {
        let mut v = vec![Complex::new(0.0, 0.0); n];
        for (o, &s) in v.iter_mut().zip(x) {
            o.re = s;
        }
        v
    };
    let (mut fa, mut fb) = (pad(a), pad(b));
    fwd.process(&mut fa);
    fwd.process(&mut fb);
    let mut fc: Vec<Complex<f64>> = fa.iter().zip(&fb).map(|(x, y)| x * y.conj()).collect();
    inv.process(&mut fc);
    let mut best = (i64::MIN, 0usize);
    for (k, v) in fc.iter().enumerate() {
        // rustfft's inverse is unnormalised: divide by N as upstream does.
        let c = (v.re / n as f64 * 100.0).round() as i64;
        if c > best.0 {
            best = (c, k);
        }
    }
    let k = best.1 as i64;
    let k = if k > (n / 2) as i64 { k - n as i64 } else { k };
    -k
}

/// The band `(lo, hi, widened)` on diagonals `j − i` for an `m × n` merge
/// seeded at `diagonal`.
///
/// `diagonal` is clamped to `[−(m − 1), n − 1]` and the half-width is
/// [`fft_half_width`]`(m, n)` = `min(max(50, max(m, n) / 4), max(m, n))`,
/// as upstream (lines 1845–1847, 1680–1681 and 1692). The band is then
/// widened minimally to hold diagonal 0 (the start `(0, 0)`) and `n − m`
/// (the end `(m, n)`), so it contains a monotone path between them;
/// `widened` says whether that changed it.
pub fn fft_band(m: usize, n: usize, diagonal: i64) -> (i64, i64, bool) {
    let (mi, ni) = (m as i64, n as i64);
    let d = if m >= 1 && n >= 1 {
        diagonal.clamp(-(mi - 1), ni - 1)
    } else {
        0
    };
    let half = fft_half_width(m, n);
    let (lo, hi) = (d - half, d + half);
    let end = ni - mi;
    let (wlo, whi) = (lo.min(0).min(end), hi.max(0).max(end));
    (wlo, whi, (wlo, whi) != (lo, hi))
}

/// Upstream `generate_consensus` (lines 1256–1283): per column the most
/// frequent non-gap byte, the first row to reach the maximum winning ties;
/// `-` for an all-gap column.
pub(crate) fn consensus(msa: &Msa) -> Vec<u8> {
    (0..msa.len())
        .map(|c| {
            let mut counts = [0u32; 256];
            let (mut best, mut max) = (GAP, 0);
            for row in &msa.rows {
                let x = row[c];
                if x != GAP {
                    counts[x as usize] += 1;
                    if counts[x as usize] > max {
                        max = counts[x as usize];
                        best = x;
                    }
                }
            }
            best
        })
        .collect()
}

/// The encoding of a build: DNA/RNA signals if [`detect_alphabet`] calls the
/// concatenated inputs DNA or RNA, otherwise protein (upstream picks the
/// encoding from its global scoring mode).
pub(crate) fn signal_alphabet(seqs: &[SeqRecord]) -> Alphabet {
    let all: Vec<u8> = seqs.iter().flat_map(|s| s.seq.iter().copied()).collect();
    detect_alphabet(&all)
}

/// The band of one merge of `a` (rows) with `b` (columns).
pub(crate) fn merge_band(a: &Msa, b: &Msa, alphabet: Alphabet) -> (i64, i64) {
    let d = fft_diagonal(
        &residue_signal(&consensus(a), alphabet),
        &residue_signal(&consensus(b), alphabet),
    );
    let (lo, hi, _) = fft_band(a.len(), b.len(), d);
    (lo, hi)
}
