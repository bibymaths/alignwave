//! Checks of the inputs against the scoring: residues a matrix does not
//! have, alphabet versus matrix kind, and the `i32` score range of a DP.

use super::{GapModel, Lookup, SubstMatrix};
use crate::alphabet::{detect_alphabet, Alphabet};
use crate::dp::NEG_INF;
use crate::{AwError, Result, SeqRecord, Warning};

/// At most this many record ids are named in one warning.
const NAMED: usize = 5;

fn name_records(ids: &[&str]) -> String {
    let mut s = ids
        .iter()
        .take(NAMED)
        .map(|i| format!("'{i}'"))
        .collect::<Vec<_>>()
        .join(", ");
    if ids.len() > NAMED {
        s.push_str(&format!(" and {} more", ids.len() - NAMED));
    }
    s
}

/// The warnings of scoring `records` with `matrix`, at most one per code:
///
/// - `matrix_fallback`: residues that are not in the matrix, with each
///   letter's count; they score as the matrix's `*`, `N` or `X` row, or as
///   its minimum when it has none of those.
/// - `u_scored_as_t`: `U` residues scored as `T` by a nucleotide matrix
///   without a `U` row.
/// - `asymmetric_matrix`: the matrix has a pair with `M[a][b] != M[b][a]`
///   (the result then depends on the order of the inputs).
/// - `matrix_alphabet_mismatch`: records whose detected alphabet
///   ([`detect_alphabet`]) is protein under a nucleotide matrix, or DNA/RNA
///   under a protein matrix.
///
/// Every record is checked; each warning names up to five records and
/// counts the rest. LCS mode scores no matrix and is not checked.
pub fn matrix_warnings(records: &[&SeqRecord], matrix: &SubstMatrix) -> Vec<Warning> {
    let mut fallback = [0u64; 256];
    let mut fb_ids: Vec<&str> = Vec::new();
    let mut u_count = 0u64;
    let mut u_ids: Vec<&str> = Vec::new();
    let mut mismatch: Vec<&str> = Vec::new();
    let mut mismatch_kind = Alphabet::Protein;
    for r in records {
        let mut counts = [0u64; 256];
        for &c in &r.seq {
            counts[c as usize] += 1;
        }
        let (mut fb, mut u) = (false, false);
        for (b, &k) in counts.iter().enumerate() {
            if k == 0 {
                continue;
            }
            match matrix.lookup(b as u8) {
                Lookup::Own => {}
                Lookup::AsT => {
                    u_count += k;
                    u = true;
                }
                Lookup::Fallback => {
                    fallback[(b as u8).to_ascii_uppercase() as usize] += k;
                    fb = true;
                }
            }
        }
        if fb {
            fb_ids.push(&r.id);
        }
        if u {
            u_ids.push(&r.id);
        }
        let alpha = detect_alphabet(&r.seq);
        let protein = alpha == Alphabet::Protein;
        if protein == matrix.is_nucleotide() {
            if mismatch.is_empty() {
                mismatch_kind = alpha;
            }
            mismatch.push(&r.id);
        }
    }
    let mut out = Vec::new();
    if let Some((a, b)) = matrix.asymmetry() {
        out.push(Warning {
            code: "asymmetric_matrix",
            message: format!(
                "matrix '{}' is not symmetric ('{}' vs '{}' scores {}, '{}' vs '{}' scores {}): \
                 results depend on the order of the inputs",
                matrix.name,
                a as char,
                b as char,
                crate::from_units(matrix.score(a, b) as i64),
                b as char,
                a as char,
                crate::from_units(matrix.score(b, a) as i64)
            ),
        });
    }
    if !fb_ids.is_empty() {
        let letters = fallback
            .iter()
            .enumerate()
            .filter(|(_, &k)| k > 0)
            .map(|(b, k)| {
                let c = b as u8;
                if c.is_ascii_graphic() {
                    format!("'{}' x{k}", c as char)
                } else {
                    format!("byte 0x{c:02x} x{k}")
                }
            })
            .collect::<Vec<_>>()
            .join(", ");
        let row = match matrix.fallback_row() {
            Some(c) => format!("its '{}' row", c as char),
            None => "its minimum score".to_string(),
        };
        out.push(Warning {
            code: "matrix_fallback",
            message: format!(
                "residues not in matrix '{}' were scored as {row}: {letters} (in record(s) {})",
                matrix.name,
                name_records(&fb_ids)
            ),
        });
    }
    if u_count > 0 {
        out.push(Warning {
            code: "u_scored_as_t",
            message: format!(
                "{u_count} 'U' residue(s) were scored as 'T' by nucleotide matrix '{}' (in record(s) {})",
                matrix.name,
                name_records(&u_ids)
            ),
        });
    }
    if !mismatch.is_empty() {
        let (looks, kind) = if matrix.is_nucleotide() {
            ("protein", "a nucleotide")
        } else {
            match mismatch_kind {
                Alphabet::Rna => ("RNA", "a protein"),
                _ => ("DNA", "a protein"),
            }
        };
        out.push(Warning {
            code: "matrix_alphabet_mismatch",
            message: format!(
                "record(s) {} look like {looks} but matrix '{}' is {kind} matrix",
                name_records(&mismatch),
                matrix.name
            ),
        });
    }
    out
}

/// Largest magnitude a DP of this crate lets a real score reach, in
/// quarter units: half of `-NEG_INF` (`2^28`), so sums of a real value and
/// one more step can never meet the `NEG_INF` / `i32::MAX` clamps.
pub const MAX_SCORE_UNITS: i64 = -(NEG_INF as i64) / 2;

/// Check that a full DP of `m x n` cells under `sub_min..=sub_max` (the
/// substitution scores, quarter units) and `gaps` stays inside the `i32`
/// range the DP clamps at ([`MAX_SCORE_UNITS`]).
///
/// The best score of any cell is at most `min(m, n) * max(sub_max, 0)`;
/// it is at least the all-gap path's, `2 * open + (m + n) * extend`, and a
/// candidate adds at most one more `open` or `sub_min`. Both bounds must be
/// below [`MAX_SCORE_UNITS`], otherwise `InvalidInput` naming the limit.
pub fn check_score_range(
    m: usize,
    n: usize,
    sub_min: i32,
    sub_max: i32,
    gaps: GapModel,
) -> Result<()> {
    let (m, n) = (m as i128, n as i128);
    let pos = m.min(n) * sub_max.max(0) as i128;
    let neg = 3 * (gaps.open as i128).abs()
        + (m + n) * (gaps.extend as i128).abs()
        + (sub_min.min(0) as i128).abs();
    let lim = MAX_SCORE_UNITS as i128;
    if pos >= lim || neg >= lim {
        return Err(AwError::InvalidInput(format!(
            "a {m} x {n} DP with these scores can reach a score beyond the supported range \
             (+-{} points); use shorter sequences, smaller scores, or anchoring",
            MAX_SCORE_UNITS / super::SCALE as i64
        )));
    }
    Ok(())
}

impl SubstMatrix {
    /// Smallest and largest score over every slot, quarter units.
    pub fn score_bounds(&self) -> (i32, i32) {
        let s = self.size();
        let mut lo = i32::MAX;
        let mut hi = i32::MIN;
        for x in 0..s {
            for y in 0..s {
                let v = self.score_idx(x as u8, y as u8);
                lo = lo.min(v);
                hi = hi.max(v);
            }
        }
        (lo, hi)
    }
}
