//! Substitution matrices (NCBI text format) with quarter-unit scores.

use super::{to_units, SCALE};
use crate::{AwError, Result};

const NONE: u8 = 255;

/// Largest substitution score magnitude, in quarter units (`2^20`, a score
/// of 262144), as [`super::MAX_GAP_UNITS`] for gaps: larger values are an
/// error when a matrix is parsed or built.
pub const MAX_MATRIX_UNITS: i32 = 1 << 20;

const BUILTINS: [(&str, &str); 12] = [
    ("EDNAFULL", include_str!("../../data/matrices/EDNAFULL")),
    ("BLOSUM45", include_str!("../../data/matrices/BLOSUM45")),
    ("BLOSUM50", include_str!("../../data/matrices/BLOSUM50")),
    ("BLOSUM62", include_str!("../../data/matrices/BLOSUM62")),
    ("BLOSUM80", include_str!("../../data/matrices/BLOSUM80")),
    ("BLOSUM90", include_str!("../../data/matrices/BLOSUM90")),
    ("PAM30", include_str!("../../data/matrices/PAM30")),
    ("PAM40", include_str!("../../data/matrices/PAM40")),
    ("PAM70", include_str!("../../data/matrices/PAM70")),
    ("PAM120", include_str!("../../data/matrices/PAM120")),
    ("PAM200", include_str!("../../data/matrices/PAM200")),
    ("PAM250", include_str!("../../data/matrices/PAM250")),
];

/// How [`SubstMatrix::lookup`] scores one residue byte.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Lookup {
    /// One of the matrix's own residues.
    Own,
    /// `U` scored as `T` (nucleotide matrix without a `U` row).
    AsT,
    /// Not in the matrix: scored as its fallback row or minimum.
    Fallback,
}

/// A square substitution matrix; scores are in quarter units.
///
/// Residue lookup is case-insensitive. `U` scores as `T` when the matrix has no
/// `U` residue and is a nucleotide matrix (no `E F I L P Q`). Any other residue not in the matrix scores as the matrix's `*`
/// row, else `N`, else `X`; if none exists it scores as the matrix minimum.
#[derive(Debug, Clone)]
pub struct SubstMatrix {
    pub name: String,
    idx: [u8; 256],
    /// Number of indexable slots (row length of `table`): the real residues
    /// plus a virtual minimum-score slot when the matrix has no fallback row.
    size: usize,
    table: Vec<i32>,
    /// `own[b]`: byte `b` (either case) is one of the matrix's own residues.
    own: [bool; 256],
    /// `U`/`u` score as `T` (the RNA alias of a nucleotide matrix).
    u_alias: bool,
    /// The matrix has none of the protein-only letters `E F I L P Q`.
    nucleotide: bool,
    /// The row unknown residues score as: `Some(letter)` for the `*`, `N`
    /// or `X` row, `None` for the virtual matrix-minimum slot.
    fallback: Option<u8>,
}

impl SubstMatrix {
    /// Load a built-in matrix by (case-insensitive) name.
    pub fn builtin(name: &str) -> Result<SubstMatrix> {
        let up = name.to_ascii_uppercase();
        match BUILTINS.iter().find(|(n, _)| *n == up) {
            Some((n, text)) => SubstMatrix::from_ncbi(n, text),
            None => Err(AwError::InvalidInput(format!(
                "unknown matrix '{name}'; built-in matrices: {}",
                BUILTINS.map(|(n, _)| n).join(", ")
            ))),
        }
    }

    /// Parse the NCBI text format: `#` comments, a header row of residue
    /// letters, then one row per residue (`<letter> <integers...>`). Values are
    /// integers and are multiplied by [`SCALE`].
    pub fn from_ncbi(name: &str, text: &str) -> Result<SubstMatrix> {
        let perr = |line: usize, msg: String| AwError::Parse {
            file: name.to_string(),
            line,
            msg,
        };
        let mut letters: Vec<u8> = Vec::new();
        let mut vals: Vec<Vec<i32>> = Vec::new();
        let mut header_line = 0;
        for (i, raw) in text.lines().enumerate() {
            let ln = i + 1;
            let line = raw.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let toks: Vec<&str> = line.split_whitespace().collect();
            if letters.is_empty() {
                for t in &toks {
                    if t.len() != 1 || !t.as_bytes()[0].is_ascii_graphic() {
                        return Err(perr(ln, format!("bad header residue '{t}'")));
                    }
                    letters.push(t.as_bytes()[0].to_ascii_uppercase());
                }
                for (k, l) in letters.iter().enumerate() {
                    if letters[..k].contains(l) {
                        return Err(perr(ln, format!("duplicate residue '{}'", *l as char)));
                    }
                }
                header_line = ln;
                continue;
            }
            let row = vals.len();
            if row >= letters.len() {
                return Err(perr(ln, "more rows than header residues".into()));
            }
            if toks.len() != letters.len() + 1 {
                return Err(perr(
                    ln,
                    format!(
                        "row has {} values, expected {}",
                        toks.len().saturating_sub(1),
                        letters.len()
                    ),
                ));
            }
            if toks[0].as_bytes() != [letters[row]]
                && toks[0].as_bytes() != [letters[row].to_ascii_lowercase()]
            {
                return Err(perr(
                    ln,
                    format!(
                        "row label '{}' does not match header residue '{}'",
                        toks[0], letters[row] as char
                    ),
                ));
            }
            let mut r = Vec::with_capacity(letters.len());
            for t in &toks[1..] {
                let v: i32 = t
                    .parse()
                    .map_err(|_| perr(ln, format!("not an integer: '{t}'")))?;
                match v.checked_mul(SCALE) {
                    Some(u) if u.abs() <= MAX_MATRIX_UNITS => r.push(u),
                    _ => {
                        return Err(perr(
                            ln,
                            format!(
                                "value {v} out of range (matrix values must be within \
                                 +-{})",
                                MAX_MATRIX_UNITS / SCALE
                            ),
                        ))
                    }
                }
            }
            vals.push(r);
        }
        if letters.is_empty() {
            return Err(perr(1, "no header row".into()));
        }
        if vals.len() != letters.len() {
            return Err(perr(
                header_line,
                format!("{} rows for {} header residues", vals.len(), letters.len()),
            ));
        }
        let table: Vec<i32> = vals.into_iter().flatten().collect();
        Ok(Self::assemble(name, &letters, table))
    }

    /// Match/mismatch matrix over `alphabet` (match on identical residues).
    pub fn simple(matches: f64, mismatch: f64, alphabet: &[u8]) -> Result<SubstMatrix> {
        let (m, x) = (to_units(matches)?, to_units(mismatch)?);
        if m.abs() > MAX_MATRIX_UNITS || x.abs() > MAX_MATRIX_UNITS {
            return Err(AwError::InvalidInput(format!(
                "match/mismatch scores must be within +-{} (match {matches}, mismatch {mismatch})",
                MAX_MATRIX_UNITS / SCALE
            )));
        }
        let letters: Vec<u8> = alphabet.iter().map(|c| c.to_ascii_uppercase()).collect();
        for (k, l) in letters.iter().enumerate() {
            if letters[..k].contains(l) {
                return Err(AwError::InvalidInput(format!(
                    "duplicate residue '{}' in alphabet",
                    *l as char
                )));
            }
        }
        if letters.is_empty() {
            return Err(AwError::InvalidInput("empty alphabet".into()));
        }
        let n = letters.len();
        let mut table = vec![x; n * n];
        for i in 0..n {
            table[i * n + i] = m;
        }
        Ok(Self::assemble("simple", &letters, table))
    }

    fn assemble(name: &str, letters: &[u8], table: Vec<i32>) -> SubstMatrix {
        let n = letters.len();
        let mut idx = [NONE; 256];
        let mut own = [false; 256];
        for (k, &l) in letters.iter().enumerate() {
            idx[l as usize] = k as u8;
            idx[l.to_ascii_lowercase() as usize] = k as u8;
            own[l as usize] = true;
            own[l.to_ascii_lowercase() as usize] = true;
        }
        // RNA alias: U scores as T only for nucleotide matrices (no U and none
        // of the protein-only letters E F I L P Q).
        let protein = b"EFILPQ".iter().any(|c| idx[*c as usize] != NONE);
        let u_alias = !protein && idx[b'U' as usize] == NONE && idx[b'T' as usize] != NONE;
        if u_alias {
            idx[b'U' as usize] = idx[b'T' as usize];
            idx[b'u' as usize] = idx[b'T' as usize];
        }
        let fallback_letter = b"*NX".iter().copied().find(|c| idx[*c as usize] != NONE);
        let fallback = fallback_letter.map(|c| idx[c as usize]);
        let (stride, table, unknown) = match fallback {
            Some(f) => (n, table, f),
            None => {
                // Virtual extra slot scoring the matrix minimum.
                let min = table.iter().copied().min().unwrap_or(0);
                let s = n + 1;
                let mut t = vec![min; s * s];
                for i in 0..n {
                    t[i * s..i * s + n].copy_from_slice(&table[i * n..(i + 1) * n]);
                }
                (s, t, n as u8)
            }
        };
        for v in idx.iter_mut() {
            if *v == NONE {
                *v = unknown;
            }
        }
        SubstMatrix {
            name: name.to_string(),
            idx,
            size: stride,
            table,
            own,
            u_alias,
            nucleotide: !protein,
            fallback: fallback_letter,
        }
    }

    /// How residue byte `b` is scored: [`Lookup::Own`] for one of the
    /// matrix's residues (either case), [`Lookup::AsT`] for `U` under the
    /// RNA alias, [`Lookup::Fallback`] for anything else.
    pub fn lookup(&self, b: u8) -> Lookup {
        if self.own[b as usize] {
            Lookup::Own
        } else if self.u_alias && b.eq_ignore_ascii_case(&b'U') {
            Lookup::AsT
        } else {
            Lookup::Fallback
        }
    }

    /// `true` for a nucleotide matrix (none of the protein-only letters
    /// `E F I L P Q`).
    pub fn is_nucleotide(&self) -> bool {
        self.nucleotide
    }

    /// The letter of the row unknown residues score as (`*`, `N` or `X`),
    /// or `None` when they score as the matrix minimum.
    pub fn fallback_row(&self) -> Option<u8> {
        self.fallback
    }

    /// The first pair `(a, b)` with `M[a][b] != M[b][a]`, as letters.
    pub fn asymmetry(&self) -> Option<(u8, u8)> {
        let letters: Vec<u8> = (b'!'..=b'~').filter(|c| self.own[*c as usize]).collect();
        for (k, &a) in letters.iter().enumerate() {
            for &b in &letters[k + 1..] {
                if self.score(a, b) != self.score(b, a) {
                    return Some((a, b));
                }
            }
        }
        None
    }

    /// Score of aligning `a` with `b`, in quarter units.
    #[inline]
    pub fn score(&self, a: u8, b: u8) -> i32 {
        let (i, j) = (self.idx[a as usize] as usize, self.idx[b as usize] as usize);
        self.table[i * self.size + j]
    }

    /// Score by matrix indices (as returned by [`SubstMatrix::index`]).
    #[inline]
    pub fn score_idx(&self, x: u8, y: u8) -> i32 {
        self.table[x as usize * self.size + y as usize]
    }

    /// Row/column index of a residue (unknown residues map to the fallback
    /// slot). Always `< size()` for every byte value.
    #[inline]
    pub fn index(&self, a: u8) -> u8 {
        self.idx[a as usize]
    }

    /// Number of indexable slots, including the virtual unknown slot if any.
    pub fn size(&self) -> usize {
        self.size
    }
}
