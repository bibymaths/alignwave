//! Scoring: substitution matrices, gap model and fixed-point units.
//!
//! All internal scores are `i32` in quarter units (`SCALE` = 4).

mod check;
mod gaps;
mod matrix;

pub use check::{check_score_range, matrix_warnings, MAX_SCORE_UNITS};
pub use gaps::{GapModel, MAX_GAP_UNITS};
pub use matrix::{Lookup, SubstMatrix, MAX_MATRIX_UNITS};

use crate::{Alphabet, AwError, Result};

/// Internal units per score point (quarter units).
pub const SCALE: i32 = 4;

/// Convert a user-facing score or penalty to internal units. Errors unless the
/// value is finite and a multiple of 0.25.
pub fn to_units(x: f64) -> Result<i32> {
    let u = x * SCALE as f64;
    if !x.is_finite() || u.fract() != 0.0 || u.abs() > i32::MAX as f64 {
        return Err(AwError::InvalidInput(format!(
            "score value {x} must be a finite multiple of 0.25"
        )));
    }
    Ok(u as i32)
}

/// Convert internal units back to a reported score.
pub fn from_units(u: i64) -> f64 {
    u as f64 / SCALE as f64
}

/// Name of the default built-in matrix for an alphabet.
pub fn default_matrix(alpha: Alphabet) -> &'static str {
    match alpha {
        Alphabet::Dna | Alphabet::Rna => "EDNAFULL",
        Alphabet::Protein => "BLOSUM62",
    }
}
