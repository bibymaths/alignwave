//! Affine gap model.

use super::to_units;
use crate::{AwError, Result};

/// Gap penalties in quarter units, both `<= 0`. The first residue of a gap
/// costs `open`, each further residue costs `extend`.
///
/// DP code assumes `open <= extend` (opening costs at least as much as
/// extending), which [`GapModel::new`] enforces. The fields are public, so a
/// struct literal can bypass that check; the DP entry points `debug_assert!`
/// it.
/// Largest gap penalty magnitude, in quarter units (`2^20`, i.e. a
/// penalty of 262144): [`GapModel::new`] refuses larger ones, so a gap
/// chain cannot overflow the DP's `i32` range at any realistic length.
pub const MAX_GAP_UNITS: i32 = 1 << 20;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GapModel {
    pub open: i32,
    pub extend: i32,
}

impl GapModel {
    /// Build from user-facing penalties (non-positive multiples of 0.25,
    /// at most [`MAX_GAP_UNITS`] quarter units in magnitude).
    pub fn new(open: f64, extend: f64) -> Result<GapModel> {
        let (o, e) = (to_units(open)?, to_units(extend)?);
        if o < -MAX_GAP_UNITS || e < -MAX_GAP_UNITS {
            return Err(AwError::InvalidInput(format!(
                "gap penalties must be at least -{} (open {open}, extend {extend})",
                MAX_GAP_UNITS / 4
            )));
        }
        if o > 0 || e > 0 {
            return Err(AwError::InvalidInput(format!(
                "gap penalties must be <= 0 (open {open}, extend {extend})"
            )));
        }
        if o > e {
            return Err(AwError::InvalidInput(format!(
                "gap open ({open}) must be at least as negative as gap extend ({extend})"
            )));
        }
        Ok(GapModel { open: o, extend: e })
    }

    /// Linear gaps: every gap residue costs `g`.
    pub fn linear(g: f64) -> Result<GapModel> {
        GapModel::new(g, g)
    }
}
