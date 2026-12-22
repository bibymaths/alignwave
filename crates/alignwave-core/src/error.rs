//! Error and warning types.

use std::fmt;

/// All errors produced by alignwave-core.
#[derive(Debug)]
pub enum AwError {
    Io(std::io::Error),
    Parse {
        file: String,
        line: usize,
        msg: String,
    },
    InvalidInput(String),
    Store(String),
    Unsupported(String),
    /// A plot could not be rendered (charton, SVG parsing, PDF or PNG
    /// conversion failed).
    Plot(String),
}

pub type Result<T> = std::result::Result<T, AwError>;

impl fmt::Display for AwError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            AwError::Io(e) => write!(f, "I/O error: {e}"),
            AwError::Parse { file, line, msg } => write!(f, "{file}:{line}: {msg}"),
            AwError::InvalidInput(m) => write!(f, "invalid input: {m}"),
            AwError::Store(m) => write!(f, "store error: {m}"),
            AwError::Unsupported(m) => write!(f, "unsupported: {m}"),
            AwError::Plot(m) => write!(f, "plot error: {m}"),
        }
    }
}

impl std::error::Error for AwError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            AwError::Io(e) => Some(e),
            _ => None,
        }
    }
}

impl From<std::io::Error> for AwError {
    fn from(e: std::io::Error) -> Self {
        AwError::Io(e)
    }
}

/// A non-fatal note about a change made to the input; lands in `manifest.json`.
#[derive(Debug, Clone, PartialEq)]
pub struct Warning {
    pub code: &'static str,
    pub message: String,
}

/// Every [`Warning::code`] alignwave emits: core's, plus `ignored_records`
/// (the CLI's and the browser's input readers, for records beyond the two
/// a pairwise run takes). Bindings that take warnings back from their host
/// (the browser's bundle request) accept exactly these codes. A test
/// checks that every `code: "..."` in core's sources is listed.
pub const WARNING_CODES: &[&str] = &[
    "invalid_utf8_header",
    "lowercase",
    "gap_in_input",
    "unknown_residue",
    "utf8_bom",
    "cr_line_endings",
    "matrix_fallback",
    "u_scored_as_t",
    "matrix_alphabet_mismatch",
    "asymmetric_matrix",
    "duplicate_id",
    "ignored_records",
    "gap_search",
    "refine_no_improvement",
    "anchored_alignment",
    "anchoring_fallback",
    "anchoring_unsupported_mode",
    "seed_kmers_filtered",
    "local_support_approx",
    // Bundle writer notes (manifest only).
    "dp_tiles_skipped_no_store",
    "dp_heatmap_skipped_no_store",
    "dp_heatmap_skipped_large",
    "dp_heatmap_skipped_replay_mismatch",
    "full_matrix_skipped",
];

impl Warning {
    /// `code` as the `&'static str` of [`WARNING_CODES`], or `None` for a
    /// code alignwave never emits.
    pub fn known_code(code: &str) -> Option<&'static str> {
        WARNING_CODES.iter().copied().find(|k| *k == code)
    }
}
