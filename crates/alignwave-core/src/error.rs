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
