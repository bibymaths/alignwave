//! Core library for alignwave.

pub mod error;
pub mod progress;

pub use error::{AwError, Result, Warning};
pub use progress::{NoProgress, ProgressEvent, ProgressSink};

/// Crate version, as recorded in result manifests.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
