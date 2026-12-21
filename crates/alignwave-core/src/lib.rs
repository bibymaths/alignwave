//! Core library for alignwave.

pub mod alphabet;
pub mod error;
pub mod io;
pub mod progress;

pub use alphabet::{detect_alphabet, Alphabet};
pub use error::{AwError, Result, Warning};
pub use io::{make_ids_unique, parse_fasta, read_fasta, SeqRecord};
pub use progress::{NoProgress, ProgressEvent, ProgressSink};

/// Crate version, as recorded in result manifests.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
