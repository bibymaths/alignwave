//! Input and output.

pub mod fasta;

pub use fasta::{make_ids_unique, parse_fasta, read_fasta, SeqRecord};
