//! Input and output.

pub mod dpbin;
pub mod fasta;
pub mod formats;

pub use crate::dp::{assemble_h, traceback_chars, CharMatrix, FullMatrix};
pub use dpbin::{
    mode_name, read_tile, read_tile_with_meta, write_tile, TileMeta, DPBIN_MAJOR, DPBIN_MINOR,
    MAX_TILE_BYTES,
};
pub use fasta::{make_ids_unique, parse_fasta, read_fasta, SeqRecord};
pub use formats::{
    write_clustal, write_fasta_aln, write_full_matrix_tsv, write_newick, write_pair_plain,
    write_pair_stats_json, write_stockholm, write_submission_xml, write_traceback_tsv,
    write_tsv_matrix, SubmissionInfo,
};
