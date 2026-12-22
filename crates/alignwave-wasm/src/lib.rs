//! WebAssembly bindings of alignwave for the browser app's Web Workers.
//!
//! The browser drives the tiled DP itself: a pool of workers, each with its
//! own instance of this module, computes tiles ([`compute_tile`]) and an
//! orchestrator worker schedules the wavefronts, keeps the tile boundaries
//! in OPFS (dpbin bytes, [`encode_tile`]) and runs the traceback
//! ([`traceback`]), which reads them back through a JS callback. The whole
//! protocol, every message and the OPFS layout are in
//! `docs/worker-protocol.md`.
//!
//! Conventions of every export:
//!
//! - Arguments and results are plain JS objects, arrays and typed arrays
//!   (no classes). Boundaries are `Int32Array`s in planar layout: the `h`
//!   layer, then `e`, then `f`, so a top boundary of a tile `w` wide has
//!   `3 * (w + 1)` values and a left one `3 * h`.
//! - State lives in a per-instance registry keyed by `u32` handles (jobs,
//!   MSA sessions, results, opened bundles); [`free_job`] frees any handle.
//! - Errors are thrown as a JS `Error` whose message is the
//!   [`alignwave_core::AwError`] text (`invalid input: ...`,
//!   `store error: ...`). Bad input never panics: lengths, handles, tile
//!   indices and boundary values are checked first.
//! - Scores in results are reported units (internal / 4) unless the key
//!   ends in `_units` (internal quarter units).

mod bundle;
mod convert;
mod job;
mod msa;
mod registry;
mod tile;
mod walk;

pub use bundle::{build_bundle, bundle_file, open_bundle, render_plot};
pub use job::{
    align_pairwise, compute_tile, finish_pairwise, forward_summary, job_from_spec, job_spec,
    plan_pairwise, recompute_tile, record_tile, tile_deps, traceback, wavefront,
};
pub use msa::{msa_complete_merge, msa_finish, msa_next_merge, plan_msa};
pub use tile::{decode_tile, encode_tile};
pub use walk::{
    mosaic_add, mosaic_begin, mosaic_missing, mosaic_values, traceback_begin, traceback_step,
};

use alignwave_core::{AwError, KernelKind};
use wasm_bindgen::prelude::*;

use convert::{err, matrix_from_spec, parse_records, to_js, MatrixSpec};

/// Library version, for the browser app's about box.
#[wasm_bindgen]
pub fn version() -> String {
    alignwave_core::VERSION.to_string()
}

/// The kernel every DP of this build runs: `"simd128"` when the module was
/// built with `-C target-feature=+simd128` (the release build), otherwise
/// `"scalar"`. Plans and results name it too.
#[wasm_bindgen]
pub fn kernel_name() -> String {
    KernelKind::Auto
        .resolve()
        .unwrap_or(KernelKind::Scalar)
        .name()
        .to_string()
}

/// Free the entry behind `handle` (a job, MSA session, result or opened
/// bundle). Errors: an unknown or already freed handle.
#[wasm_bindgen]
pub fn free_job(handle: u32) -> Result<(), JsError> {
    registry::remove(handle).map_err(err)
}

/// Read FASTA inputs: `files` is `Array<{name: string, bytes: Uint8Array}>`
/// (plain or gzip, by magic bytes), as the CLI reads them, for `kind`
/// `"pairwise"` or `"msa"`. Ids are made unique within each file and, for
/// `"msa"` only, then across files, with a `duplicate_id` warning per
/// rename: as the CLI's `align` (whose run ids and file names use the
/// per-file ids) and `msa` do.
///
/// Returns `{records, warnings, alphabet}`: each record
/// `{id, description, original_header, seq, source_file, length,
/// alphabet}` (`seq` a string; `source_file` the file's name), each warning
/// `{code, message}`, and `alphabet` (`"dna"`, `"rna"` or `"protein"`)
/// detected over every record. A file without records is an error naming
/// it.
#[wasm_bindgen]
pub fn parse_inputs(files: JsValue, kind: &str) -> Result<JsValue, JsError> {
    let across = match kind {
        "pairwise" => false,
        "msa" => true,
        _ => {
            return Err(err(AwError::InvalidInput(format!(
                "parse_inputs kind '{kind}' (pairwise or msa)"
            ))))
        }
    };
    convert::parse_inputs(files, across).map_err(err)
}

/// [`alignwave_core::msa::library_memory_estimate`]: estimated peak bytes
/// of the Library builder for `n_seqs` sequences of `total_len` residues in
/// all at tile side `tile` (a JS number, exact below 2^53): the
/// expected-case model fitted to the measured peaks (docs/benchmarks.md)
/// times a 2x safety margin, capped by the derived worst-case bound.
#[wasm_bindgen]
pub fn library_memory_estimate(n_seqs: u32, total_len: f64, tile: u32) -> f64 {
    let total = if total_len.is_finite() && total_len > 0.0 {
        total_len.min(usize::MAX as f64) as usize
    } else {
        0
    };
    alignwave_core::msa::library_memory_estimate(n_seqs as usize, total, tile as usize) as f64
}

/// [`alignwave_core::msa::library_recommended`]: whether the Library
/// builder's estimate for `records` (as [`parse_inputs`] returns them) at
/// tile side `tile` is within [`library_default_max_bytes`]. The web app
/// warns and leaves the builder out by default when it is not.
#[wasm_bindgen]
pub fn library_recommended(records: JsValue, tile: u32) -> Result<bool, JsError> {
    let seqs = parse_records(records).map_err(err)?;
    Ok(alignwave_core::msa::library_recommended(
        &seqs,
        tile as usize,
    ))
}

/// [`alignwave_core::msa::LIBRARY_DEFAULT_MAX_BYTES`] (1 GiB).
#[wasm_bindgen]
pub fn library_default_max_bytes() -> f64 {
    alignwave_core::msa::LIBRARY_DEFAULT_MAX_BYTES as f64
}

/// The reference gap model the MSA gap search scores candidates under for
/// `matrix` (a built-in name or `{name, text}` NCBI matrix):
/// `{open, extend}` in reported units, or `null` when the matrix has none
/// (then `plan_msa` needs the `ref_gaps` option to search).
#[wasm_bindgen]
pub fn reference_gaps(matrix: JsValue) -> Result<JsValue, JsError> {
    let spec: MatrixSpec = serde_wasm_bindgen::from_value(matrix)
        .map_err(|e| err(AwError::InvalidInput(format!("matrix: {e}"))))?;
    let m = matrix_from_spec(&spec).map_err(err)?;
    match alignwave_core::msa::reference_gaps(&m) {
        Some(g) => to_js(&convert::gaps_json(g)).map_err(err),
        None => Ok(JsValue::NULL),
    }
}
