//! The `.awb` result bundle (spec §7; layout and manifest schema in
//! `docs/formats.md`, "Result bundle").
//!
//! A bundle is a zip archive holding `manifest.json`, the inputs, the
//! alignments, trees, matrices, DP checkpoints (`dp/`), plots, reports and
//! `viewer.html`.
//!
//! # Layers
//!
//! - [`write_pairwise_bundle`] and [`write_msa_bundle`] assemble every file
//!   of a run into one [`BundleContents`]: an ordered file list plus the
//!   [`Manifest`]. Nothing is written yet. Its outputs share that list, so
//!   they always hold the same files: [`BundleContents::to_zip`] (memory,
//!   every target, the browser's export), [`BundleContents::write_bundle`]
//!   (a `.awb` file via [`BundleWriter`]) and [`write_outdir`] (the same
//!   tree unzipped, for `--outdir`).
//! - [`BundleBuilder`] is the zip writer (into memory by default, or any
//!   `Write + Seek`); [`BundleWriter`] wraps it for a file: it writes
//!   `<path>.awb.part` and renames it on `finish`, and any error deletes the
//!   `.part`.
//! - [`Bundle::open`] reads a bundle from bytes (all targets);
//!   [`Bundle::store`] gives a read-only [`crate::CheckpointStore`] over a
//!   run's tiles, so tiles can be recomputed from a bundle.
//!
//! # Paths
//!
//! Bundle paths are relative and `/`-separated. [`check_rel`] rejects an
//! empty path or component, `.` and `..` components, a leading `/`, a
//! backslash, a `:` (drive letters) and control characters, with
//! [`AwError::InvalidInput`]; the writer applies it to every path it adds
//! and the reader to every entry name (zip-slip).
//!
//! Run ids map to `dp/<dir>` ([`run_path`]): characters outside
//! `[A-Za-z0-9._-]` become `_`, and a name made only of dots gets them
//! replaced by `_` too. Within one bundle the mapping must be injective:
//! two run ids with the same directory are `InvalidInput` naming both.
//!
//! # Compression
//!
//! `dp/` entries are Stored (random access to tiles); the rest is Deflated
//! with the pure-Rust miniz_oxide backend. Entry times are the zip epoch
//! (1980-01-01) and modes 0644, so the same contents give the same bytes.

mod content;
mod manifest;
mod reader;
mod writer;

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

pub use content::{
    write_msa_bundle, write_pairwise_bundle, write_pairwise_bundle_pairs, PairResults,
    BLOCK_MIN_IDENTITY, BLOCK_MIN_LEN, SUPPORT_WINDOW,
};
pub use manifest::{Environment, InputEntry, Manifest, ManifestWarning, RunEntry, FORMAT_VERSION};
pub use reader::{Bundle, MAX_DP_ENTRY_BYTES, MAX_ENTRY_BYTES};
pub use writer::{BundleBuilder, BundleWriter};

use crate::dp::CheckpointStore;
use crate::{AwError, Result, Warning};

pub(crate) const MANIFEST: &str = "manifest.json";
pub(crate) const VIEWER: &str = "viewer.html";

/// Check a bundle path (see the module docs). Errors: [`AwError::InvalidInput`].
pub fn check_rel(rel: &str) -> Result<()> {
    let bad = |why: &str| {
        Err(AwError::InvalidInput(format!(
            "unsafe bundle path '{}': {why}",
            rel.escape_debug()
        )))
    };
    if rel.is_empty() {
        return bad("empty");
    }
    if rel.starts_with('/') {
        return bad("absolute");
    }
    if rel.contains('\\') {
        return bad("backslash");
    }
    if rel.contains(':') {
        return bad("':' (drive or stream name)");
    }
    if rel.chars().any(char::is_control) {
        return bad("control character");
    }
    for c in rel.split('/') {
        match c {
            "" => return bad("empty component"),
            "." | ".." => return bad("'.' or '..' component"),
            _ => {}
        }
    }
    Ok(())
}

/// A path-safe file or directory name: characters outside
/// `[A-Za-z0-9._-]` become `_`; an empty name or one made only of dots
/// has every character replaced by `_` (at least one).
pub(crate) fn safe_name(s: &str) -> String {
    let out: String = s
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-') {
                c
            } else {
                '_'
            }
        })
        .collect();
    if out.chars().all(|c| c == '.') {
        "_".repeat(out.len().max(1))
    } else {
        out
    }
}

pub(crate) fn run_dir(run_id: &str) -> String {
    safe_name(run_id)
}

/// The bundle directory of run `run_id`'s tiles: `dp/<dir>` (see the
/// module docs), e.g. `dp/pair-global-a-b`.
pub fn run_path(run_id: &str) -> String {
    format!("dp/{}", run_dir(run_id))
}

/// Options of [`write_pairwise_bundle`] and [`write_msa_bundle`].
#[derive(Debug, Clone, Default)]
pub struct BundleOptions {
    /// Also render every plot as PNG (`--png`); PDF and SVG always.
    pub png: bool,
    /// Omit `inputs/` (`--no-inputs`). The manifest still lists every input
    /// with its sha256.
    pub no_inputs: bool,
    /// Manifest `created_utc` (core never reads the clock).
    pub created_utc: String,
    /// Manifest `command`, also the submission XML's `commandLine`.
    pub command: String,
    /// The input files as `(name, bytes)`: hashed into the manifest and,
    /// unless `no_inputs`, copied to `inputs/<safe name>` (the last path
    /// component of `name`, made path-safe; two inputs with the same
    /// result are `InvalidInput`).
    pub input_files: Vec<(String, Vec<u8>)>,
    /// Warnings from reading the inputs (FASTA parsing, id renames); they
    /// lead the manifest's warnings.
    pub input_warnings: Vec<Warning>,
    /// Manifest `timings_ms`.
    pub timings_ms: BTreeMap<String, u64>,
    /// `viewer.html`, the self-contained viewer (supplied by the web app's
    /// build; any bytes).
    pub viewer_html: Vec<u8>,
    /// The bundle's file name (e.g. `result.awb`), for the submission XML's
    /// `outputLocation` and `jobId`; `result.awb` when empty.
    pub bundle_name: String,
    /// Manifest `environment` ([`Environment::native`] for the CLI and
    /// Python; the browser fills all four keys). `None` leaves it out. A
    /// `simd` left `None` is filled from the results' kernels.
    pub environment: Option<Environment>,
}

/// Where the checkpoint tiles of one run are.
pub enum RunStore<'a> {
    /// Any store (a [`crate::MemStore`] in the browser); tiles are written
    /// as dpbin with the run's mode and gaps.
    Store(&'a dyn CheckpointStore),
    /// A [`crate::DirStore`] run directory; its `*.awdp` files are copied
    /// as they are (nothing else in the directory is).
    Dir(PathBuf),
}

/// The checkpoint stores of a run's DP runs, by run id. A run without a
/// store gets no `dp/` tiles; when playback was on (the tiles were asked
/// for) the manifest gets warning `dp_tiles_skipped_no_store` naming it. (A pairwise run without a store
/// that is small enough still gets its matrices and heatmap: they are
/// recomputed by a forward pass into a [`crate::MemStore`].)
#[derive(Default)]
pub struct RunStores<'a> {
    map: BTreeMap<String, RunStore<'a>>,
}

impl<'a> RunStores<'a> {
    pub fn new() -> Self {
        RunStores::default()
    }

    /// Set the store of `run_id` (replacing an earlier one).
    pub fn insert(&mut self, run_id: &str, store: RunStore<'a>) {
        self.map.insert(run_id.to_string(), store);
    }

    pub(crate) fn get(&self, run_id: &str) -> Option<&RunStore<'a>> {
        self.map.get(run_id)
    }
}

/// Where a bundle file's bytes come from.
pub(crate) enum Source {
    Bytes(Vec<u8>),
    /// A tile file of a [`crate::DirStore`], read when written.
    File(PathBuf),
}

/// Every file of one bundle, in order, plus its manifest. Made by
/// [`write_pairwise_bundle`] / [`write_msa_bundle`]; the manifest can still
/// be edited (e.g. `timings_ms`) before writing.
pub struct BundleContents {
    pub(crate) files: Vec<(String, Source)>,
    pub(crate) viewer_html: Vec<u8>,
    pub manifest: Manifest,
}

impl BundleContents {
    /// Every path of the bundle in write order: the files, then
    /// `manifest.json` and `viewer.html`.
    pub fn paths(&self) -> Vec<String> {
        let mut v: Vec<String> = self.files.iter().map(|(p, _)| p.clone()).collect();
        v.push(MANIFEST.into());
        v.push(VIEWER.into());
        v
    }

    /// Visit every file but the manifest and viewer, with its bytes.
    fn each(&self, mut f: impl FnMut(&str, &[u8]) -> Result<()>) -> Result<()> {
        for (path, src) in &self.files {
            match src {
                Source::Bytes(b) => f(path, b)?,
                Source::File(p) => f(path, &std::fs::read(p)?)?,
            }
        }
        Ok(())
    }

    /// The bundle as zip bytes (all targets).
    pub fn to_zip(&self) -> Result<Vec<u8>> {
        let mut b = BundleBuilder::new();
        self.each(|p, bytes| b.entry(p, bytes))?;
        Ok(b.finish(&self.manifest, &self.viewer_html)?.into_inner())
    }

    /// Write the bundle file `path` with a [`BundleWriter`] (`.part`, then
    /// rename; nothing is left behind on error).
    pub fn write_bundle(&self, path: &Path) -> Result<()> {
        let mut w = BundleWriter::create(path)?;
        // On error `w` is dropped unfinished, which deletes the `.part`.
        self.each(|p, bytes| w.entry(p, bytes))?;
        w.finish(&self.manifest, &self.viewer_html)
    }
}

/// Write `contents` as a plain directory tree under `dir` (`--outdir`): the
/// same paths and bytes as the zip, `manifest.json` and `viewer.html`
/// included. Creates `dir` and the subdirectories; existing files are
/// overwritten.
///
/// Not atomic and no cleanup: files are written one by one, so an error
/// leaves the files written so far, and files of an earlier run in `dir`
/// that this bundle does not have stay. Use [`BundleContents::write_bundle`]
/// for an all-or-nothing result.
pub fn write_outdir(contents: &BundleContents, dir: &Path) -> Result<()> {
    let put = |rel: &str, bytes: &[u8]| -> Result<()> {
        check_rel(rel)?;
        let mut p = dir.to_path_buf();
        p.extend(rel.split('/'));
        if let Some(parent) = p.parent() {
            std::fs::create_dir_all(parent)?;
        }
        std::fs::write(&p, bytes)?;
        Ok(())
    };
    std::fs::create_dir_all(dir)?;
    contents.each(put)?;
    put(MANIFEST, &contents.manifest.to_json()?)?;
    put(VIEWER, &contents.viewer_html)
}
