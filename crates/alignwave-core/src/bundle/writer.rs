//! Writing bundles: [`BundleBuilder`] (any `Write + Seek`, in memory by
//! default, all targets) and [`BundleWriter`] (a file, renamed into place
//! on success).

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{Cursor, Seek, Write};
use std::path::{Path, PathBuf};

use zip::write::SimpleFileOptions;
use zip::{CompressionMethod, ZipWriter};

use super::manifest::Manifest;
use super::{check_rel, run_dir, MANIFEST, VIEWER};
use crate::dp::{CheckpointStore, TileGrid, TileResult};
use crate::io::dpbin::{write_tile, TileMeta};
use crate::{AwError, Result};

pub(crate) fn zerr(e: zip::result::ZipError) -> AwError {
    match e {
        zip::result::ZipError::Io(e) => AwError::Io(e),
        other => AwError::InvalidInput(format!("zip: {other}")),
    }
}

/// Run id → bundle directory, injective: a second run id that maps to the
/// same directory (or the same run id twice) is [`AwError::InvalidInput`].
#[derive(Debug, Default, Clone)]
pub(crate) struct RunDirs {
    by_dir: BTreeMap<String, String>,
}

impl RunDirs {
    /// Register `run_id`; returns its directory name under `dp/`.
    pub(crate) fn register(&mut self, run_id: &str) -> Result<String> {
        let dir = run_dir(run_id);
        if let Some(prev) = self.by_dir.get(&dir) {
            return Err(AwError::InvalidInput(if prev == run_id {
                format!("run id '{run_id}' appears twice in one bundle")
            } else {
                format!("run ids '{prev}' and '{run_id}' collide: both map to dp/{dir}")
            }));
        }
        self.by_dir.insert(dir.clone(), run_id.to_string());
        Ok(dir)
    }
}

/// The `*.awdp` tile files of a [`crate::DirStore`] run directory, sorted
/// by name: regular files only, nothing else (no `.tmp` leftovers, no
/// stray files, no directories, no symlinks).
pub(crate) fn tile_files(root: &Path) -> Result<Vec<(String, PathBuf)>> {
    let rd = std::fs::read_dir(root).map_err(|e| {
        AwError::Store(format!("cannot read run directory {}: {e}", root.display()))
    })?;
    let mut out = Vec::new();
    for entry in rd {
        let entry = entry?;
        let Ok(name) = entry.file_name().into_string() else {
            continue;
        };
        if !name.ends_with(".awdp") || !entry.file_type()?.is_file() {
            continue;
        }
        out.push((name, entry.path()));
    }
    out.sort();
    Ok(out)
}

/// The dpbin bytes of every stored tile of `grid` in `store` (tiles the
/// store does not [`contain`](CheckpointStore::contains) are skipped: a
/// masked run has none there), as `(file name, bytes)`.
pub(crate) fn store_tiles(
    store: &dyn CheckpointStore,
    grid: TileGrid,
    meta: TileMeta,
) -> Result<Vec<(String, Vec<u8>)>> {
    let mut out = Vec::new();
    if grid.m == 0 || grid.n == 0 {
        return Ok(out);
    }
    if grid.tile == 0 {
        return Err(AwError::InvalidInput("bundle: tile size 0".into()));
    }
    for ti in 0..grid.tiles_r() {
        for tj in 0..grid.tiles_c() {
            if !store.contains(ti, tj) {
                continue;
            }
            let r = TileResult {
                bottom: store.bottom(ti, tj)?,
                right: store.right(ti, tj)?,
                best: store.best(ti, tj)?,
                lod: store.lod(ti, tj)?,
            };
            let mut bytes = Vec::new();
            write_tile(&mut bytes, &meta, &grid.coords(ti, tj), &r)?;
            out.push((format!("t_{ti}_{tj}.awdp"), bytes));
        }
    }
    Ok(out)
}

/// Zip writer of one bundle. The default `W` writes into memory, so the
/// browser can export; [`BundleWriter`] uses a file.
///
/// Entries: `dp/` entries are Stored (uncompressed, for random access),
/// everything else Deflated (pure-Rust miniz_oxide). Every entry has the
/// zip epoch as its time and mode 0644, so the same files give the same
/// bytes. Paths are checked ([`super::check_rel`]); `manifest.json` and
/// `viewer.html` are written by [`finish`](BundleBuilder::finish) only; a
/// path added twice is [`AwError::InvalidInput`].
pub struct BundleBuilder<W: Write + Seek = Cursor<Vec<u8>>> {
    zip: ZipWriter<W>,
    paths: BTreeSet<String>,
    runs: RunDirs,
}

impl BundleBuilder<Cursor<Vec<u8>>> {
    /// An in-memory bundle; [`finish`](BundleBuilder::finish) returns the
    /// cursor (`.into_inner()` gives the bytes).
    pub fn new() -> Self {
        BundleBuilder::from_writer(Cursor::new(Vec::new()))
    }
}

impl Default for BundleBuilder<Cursor<Vec<u8>>> {
    fn default() -> Self {
        Self::new()
    }
}

impl<W: Write + Seek> BundleBuilder<W> {
    /// A bundle written to `w`.
    pub fn from_writer(w: W) -> Self {
        BundleBuilder {
            zip: ZipWriter::new(w),
            paths: BTreeSet::new(),
            runs: RunDirs::default(),
        }
    }

    pub(crate) fn entry(&mut self, rel: &str, bytes: &[u8]) -> Result<()> {
        check_rel(rel)?;
        if !self.paths.insert(rel.to_string()) {
            return Err(AwError::InvalidInput(format!(
                "bundle path '{rel}' added twice"
            )));
        }
        let method = if rel.starts_with("dp/") {
            CompressionMethod::Stored
        } else {
            CompressionMethod::Deflated
        };
        let opts = SimpleFileOptions::default()
            .compression_method(method)
            .last_modified_time(zip::DateTime::default())
            .unix_permissions(0o644)
            .large_file(bytes.len() as u64 >= u32::MAX as u64);
        self.zip.start_file(rel, opts).map_err(zerr)?;
        self.zip.write_all(bytes)?;
        Ok(())
    }

    /// Add file `rel` (a relative `/`-separated path; see the module docs
    /// for the rules) with `bytes`. `manifest.json` and `viewer.html` are
    /// reserved.
    pub fn add(&mut self, rel: &str, bytes: &[u8]) -> Result<()> {
        if rel == MANIFEST || rel == VIEWER {
            return Err(AwError::InvalidInput(format!(
                "bundle path '{rel}' is written by finish"
            )));
        }
        self.entry(rel, bytes)
    }

    /// Copy the tile files (`*.awdp` only) of the [`crate::DirStore`] run
    /// directory `store_root` to `dp/<run dir>/` (see [`super::run_path`]).
    /// A run id already added, or one that maps to the same directory as
    /// another, is [`AwError::InvalidInput`].
    pub fn add_dir_store(&mut self, run_id: &str, store_root: &Path) -> Result<()> {
        let dir = self.runs.register(run_id)?;
        for (name, path) in tile_files(store_root)? {
            let bytes = std::fs::read(&path)?;
            self.entry(&format!("dp/{dir}/{name}"), &bytes)?;
        }
        Ok(())
    }

    /// Write the stored tiles of `grid` from any store (a
    /// [`crate::MemStore`] in the browser) as dpbin files with `meta` in
    /// their headers, under `dp/<run dir>/`. Same run id rules as
    /// [`add_dir_store`](BundleBuilder::add_dir_store).
    pub fn add_store(
        &mut self,
        run_id: &str,
        store: &dyn CheckpointStore,
        grid: TileGrid,
        meta: TileMeta,
    ) -> Result<()> {
        let dir = self.runs.register(run_id)?;
        for (name, bytes) in store_tiles(store, grid, meta)? {
            self.entry(&format!("dp/{dir}/{name}"), &bytes)?;
        }
        Ok(())
    }

    /// Write `manifest.json` and `viewer.html` and close the archive.
    pub fn finish(mut self, manifest: &Manifest, viewer_html: &[u8]) -> Result<W> {
        let json = manifest.to_json()?;
        self.entry(MANIFEST, &json)?;
        self.entry(VIEWER, viewer_html)?;
        self.zip.finish().map_err(zerr)
    }
}

/// A bundle file on disk. Everything is written to
/// `path.with_extension("awb.part")`, which [`finish`](BundleWriter::finish)
/// syncs and renames to `path`. Any error (in `add`, `add_dir_store`,
/// `add_store` or `finish`) deletes the `.part`, and so does dropping the
/// writer unfinished; after an error every call fails.
pub struct BundleWriter {
    inner: Option<BundleBuilder<File>>,
    part: PathBuf,
    target: PathBuf,
}

impl BundleWriter {
    /// Start writing the bundle `path`.
    pub fn create(path: &Path) -> Result<BundleWriter> {
        let part = path.with_extension("awb.part");
        let f = File::create(&part)?;
        Ok(BundleWriter {
            inner: Some(BundleBuilder::from_writer(f)),
            part,
            target: path.to_path_buf(),
        })
    }

    /// fsync the target's directory, so the rename survives a crash
    /// (Unix; elsewhere a no-op). On failure the bundle file is in place
    /// but its directory entry may not be durable; the error is returned.
    fn sync_parent(&self) -> Result<()> {
        #[cfg(unix)]
        {
            let parent = match self.target.parent() {
                Some(p) if !p.as_os_str().is_empty() => p,
                _ => Path::new("."),
            };
            File::open(parent)?.sync_all()?;
        }
        Ok(())
    }

    fn abort(&mut self) {
        // Close the file first (Windows cannot delete an open file).
        drop(self.inner.take());
        let _ = std::fs::remove_file(&self.part);
    }

    fn guard<T>(&mut self, f: impl FnOnce(&mut BundleBuilder<File>) -> Result<T>) -> Result<T> {
        let Some(b) = self.inner.as_mut() else {
            return Err(AwError::Store(
                "bundle writer failed earlier; its .part was deleted".into(),
            ));
        };
        let r = f(b);
        if r.is_err() {
            self.abort();
        }
        r
    }

    /// [`BundleBuilder::add`].
    pub fn add(&mut self, rel: &str, bytes: &[u8]) -> Result<()> {
        self.guard(|b| b.add(rel, bytes))
    }

    pub(crate) fn entry(&mut self, rel: &str, bytes: &[u8]) -> Result<()> {
        self.guard(|b| b.entry(rel, bytes))
    }

    /// [`BundleBuilder::add_dir_store`].
    pub fn add_dir_store(&mut self, run_id: &str, store_root: &Path) -> Result<()> {
        self.guard(|b| b.add_dir_store(run_id, store_root))
    }

    /// [`BundleBuilder::add_store`].
    pub fn add_store(
        &mut self,
        run_id: &str,
        store: &dyn CheckpointStore,
        grid: TileGrid,
        meta: TileMeta,
    ) -> Result<()> {
        self.guard(|b| b.add_store(run_id, store, grid, meta))
    }

    /// Write the manifest and viewer, sync, rename the `.part` to the
    /// target path and (Unix) fsync the target's directory. An error before
    /// the rename deletes the `.part`; a failing directory fsync after it
    /// is returned with the bundle file in place.
    pub fn finish(mut self, manifest: &Manifest, viewer_html: &[u8]) -> Result<()> {
        let Some(b) = self.inner.take() else {
            return Err(AwError::Store(
                "bundle writer failed earlier; its .part was deleted".into(),
            ));
        };
        let r = (|| -> Result<()> {
            {
                // Closed at the end of this block, before the rename
                // (Windows cannot rename an open file).
                let mut f = b.finish(manifest, viewer_html)?;
                f.flush()?;
                f.sync_all()?;
            }
            std::fs::rename(&self.part, &self.target)?;
            Ok(())
        })();
        let r = r.and_then(|()| self.sync_parent());
        if r.is_err() {
            self.abort();
        }
        r
    }
}

impl Drop for BundleWriter {
    fn drop(&mut self) {
        if self.inner.is_some() {
            self.abort();
        }
    }
}
