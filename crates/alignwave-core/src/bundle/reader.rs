//! Reading bundles: [`Bundle`] over the bytes of a `.awb` (all targets).

use std::collections::BTreeSet;
use std::io::{Cursor, Read};
use std::sync::{Arc, Mutex};

use zip::{CompressionMethod, ZipArchive};

use super::manifest::Manifest;
use super::writer::zerr;
use super::{check_rel, run_dir, MANIFEST};
use crate::dp::{Boundary, CheckpointStore, TileCoords, TileResult};
use crate::io::dpbin::{read_tile_with_meta, TileMeta, MAX_TILE_BYTES};
use crate::{AwError, Result};

/// Largest decompressed size of a bundle entry outside `dp/` (256 MiB):
/// [`Bundle::read`] refuses larger entries, against zip bombs.
pub const MAX_ENTRY_BYTES: u64 = 256 << 20;
/// Largest decompressed size of a `dp/` entry: the largest dpbin tile
/// ([`MAX_TILE_BYTES`]). The text matrices under `dp/` are far smaller
/// (at most 4e6 cells).
pub const MAX_DP_ENTRY_BYTES: u64 = MAX_TILE_BYTES;

type Archive = ZipArchive<Cursor<Arc<[u8]>>>;

/// An opened bundle. Holds one copy of the bundle bytes; entries are
/// decompressed on demand, each within its size limit.
#[derive(Debug, Clone)]
pub struct Bundle {
    archive: Archive,
    manifest: Manifest,
    names: BTreeSet<String>,
    /// Size limits: (outside `dp/`, inside `dp/`).
    limits: (u64, u64),
}

impl Bundle {
    /// Open the bundle `bytes`.
    ///
    /// Checks, each [`AwError::InvalidInput`]:
    /// - Every entry name ([`super::check_rel`]): a `..` or `.` component,
    ///   an empty component, an absolute or drive path, a backslash or a
    ///   control character is rejected (zip-slip). Directory entries
    ///   (`name/`) are checked the same way and then skipped.
    /// - A name that appears twice (the zip index would keep only one).
    /// - A `dp/` entry that is not Stored (they must allow random access).
    /// - No `manifest.json`, or one that does not parse
    ///   ([`Manifest::from_json`]; another format version is
    ///   `Unsupported`).
    ///
    /// Bytes that are not a zip archive (truncated, garbage) are
    /// `InvalidInput` or `Io`; opening never panics.
    ///
    /// Memory: the bundle keeps its own copy of `bytes`, so while the
    /// caller still holds its buffer the bundle is in memory twice. That
    /// is harmless natively; in wasm32 (4 GiB at most) it bounds the size
    /// of a bundle the browser can open (docs/browser.md, "Memory limits").
    pub fn open(bytes: &[u8]) -> Result<Bundle> {
        Bundle::open_limited(bytes, (MAX_ENTRY_BYTES, MAX_DP_ENTRY_BYTES))
    }

    /// [`Bundle::open`] with size limit `limit` for every entry, so tests
    /// can exercise the limits without huge inputs.
    #[cfg(any(test, feature = "testing"))]
    #[doc(hidden)]
    pub fn open_with_entry_limit(bytes: &[u8], limit: u64) -> Result<Bundle> {
        Bundle::open_limited(bytes, (limit, limit))
    }

    fn open_limited(bytes: &[u8], limits: (u64, u64)) -> Result<Bundle> {
        let data: Arc<[u8]> = Arc::from(bytes);
        let mut archive = ZipArchive::new(Cursor::new(data)).map_err(|e| match zerr(e) {
            AwError::InvalidInput(m) => AwError::InvalidInput(format!("not a bundle: {m}")),
            other => other,
        })?;
        if archive.has_duplicate_names() {
            return Err(AwError::InvalidInput(
                "bundle has an entry name that appears twice".into(),
            ));
        }
        let mut names = BTreeSet::new();
        for i in 0..archive.len() {
            let f = archive.by_index_raw(i).map_err(zerr)?;
            let name = f.name().map_err(zerr)?.into_owned();
            if let Some(dir) = name.strip_suffix('/') {
                check_rel(dir)?;
                continue;
            }
            check_rel(&name)?;
            if name.starts_with("dp/") && f.compression() != CompressionMethod::Stored {
                return Err(AwError::InvalidInput(format!(
                    "bundle entry '{name}' under dp/ is compressed; dp/ entries must be Stored"
                )));
            }
            names.insert(name);
        }
        if !names.contains(MANIFEST) {
            return Err(AwError::InvalidInput("bundle has no manifest.json".into()));
        }
        let json = read_entry(&archive, MANIFEST, limits.0)?;
        let manifest = Manifest::from_json(&json)?;
        Ok(Bundle {
            archive,
            manifest,
            names,
            limits,
        })
    }

    /// The parsed `manifest.json`.
    pub fn manifest(&self) -> &Manifest {
        &self.manifest
    }

    /// Every file path in the bundle, sorted.
    pub fn files(&self) -> impl Iterator<Item = &str> {
        self.names.iter().map(String::as_str)
    }

    /// The bytes of file `rel`, or `None` if there is no such file or it
    /// cannot be read (see [`read`](Bundle::read) for the error).
    pub fn file(&self, rel: &str) -> Option<Vec<u8>> {
        self.read(rel).ok()
    }

    /// The bytes of file `rel`. Errors: `InvalidInput` for a missing file
    /// and for an entry larger than its limit ([`MAX_DP_ENTRY_BYTES`] under
    /// `dp/`, [`MAX_ENTRY_BYTES`] elsewhere), whether its declared size is
    /// over the limit or its data turns out to be; zip and decompression
    /// errors (a corrupt entry, a CRC mismatch).
    pub fn read(&self, rel: &str) -> Result<Vec<u8>> {
        let limit = if rel.starts_with("dp/") {
            self.limits.1
        } else {
            self.limits.0
        };
        read_entry(&self.archive, rel, limit)
    }

    /// A read-only [`CheckpointStore`] over the tiles of run `run_id`
    /// (`dp/<run dir>/t_<ti>_<tj>.awdp`, read with dpbin on demand), for
    /// [`crate::recompute_tile`], [`crate::traceback()`] and the viewer.
    ///
    /// - `put` is [`AwError::Store`]`("read-only bundle store")`.
    /// - Meta follows [`crate::DirStore`]: with no
    ///   [`set_meta`](CheckpointStore::set_meta) any header is accepted;
    ///   after it, a tile whose header mode or gaps differ is a `Store`
    ///   error.
    /// - Tile entries are read within [`MAX_DP_ENTRY_BYTES`].
    ///
    /// The run is looked up by its exact id in the manifest's `runs`; its
    /// directory is then [`super::run_path`]`(run_id)` (injective within a
    /// bundle, as the writer enforces). Errors: `InvalidInput` for a run id
    /// not in `runs`; `Store` for a listed run without tiles (a run made
    /// without playback).
    pub fn store(&self, run_id: &str) -> Result<Box<dyn CheckpointStore>> {
        if !self.manifest.runs.iter().any(|r| r.run_id == run_id) {
            return Err(AwError::InvalidInput(format!(
                "bundle has no run '{run_id}'"
            )));
        }
        let prefix = format!("dp/{}/", run_dir(run_id));
        let has_tiles = self
            .names
            .range(prefix.clone()..)
            .take_while(|n| n.starts_with(&prefix))
            .any(|n| n.ends_with(".awdp"));
        if !has_tiles {
            return Err(AwError::Store(format!(
                "bundle has no tiles for run '{run_id}'"
            )));
        }
        Ok(Box::new(BundleStore {
            archive: self.archive.clone(),
            prefix,
            meta: Mutex::new(None),
            limit: self.limits.1,
        }))
    }
}

fn read_entry(archive: &Archive, rel: &str, limit: u64) -> Result<Vec<u8>> {
    let mut a = archive.clone();
    let f = match a.by_name(rel) {
        Ok(f) => f,
        Err(zip::result::ZipError::FileNotFound) => {
            return Err(AwError::InvalidInput(format!("bundle has no file '{rel}'")))
        }
        Err(e) => return Err(zerr(e)),
    };
    let too_big = || {
        AwError::InvalidInput(format!(
            "bundle entry '{rel}' is larger than its {limit}-byte limit"
        ))
    };
    if f.size() > limit {
        return Err(too_big());
    }
    let mut out = Vec::with_capacity(f.size().min(64 << 20) as usize);
    f.take(limit.saturating_add(1))
        .read_to_end(&mut out)
        .map_err(|e| match e.kind() {
            // zip's checks of the declared size and the CRC.
            std::io::ErrorKind::InvalidData => {
                AwError::InvalidInput(format!("bundle entry '{rel}' is corrupt: {e}"))
            }
            _ => AwError::Io(e),
        })?;
    if out.len() as u64 > limit {
        return Err(too_big());
    }
    Ok(out)
}

/// See [`Bundle::store`].
struct BundleStore {
    archive: Archive,
    prefix: String,
    meta: Mutex<Option<TileMeta>>,
    limit: u64,
}

impl BundleStore {
    fn name(&self, ti: usize, tj: usize) -> String {
        format!("{}t_{ti}_{tj}.awdp", self.prefix)
    }

    fn load(&self, ti: usize, tj: usize) -> Result<TileResult> {
        let name = self.name(ti, tj);
        if self.archive.index_for_name(&name).is_none() {
            return Err(AwError::Store(format!(
                "tile ({ti},{tj}) not found: {name}"
            )));
        }
        let bytes = read_entry(&self.archive, &name, self.limit).map_err(|e| match e {
            AwError::Store(m) => AwError::Store(m),
            other => AwError::Store(format!("cannot read {name}: {other}")),
        })?;
        let (hm, t, r): (TileMeta, TileCoords, TileResult) = read_tile_with_meta(&mut &bytes[..])
            .map_err(|e| match e {
            AwError::Store(msg) => AwError::Store(format!("{name}: {msg}")),
            other => other,
        })?;
        if (t.ti, t.tj) != (ti, tj) {
            return Err(AwError::Store(format!(
                "{name}: holds tile ({},{}), expected ({ti},{tj})",
                t.ti, t.tj
            )));
        }
        let want = *self.meta.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(m) = want {
            if m != hm {
                return Err(AwError::Store(format!(
                    "{name}: header has {hm:?}, store was set to {m:?}"
                )));
            }
        }
        Ok(r)
    }
}

impl CheckpointStore for BundleStore {
    fn put(&self, _t: TileCoords, _r: &TileResult) -> Result<()> {
        Err(AwError::Store("read-only bundle store".into()))
    }
    fn bottom(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.load(ti, tj).map(|r| r.bottom)
    }
    fn right(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.load(ti, tj).map(|r| r.right)
    }
    fn lod(&self, ti: usize, tj: usize) -> Result<Vec<i32>> {
        self.load(ti, tj).map(|r| r.lod)
    }
    fn best(&self, ti: usize, tj: usize) -> Result<(i32, usize, usize)> {
        self.load(ti, tj).map(|r| r.best)
    }
    fn set_meta(&self, meta: TileMeta) {
        *self.meta.lock().unwrap_or_else(|e| e.into_inner()) = Some(meta);
    }
    fn contains(&self, ti: usize, tj: usize) -> bool {
        self.archive.index_for_name(&self.name(ti, tj)).is_some()
    }
}
