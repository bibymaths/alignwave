//! Reading bundles: [`Bundle`] over the bytes of a `.awb` (all targets).

use std::collections::BTreeSet;
use std::io::{Cursor, Read};
use std::sync::{Arc, Mutex};

use zip::ZipArchive;

use super::manifest::Manifest;
use super::writer::zerr;
use super::{check_rel, run_dir, MANIFEST};
use crate::dp::{Boundary, CheckpointStore, TileCoords, TileResult};
use crate::io::dpbin::{read_tile_with_meta, TileMeta};
use crate::{AwError, Result};

/// Largest `manifest.json` read (decompressed), against zip bombs.
const MAX_MANIFEST: u64 = 64 << 20;

type Archive = ZipArchive<Cursor<Arc<[u8]>>>;

/// An opened bundle. Holds one copy of the bundle bytes; entries are
/// decompressed on demand.
#[derive(Debug, Clone)]
pub struct Bundle {
    archive: Archive,
    manifest: Manifest,
    names: BTreeSet<String>,
}

impl Bundle {
    /// Open the bundle `bytes`.
    ///
    /// Every entry name is checked first: a name with a `..` component, an
    /// absolute or drive path, a backslash, an empty component or a
    /// control character is [`AwError::InvalidInput`] (zip-slip), as is a
    /// name that appears twice. Directory entries (`name/`) are allowed and
    /// skipped. Then `manifest.json` is parsed ([`Manifest::from_json`]:
    /// `Unsupported` for another format version). Bytes that are not a zip
    /// archive (truncated, garbage) or have no manifest are `InvalidInput`
    /// or `Io`; opening never panics.
    pub fn open(bytes: &[u8]) -> Result<Bundle> {
        let data: Arc<[u8]> = Arc::from(bytes);
        let mut archive = ZipArchive::new(Cursor::new(data)).map_err(|e| match zerr(e) {
            AwError::InvalidInput(m) => AwError::InvalidInput(format!("not a bundle: {m}")),
            other => other,
        })?;
        let mut names = BTreeSet::new();
        let all: Vec<String> = archive
            .file_names()
            .map(|n| n.map(|c| c.into_owned()).map_err(zerr))
            .collect::<Result<_>>()?;
        if all.len() != archive.len() {
            return Err(AwError::InvalidInput(
                "bundle has duplicate entry names".into(),
            ));
        }
        for name in &all {
            let name = name.as_str();
            if let Some(dir) = name.strip_suffix('/') {
                check_rel(dir)?;
                continue;
            }
            check_rel(name)?;
            if !names.insert(name.to_string()) {
                return Err(AwError::InvalidInput(format!(
                    "bundle entry '{name}' appears twice"
                )));
            }
        }
        if !names.contains(MANIFEST) {
            return Err(AwError::InvalidInput("bundle has no manifest.json".into()));
        }
        let json = {
            let f = archive.by_name(MANIFEST).map_err(zerr)?;
            let mut out = Vec::new();
            f.take(MAX_MANIFEST).read_to_end(&mut out)?;
            out
        };
        let manifest = Manifest::from_json(&json)?;
        Ok(Bundle {
            archive,
            manifest,
            names,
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

    /// The bytes of file `rel`. Errors: `InvalidInput` for a missing file,
    /// zip and decompression errors (a corrupt entry, a CRC mismatch).
    pub fn read(&self, rel: &str) -> Result<Vec<u8>> {
        read_entry(&self.archive, rel)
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
    ///
    /// Errors: `InvalidInput` for a run id that is neither in the
    /// manifest's `runs` nor has tiles; `Store` for a known run without
    /// tiles (a run made without playback).
    pub fn store(&self, run_id: &str) -> Result<Box<dyn CheckpointStore>> {
        let prefix = format!("dp/{}/", run_dir(run_id));
        let has_tiles = self
            .names
            .range(prefix.clone()..)
            .next()
            .is_some_and(|n| n.starts_with(&prefix));
        if !has_tiles {
            return Err(if self.manifest.runs.iter().any(|r| r.run_id == run_id) {
                AwError::Store(format!("bundle has no tiles for run '{run_id}'"))
            } else {
                AwError::InvalidInput(format!("bundle has no run '{run_id}'"))
            });
        }
        Ok(Box::new(BundleStore {
            archive: self.archive.clone(),
            prefix,
            meta: Mutex::new(None),
        }))
    }
}

fn read_entry(archive: &Archive, rel: &str) -> Result<Vec<u8>> {
    let mut a = archive.clone();
    let f = match a.by_name(rel) {
        Ok(f) => f,
        Err(zip::result::ZipError::FileNotFound) => {
            return Err(AwError::InvalidInput(format!("bundle has no file '{rel}'")))
        }
        Err(e) => return Err(zerr(e)),
    };
    let mut out = Vec::with_capacity(f.size().min(1 << 26) as usize);
    let mut f = f;
    f.read_to_end(&mut out)?;
    Ok(out)
}

/// See [`Bundle::store`].
struct BundleStore {
    archive: Archive,
    prefix: String,
    meta: Mutex<Option<TileMeta>>,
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
        let bytes = read_entry(&self.archive, &name).map_err(|e| match e {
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
