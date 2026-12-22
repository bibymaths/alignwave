//! Checkpoint stores: where the forward pass keeps tile boundaries, best
//! cells and LOD summaries for the recompute-and-traceback pass.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

use super::types::{Boundary, TileCoords, TileResult};
use crate::io::dpbin::{read_tile_with_meta, write_tile, TileMeta};
use crate::{AwError, Result};

/// Per-tile checkpoint storage. Every failure is [`AwError::Store`].
pub trait CheckpointStore: Send + Sync {
    /// Store the result of tile `t`.
    fn put(&self, t: TileCoords, r: &TileResult) -> Result<()>;
    /// Bottom boundary of tile `(ti, tj)` (length `w + 1`).
    fn bottom(&self, ti: usize, tj: usize) -> Result<Boundary>;
    /// Right boundary of tile `(ti, tj)` (length `h`).
    fn right(&self, ti: usize, tj: usize) -> Result<Boundary>;
    /// LOD grid of tile `(ti, tj)`.
    fn lod(&self, ti: usize, tj: usize) -> Result<Vec<i32>>;
    /// Best cell of tile `(ti, tj)` as `(score, i, j)` in global coordinates.
    fn best(&self, ti: usize, tj: usize) -> Result<(i32, usize, usize)>;
    /// Tell the store which mode and gaps the following tiles belong to.
    /// The forward pass calls this once before its first [`put`]; stores
    /// that record run parameters ([`DirStore`], in the dpbin header) keep
    /// them, others ignore it ([`MemStore`] keeps no header, so its
    /// `set_meta` is a no-op). A wrapper around a [`DirStore`] must forward
    /// this call, or the DirStore refuses `put` (fail closed).
    ///
    /// [`put`]: CheckpointStore::put
    fn set_meta(&self, _meta: TileMeta) {}
    /// Whether tile `(ti, tj)` is stored (a masked forward pass skips
    /// tiles). The default tries [`best`](CheckpointStore::best); the
    /// built-in stores answer without reading the tile.
    fn contains(&self, ti: usize, tj: usize) -> bool {
        self.best(ti, tj).is_ok()
    }
}

fn not_found(ti: usize, tj: usize) -> AwError {
    AwError::Store(format!("tile ({ti},{tj}) not found"))
}

/// In-memory store.
#[derive(Debug, Default)]
pub struct MemStore {
    tiles: Mutex<HashMap<(usize, usize), TileResult>>,
}

impl MemStore {
    pub fn new() -> MemStore {
        MemStore::default()
    }

    fn with<T>(&self, ti: usize, tj: usize, f: impl FnOnce(&TileResult) -> T) -> Result<T> {
        let map = self.tiles.lock().unwrap_or_else(|e| e.into_inner());
        map.get(&(ti, tj)).map(f).ok_or_else(|| not_found(ti, tj))
    }
}

impl CheckpointStore for MemStore {
    fn put(&self, t: TileCoords, r: &TileResult) -> Result<()> {
        let mut map = self.tiles.lock().unwrap_or_else(|e| e.into_inner());
        map.insert((t.ti, t.tj), r.clone());
        Ok(())
    }
    fn bottom(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.with(ti, tj, |r| r.bottom.clone())
    }
    fn right(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.with(ti, tj, |r| r.right.clone())
    }
    fn lod(&self, ti: usize, tj: usize) -> Result<Vec<i32>> {
        self.with(ti, tj, |r| r.lod.clone())
    }
    fn best(&self, ti: usize, tj: usize) -> Result<(i32, usize, usize)> {
        self.with(ti, tj, |r| r.best)
    }
    fn contains(&self, ti: usize, tj: usize) -> bool {
        let map = self.tiles.lock().unwrap_or_else(|e| e.into_inner());
        map.contains_key(&(ti, tj))
    }
}

/// On-disk store: one dpbin file `t_<ti>_<tj>.awdp` per tile (see
/// [`crate::io::dpbin`]) in the run directory `root` (callers pass
/// `<out>/dp/<run_id>`). The header records the mode and gaps given to
/// [`CheckpointStore::set_meta`] (the forward pass does this). Fail closed:
/// [`put`](CheckpointStore::put) before `set_meta` is a [`AwError::Store`],
/// and a load whose header differs from the meta set is a `Store` error
/// (a stale run directory of another mode or gaps). A load with no meta set
/// accepts any header. Tiles written before dpbin existed are not
/// readable (they are a [`AwError::Store`] "bad magic").
#[derive(Debug)]
pub struct DirStore {
    root: PathBuf,
    meta: Mutex<Option<TileMeta>>,
}

impl DirStore {
    /// Use `root` as the run directory, creating it if needed.
    pub fn new(root: PathBuf) -> Result<DirStore> {
        std::fs::create_dir_all(&root).map_err(|e| {
            AwError::Store(format!(
                "cannot create run directory {}: {e}",
                root.display()
            ))
        })?;
        Ok(DirStore {
            root,
            meta: Mutex::new(None),
        })
    }

    /// The run directory.
    pub fn root(&self) -> &Path {
        &self.root
    }

    fn path(&self, ti: usize, tj: usize) -> PathBuf {
        self.root.join(format!("t_{ti}_{tj}.awdp"))
    }

    fn load(&self, ti: usize, tj: usize) -> Result<TileResult> {
        let path = self.path(ti, tj);
        let bytes = match std::fs::read(&path) {
            Ok(b) => b,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                return Err(AwError::Store(format!(
                    "tile ({ti},{tj}) not found: {}",
                    path.display()
                )))
            }
            Err(e) => {
                return Err(AwError::Store(format!(
                    "cannot read {}: {e}",
                    path.display()
                )))
            }
        };
        let (hm, t, r) = read_tile_with_meta(&mut &bytes[..]).map_err(|e| match e {
            AwError::Store(msg) => AwError::Store(format!("{}: {msg}", path.display())),
            other => other,
        })?;
        if (t.ti, t.tj) != (ti, tj) {
            return Err(AwError::Store(format!(
                "{}: holds tile ({},{}), expected ({ti},{tj})",
                path.display(),
                t.ti,
                t.tj
            )));
        }
        let want = *self.meta.lock().unwrap_or_else(|e| e.into_inner());
        if want.is_some_and(|m| m != hm) {
            return Err(AwError::Store(format!(
                "{}: header has {hm:?}, store was set to {:?}",
                path.display(),
                want.unwrap()
            )));
        }
        Ok(r)
    }
}

impl CheckpointStore for DirStore {
    fn put(&self, t: TileCoords, r: &TileResult) -> Result<()> {
        let path = self.path(t.ti, t.tj);
        // Write to a temp file, fsync, then rename: a reader sees the old
        // file, none, or the complete new one, never a partial tile.
        let mut tmp_name = path.as_os_str().to_owned();
        tmp_name.push(".tmp");
        let tmp = PathBuf::from(tmp_name);
        let Some(meta) = *self.meta.lock().unwrap_or_else(|e| e.into_inner()) else {
            return Err(AwError::Store("set_meta not called before put".into()));
        };
        let write = || -> Result<()> {
            let mut f = std::fs::File::create(&tmp)?;
            write_tile(&mut f, &meta, &t, r)?;
            f.sync_all()?;
            std::fs::rename(&tmp, &path)?;
            Ok(())
        };
        write().map_err(|e| {
            // Best effort; never mask the original error.
            let _ = std::fs::remove_file(&tmp);
            AwError::Store(format!("cannot write {}: {e}", path.display()))
        })
    }
    fn set_meta(&self, meta: TileMeta) {
        *self.meta.lock().unwrap_or_else(|e| e.into_inner()) = Some(meta);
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
    fn contains(&self, ti: usize, tj: usize) -> bool {
        self.path(ti, tj).is_file()
    }
}
