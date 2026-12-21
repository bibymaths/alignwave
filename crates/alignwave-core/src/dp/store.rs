//! Checkpoint stores: where the forward pass keeps tile boundaries, best
//! cells and LOD summaries for the recompute-and-traceback pass.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

use super::types::{Boundary, TileCoords, TileResult};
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
}

/// On-disk store: one file `t_<ti>_<tj>.bin` per tile in the run directory
/// `root` (callers pass `<out>/dp/<run_id>`).
#[derive(Debug, Clone)]
pub struct DirStore {
    root: PathBuf,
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
        Ok(DirStore { root })
    }

    /// The run directory.
    pub fn root(&self) -> &Path {
        &self.root
    }

    fn path(&self, ti: usize, tj: usize) -> PathBuf {
        self.root.join(format!("t_{ti}_{tj}.bin"))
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
        let (t, r) = codec::decode(&bytes)
            .map_err(|msg| AwError::Store(format!("{}: {msg}", path.display())))?;
        if (t.ti, t.tj) != (ti, tj) {
            return Err(AwError::Store(format!(
                "{}: holds tile ({},{}), expected ({ti},{tj})",
                path.display(),
                t.ti,
                t.tj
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
        let write = || -> std::io::Result<()> {
            use std::io::Write;
            let mut f = std::fs::File::create(&tmp)?;
            f.write_all(&codec::encode(t, r))?;
            f.sync_all()?;
            std::fs::rename(&tmp, &path)
        };
        write().map_err(|e| {
            // Best effort; never mask the original error.
            let _ = std::fs::remove_file(&tmp);
            AwError::Store(format!("cannot write {}: {e}", path.display()))
        })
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
}

/// Provisional tile encoding (Task 14 replaces it with the versioned dpbin
/// format). Little-endian:
///
/// ```text
/// b"AWT0"
/// ti tj r0 r1 c0 c1            u64 x 6
/// best.score i32, best.i u64, best.j u64
/// bottom: len u64, h[len] e[len] f[len] i32
/// right:  len u64, h[len] e[len] f[len] i32
/// lod:    len u64, lod[len] i32
/// ```
mod codec {
    use super::{Boundary, TileCoords, TileResult};

    const MAGIC: &[u8; 4] = b"AWT0";

    pub fn encode(t: TileCoords, r: &TileResult) -> Vec<u8> {
        let mut out =
            Vec::with_capacity(64 + 12 * (r.bottom.len() + r.right.len()) + 4 * r.lod.len());
        out.extend_from_slice(MAGIC);
        for v in [t.ti, t.tj, t.r0, t.r1, t.c0, t.c1] {
            out.extend_from_slice(&(v as u64).to_le_bytes());
        }
        out.extend_from_slice(&r.best.0.to_le_bytes());
        out.extend_from_slice(&(r.best.1 as u64).to_le_bytes());
        out.extend_from_slice(&(r.best.2 as u64).to_le_bytes());
        for b in [&r.bottom, &r.right] {
            out.extend_from_slice(&(b.len() as u64).to_le_bytes());
            for v in [&b.h, &b.e, &b.f] {
                v.iter()
                    .for_each(|x| out.extend_from_slice(&x.to_le_bytes()));
            }
        }
        out.extend_from_slice(&(r.lod.len() as u64).to_le_bytes());
        r.lod
            .iter()
            .for_each(|x| out.extend_from_slice(&x.to_le_bytes()));
        out
    }

    struct Reader<'a> {
        buf: &'a [u8],
    }

    impl Reader<'_> {
        fn take(&mut self, n: usize) -> Result<&[u8], String> {
            if self.buf.len() < n {
                return Err("truncated tile file".into());
            }
            let (a, b) = self.buf.split_at(n);
            self.buf = b;
            Ok(a)
        }
        fn u64(&mut self) -> Result<u64, String> {
            Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
        }
        fn usize(&mut self) -> Result<usize, String> {
            usize::try_from(self.u64()?).map_err(|_| "value out of range".to_string())
        }
        fn i32(&mut self) -> Result<i32, String> {
            Ok(i32::from_le_bytes(self.take(4)?.try_into().unwrap()))
        }
        fn i32s(&mut self, len: usize) -> Result<Vec<i32>, String> {
            let bytes = len
                .checked_mul(4)
                .ok_or_else(|| "length out of range".to_string())?;
            let raw = self.take(bytes)?;
            Ok(raw
                .chunks_exact(4)
                .map(|c| i32::from_le_bytes(c.try_into().unwrap()))
                .collect())
        }
        fn boundary(&mut self) -> Result<Boundary, String> {
            let len = self.usize()?;
            Ok(Boundary {
                h: self.i32s(len)?,
                e: self.i32s(len)?,
                f: self.i32s(len)?,
            })
        }
    }

    pub fn decode(bytes: &[u8]) -> Result<(TileCoords, TileResult), String> {
        let mut rd = Reader { buf: bytes };
        if rd.take(4)? != MAGIC {
            return Err("not a tile file (bad magic)".into());
        }
        let t = TileCoords {
            ti: rd.usize()?,
            tj: rd.usize()?,
            r0: rd.usize()?,
            r1: rd.usize()?,
            c0: rd.usize()?,
            c1: rd.usize()?,
        };
        if t.r1 <= t.r0 || t.c1 <= t.c0 {
            return Err(format!("bad tile coordinates {t:?}"));
        }
        let best = (rd.i32()?, rd.usize()?, rd.usize()?);
        let bottom = rd.boundary()?;
        let right = rd.boundary()?;
        let lod_len = rd.usize()?;
        let lod = rd.i32s(lod_len)?;
        if !rd.buf.is_empty() {
            return Err(format!("{} trailing bytes", rd.buf.len()));
        }
        if bottom.len() != t.width() + 1 || right.len() != t.height() {
            return Err(format!(
                "boundary lengths {}/{} do not match tile {t:?}",
                bottom.len(),
                right.len()
            ));
        }
        Ok((
            t,
            TileResult {
                bottom,
                right,
                best,
                lod,
            },
        ))
    }
}
