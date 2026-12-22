//! Checkpoint stores kept by playback runs: one in-memory store per run id,
//! shared between the DP that fills it and the result that later reads it
//! (`dp()`, `dp_tile()`, bundles).

use std::sync::{Arc, Mutex};

use alignwave_core::bundle::{RunStore, RunStores};
use alignwave_core::dp::{Boundary, TileCoords, TileResult};
use alignwave_core::io::dpbin::TileMeta;
use alignwave_core::{CheckpointStore, MemStore, Result};

/// A [`MemStore`] shared through an `Arc`.
pub struct Shared(pub Arc<MemStore>);

impl CheckpointStore for Shared {
    fn put(&self, t: TileCoords, r: &TileResult) -> Result<()> {
        self.0.put(t, r)
    }
    fn bottom(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.0.bottom(ti, tj)
    }
    fn right(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.0.right(ti, tj)
    }
    fn lod(&self, ti: usize, tj: usize) -> Result<Vec<i32>> {
        self.0.lod(ti, tj)
    }
    fn best(&self, ti: usize, tj: usize) -> Result<(i32, usize, usize)> {
        self.0.best(ti, tj)
    }
    fn set_meta(&self, meta: TileMeta) {
        self.0.set_meta(meta)
    }
    fn contains(&self, ti: usize, tj: usize) -> bool {
        self.0.contains(ti, tj)
    }
}

/// The stores of one call, by run id, in request order.
#[derive(Clone, Default)]
pub struct Kept(Arc<Mutex<Runs>>);

type Runs = Vec<(String, Arc<MemStore>)>;

impl Kept {
    /// A new store for run `id` (replacing an earlier one of that id, as
    /// the CLI's `RunStores::insert` keeps the last). Core never requests
    /// one id twice: pairwise runs and windows have distinct ids, and in an
    /// MSA only the builders' merges (`<builder>-m<k>`) ask for stores (gap
    /// search and refinement do not); for dna1-4 the Python bundle has the
    /// same files as the CLI's.
    pub fn store_for(&self, id: &str) -> Shared {
        let s = Arc::new(MemStore::new());
        let mut v = self.0.lock().unwrap_or_else(|p| p.into_inner());
        v.retain(|(k, _)| k != id);
        v.push((id.to_string(), Arc::clone(&s)));
        Shared(s)
    }

    pub fn get(&self, id: &str) -> Option<Arc<MemStore>> {
        let v = self.0.lock().unwrap_or_else(|p| p.into_inner());
        v.iter().find(|(k, _)| k == id).map(|(_, s)| Arc::clone(s))
    }

    /// Every `(run id, store)`, in request order.
    pub fn snapshot(&self) -> Runs {
        self.0.lock().unwrap_or_else(|p| p.into_inner()).clone()
    }
}

/// [`RunStores`] over a [`Kept::snapshot`].
pub fn run_stores(snap: &[(String, Arc<MemStore>)]) -> RunStores<'_> {
    let mut s = RunStores::new();
    for (id, st) in snap {
        s.insert(id, RunStore::Store(&**st));
    }
    s
}
