//! The per-instance handle registry (controller ruling R76): `u32` keys,
//! freed explicitly with `free_job`. Each Web Worker has its own instance
//! of the module and so its own registry; handles are not shared between
//! workers (a pool worker rebuilds a job from its spec, `job_from_spec`).
//!
//! Entries are reference counted and borrowed per call, so a JS callback
//! made during a call (`fetch_tile`, `on_progress`) may call into the
//! module again; using the same job from inside its own callback is an
//! error ("is busy"), never a panic.

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

use alignwave_core::bundle::Bundle;
use alignwave_core::{AwError, Result};

use crate::job::{Job, ResultEntry};
use crate::msa::MsaSession;
use crate::walk::{MosaicSession, WalkSession};

pub(crate) enum Entry {
    Job(Rc<RefCell<Job>>),
    Msa(Rc<RefCell<MsaSession>>),
    Result(Rc<ResultEntry>),
    Bundle(Rc<Bundle>),
    Walk(Rc<RefCell<WalkSession>>),
    Mosaic(Rc<RefCell<MosaicSession>>),
}

impl Entry {
    fn kind(&self) -> &'static str {
        match self {
            Entry::Job(_) => "job",
            Entry::Msa(_) => "msa session",
            Entry::Result(_) => "result",
            Entry::Bundle(_) => "bundle",
            Entry::Walk(_) => "traceback",
            Entry::Mosaic(_) => "mosaic",
        }
    }
}

#[derive(Default)]
struct Registry {
    last: u32,
    map: HashMap<u32, Entry>,
}

thread_local! {
    static REG: RefCell<Registry> = RefCell::new(Registry::default());
}

/// Register `e`; handles start at 1 and are not reused while live.
pub(crate) fn insert(e: Entry) -> u32 {
    REG.with(|r| {
        let mut r = r.borrow_mut();
        let mut h = r.last;
        loop {
            h = h.wrapping_add(1).max(1);
            if !r.map.contains_key(&h) {
                break;
            }
        }
        r.last = h;
        r.map.insert(h, e);
        h
    })
}

pub(crate) fn remove(h: u32) -> Result<()> {
    REG.with(|r| r.borrow_mut().map.remove(&h))
        .map(|_| ())
        .ok_or_else(|| unknown(h))
}

fn unknown(h: u32) -> AwError {
    AwError::InvalidInput(format!("unknown or freed handle {h}"))
}

fn wrong(h: u32, want: &str, got: &str) -> AwError {
    AwError::InvalidInput(format!("handle {h} is a {got}, not a {want}"))
}

fn with<T>(h: u32, f: impl FnOnce(&Entry) -> Option<T>, want: &str) -> Result<T> {
    REG.with(|r| {
        let r = r.borrow();
        let e = r.map.get(&h).ok_or_else(|| unknown(h))?;
        f(e).ok_or_else(|| wrong(h, want, e.kind()))
    })
}

pub(crate) fn job(h: u32) -> Result<Rc<RefCell<Job>>> {
    with(
        h,
        |e| match e {
            Entry::Job(j) => Some(j.clone()),
            _ => None,
        },
        "job",
    )
}

pub(crate) fn msa(h: u32) -> Result<Rc<RefCell<MsaSession>>> {
    with(
        h,
        |e| match e {
            Entry::Msa(m) => Some(m.clone()),
            _ => None,
        },
        "msa session",
    )
}

pub(crate) fn result(h: u32) -> Result<Rc<ResultEntry>> {
    with(
        h,
        |e| match e {
            Entry::Result(r) => Some(r.clone()),
            _ => None,
        },
        "result",
    )
}

pub(crate) fn bundle(h: u32) -> Result<Rc<Bundle>> {
    with(
        h,
        |e| match e {
            Entry::Bundle(b) => Some(b.clone()),
            _ => None,
        },
        "bundle",
    )
}

pub(crate) fn walk(h: u32) -> Result<Rc<RefCell<WalkSession>>> {
    with(
        h,
        |e| match e {
            Entry::Walk(w) => Some(w.clone()),
            _ => None,
        },
        "traceback",
    )
}

pub(crate) fn mosaic(h: u32) -> Result<Rc<RefCell<MosaicSession>>> {
    with(
        h,
        |e| match e {
            Entry::Mosaic(m) => Some(m.clone()),
            _ => None,
        },
        "mosaic",
    )
}

/// Borrow a job mutably for one call.
pub(crate) fn busy(h: u32) -> AwError {
    AwError::InvalidInput(format!("handle {h} is busy (used from its own callback)"))
}
