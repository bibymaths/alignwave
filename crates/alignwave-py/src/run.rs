//! Errors, the clock, and running core work off the GIL so that Ctrl-C
//! still reaches Python.
//!
//! Core has no cancel token. [`run`] executes the work on its own thread
//! with a [`ProgressSink`] that watches a flag; the calling thread waits
//! without the GIL in short slices and calls `check_signals` between them.
//! On `KeyboardInterrupt` (or any other exception a signal handler raises)
//! it sets the flag and returns the exception at once. The worker stops at
//! its next progress event: the sink unwinds it with
//! [`std::panic::resume_unwind`] (which skips the panic hook, so nothing is
//! printed), and everything it allocated is dropped.

use std::panic::AssertUnwindSafe;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Arc};
use std::time::Duration;

use alignwave_core::{AwError, ProgressEvent, ProgressSink};
use pyo3::exceptions::{PyOSError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;

/// A core error as a Python exception: I/O errors are `OSError`, store and
/// plot failures `RuntimeError`, everything else (bad input, parse errors,
/// unsupported kernels or modes) `ValueError`.
pub fn py_err(e: AwError) -> PyErr {
    match e {
        AwError::Io(io) => PyOSError::new_err(io.to_string()),
        e @ (AwError::Store(_) | AwError::Plot(_)) => PyRuntimeError::new_err(e.to_string()),
        e => PyValueError::new_err(e.to_string()),
    }
}

pub fn value_err(msg: impl Into<String>) -> PyErr {
    PyValueError::new_err(msg.into())
}

/// The payload a cancelled worker unwinds with.
struct Cancelled;

struct CancelSink(Arc<AtomicBool>);

impl ProgressSink for CancelSink {
    fn event(&self, _e: ProgressEvent) {
        if self.0.load(Ordering::Relaxed) {
            std::panic::resume_unwind(Box::new(Cancelled));
        }
    }
}

/// How often the waiting thread looks for signals.
const POLL: Duration = Duration::from_millis(50);
/// Worker stack: the CLI runs core on the main thread (8 MiB on Linux);
/// reserve more than that (virtual memory only).
const STACK: usize = 64 << 20;

type Outcome<T> = std::thread::Result<alignwave_core::Result<T>>;

/// Run `work` with the GIL released, honouring Ctrl-C (see the module
/// docs). Core errors become Python exceptions ([`py_err`]); a panic in
/// core is a `RuntimeError` carrying its message.
pub fn run<T, F>(py: Python<'_>, work: F) -> PyResult<T>
where
    T: Send + 'static,
    F: FnOnce(&dyn ProgressSink) -> alignwave_core::Result<T> + Send + 'static,
{
    let cancel = Arc::new(AtomicBool::new(false));
    let (tx, rx) = mpsc::sync_channel::<Outcome<T>>(1);
    let flag = Arc::clone(&cancel);
    std::thread::Builder::new()
        .name("alignwave".into())
        .stack_size(STACK)
        .spawn(move || {
            let sink = CancelSink(flag);
            let out = std::panic::catch_unwind(AssertUnwindSafe(|| work(&sink)));
            // The receiver is gone after a Ctrl-C: nothing to report.
            let _ = tx.send(out);
        })
        .map_err(|e| PyRuntimeError::new_err(format!("cannot start a worker thread: {e}")))?;
    let mut rx = rx;
    loop {
        let (got, back) = py.detach(move || (rx.recv_timeout(POLL), rx));
        rx = back;
        match got {
            Ok(Ok(r)) => return r.map_err(py_err),
            Ok(Err(payload)) => return Err(panic_err(payload)),
            Err(mpsc::RecvTimeoutError::Timeout) => {
                if let Err(e) = py.check_signals() {
                    cancel.store(true, Ordering::Relaxed);
                    return Err(e);
                }
            }
            Err(mpsc::RecvTimeoutError::Disconnected) => {
                return Err(PyRuntimeError::new_err(
                    "alignwave worker thread exited without a result",
                ))
            }
        }
    }
}

fn panic_err(payload: Box<dyn std::any::Any + Send>) -> PyErr {
    let msg = if let Some(s) = payload.downcast_ref::<&str>() {
        (*s).to_string()
    } else if let Some(s) = payload.downcast_ref::<String>() {
        s.clone()
    } else if payload.is::<Cancelled>() {
        "cancelled".to_string()
    } else {
        "unknown panic".to_string()
    };
    PyRuntimeError::new_err(format!("alignwave internal error: {msg}"))
}

/// The current UTC time, RFC 3339 (`2026-12-22T10:15:00Z`), from Python's
/// clock (core never reads the clock).
pub fn utc_now(py: Python<'_>) -> PyResult<String> {
    let time = py.import("time")?;
    let gm = time.call_method0("gmtime")?;
    time.call_method1("strftime", ("%Y-%m-%dT%H:%M:%SZ", gm))?
        .extract()
}

/// Milliseconds since `t`.
pub fn ms_since(t: std::time::Instant) -> u64 {
    t.elapsed().as_millis() as u64
}

/// `value` as a Python object, for [`call_text`].
pub fn obj<'py, T>(py: Python<'py>, value: T) -> PyResult<Bound<'py, PyAny>>
where
    T: IntoPyObject<'py>,
    T::Error: Into<PyErr>,
{
    use pyo3::BoundObject;
    Ok(value
        .into_pyobject(py)
        .map_err(Into::into)?
        .into_bound()
        .into_any())
}

/// A call as Python source, for the manifest's `command`:
/// `name(<lead>, repr(arg), ..., key=repr(value), ...)` with Python's own
/// `repr`, so strings, floats, `None`, tuples and lists read as Python
/// literals. `lead` (when not empty) goes first verbatim.
pub fn call_text(
    name: &str,
    lead: &str,
    args: &[Bound<'_, PyAny>],
    kwargs: &[(&str, Bound<'_, PyAny>)],
) -> PyResult<String> {
    let mut parts: Vec<String> = Vec::new();
    if !lead.is_empty() {
        parts.push(lead.to_string());
    }
    for a in args {
        parts.push(a.repr()?.to_string());
    }
    for (k, v) in kwargs {
        parts.push(format!("{k}={}", v.repr()?));
    }
    Ok(format!("{name}({})", parts.join(", ")))
}
