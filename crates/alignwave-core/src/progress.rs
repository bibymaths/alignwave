//! Progress events shared by the CLI, Python and WASM front ends.

#[derive(Debug, Clone, PartialEq)]
pub enum ProgressEvent {
    StageStart {
        id: String,
        label: String,
        total: u64,
    },
    Advance {
        id: String,
        n: u64,
    },
    StageEnd {
        id: String,
    },
}

pub trait ProgressSink: Send + Sync {
    fn event(&self, e: ProgressEvent);
}

/// Sink that discards every event.
pub struct NoProgress;

impl ProgressSink for NoProgress {
    fn event(&self, _e: ProgressEvent) {}
}
