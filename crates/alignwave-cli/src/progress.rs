//! Progress sinks: indicatif bars, JSON lines, or nothing; and the log
//! lines (warnings, notes) that go to stderr alongside them.

use std::collections::HashMap;
use std::io::{IsTerminal, Write};
use std::sync::Mutex;

use alignwave_core::{ProgressEvent, ProgressSink};
use indicatif::{MultiProgress, ProgressBar, ProgressDrawTarget, ProgressStyle};
use serde_json::json;

/// Bar template (the brief's).
pub const TEMPLATE: &str = "{spinner} {msg:24} [{bar:40}] {pos}/{len} {per_sec} ETA {eta}";

/// One [`ProgressBar`] per stage id in a [`MultiProgress`]. The draw target
/// is hidden when stderr is not a terminal (or when built `hidden`).
pub struct IndicatifSink {
    multi: MultiProgress,
    bars: Mutex<HashMap<String, ProgressBar>>,
}

impl IndicatifSink {
    pub fn new(hidden: bool) -> IndicatifSink {
        let target = if hidden || !std::io::stderr().is_terminal() {
            ProgressDrawTarget::hidden()
        } else {
            ProgressDrawTarget::stderr()
        };
        IndicatifSink {
            multi: MultiProgress::with_draw_target(target),
            bars: Mutex::new(HashMap::new()),
        }
    }

    /// Print a line above the bars (or plainly when they are hidden).
    pub fn println(&self, line: &str) {
        if self.multi.is_hidden() {
            eprintln!("{line}");
        } else {
            let _ = self.multi.println(line);
        }
    }
}

impl ProgressSink for IndicatifSink {
    fn event(&self, e: ProgressEvent) {
        let mut bars = self.bars.lock().unwrap_or_else(|p| p.into_inner());
        match e {
            ProgressEvent::StageStart { id, label, total } => {
                let style = ProgressStyle::with_template(TEMPLATE)
                    .expect("valid template")
                    .progress_chars("=> ");
                let bar = self.multi.add(ProgressBar::new(total));
                bar.set_style(style);
                bar.set_message(label);
                if let Some(old) = bars.insert(id, bar) {
                    old.finish_and_clear();
                }
            }
            ProgressEvent::Advance { id, n } => {
                if let Some(b) = bars.get(&id) {
                    b.inc(n);
                }
            }
            ProgressEvent::StageEnd { id } => {
                if let Some(b) = bars.remove(&id) {
                    // Per-run DP bars (`dp.forward`, `dp.hirschberg`: one per
                    // pairwise run or MSA merge) go away; stage bars stay.
                    if id.starts_with("dp.") {
                        b.finish_and_clear();
                    } else {
                        b.finish();
                    }
                }
            }
        }
    }
}

/// One JSON object per event on stderr: `{"event": "StageStart", "id",
/// "label", "total"}`, `{"event": "Advance", "id", "n"}`,
/// `{"event": "StageEnd", "id"}`.
pub struct JsonSink;

impl JsonSink {
    pub fn line(v: serde_json::Value) {
        // One write per line so lines from several threads do not interleave.
        let mut s = v.to_string();
        s.push('\n');
        let _ = std::io::stderr().lock().write_all(s.as_bytes());
    }
}

impl ProgressSink for JsonSink {
    fn event(&self, e: ProgressEvent) {
        JsonSink::line(match e {
            ProgressEvent::StageStart { id, label, total } => {
                json!({"event": "StageStart", "id": id, "label": label, "total": total})
            }
            ProgressEvent::Advance { id, n } => json!({"event": "Advance", "id": id, "n": n}),
            ProgressEvent::StageEnd { id } => json!({"event": "StageEnd", "id": id}),
        });
    }
}

/// Where progress and log lines go for one run.
pub enum Reporter {
    Bars(IndicatifSink),
    Json(JsonSink),
    /// `--quiet`: no bars; warnings still go to stderr.
    Quiet,
}

impl Reporter {
    pub fn new(quiet: bool, log_json: bool) -> Reporter {
        if log_json {
            Reporter::Json(JsonSink)
        } else if quiet {
            Reporter::Quiet
        } else {
            Reporter::Bars(IndicatifSink::new(false))
        }
    }

    pub fn sink(&self) -> &dyn ProgressSink {
        match self {
            Reporter::Bars(b) => b,
            Reporter::Json(j) => j,
            Reporter::Quiet => &alignwave_core::NoProgress,
        }
    }

    /// A warning: `warning: <message>` (or a `Warning` JSON line); also
    /// under `--quiet`, which only silences bars and the display.
    pub fn warn(&self, code: &str, message: &str) {
        match self {
            Reporter::Bars(b) => b.println(&format!("warning: {message}")),
            Reporter::Json(_) => {
                JsonSink::line(json!({"event": "Warning", "code": code, "message": message}))
            }
            Reporter::Quiet => eprintln!("warning: {message}"),
        }
    }

    /// [`Reporter::warn`] for each manifest warning.
    pub fn warn_all(&self, ws: &[alignwave_core::bundle::ManifestWarning]) {
        for w in ws {
            self.warn(&w.code, &w.message);
        }
    }

    /// A stage of the CLI itself (read inputs, bundle write) as events.
    pub fn stage<T>(&self, id: &str, label: &str, total: u64, f: impl FnOnce() -> T) -> T {
        let s = self.sink();
        s.event(ProgressEvent::StageStart {
            id: id.into(),
            label: label.into(),
            total,
        });
        let out = f();
        s.event(ProgressEvent::Advance {
            id: id.into(),
            n: total,
        });
        s.event(ProgressEvent::StageEnd { id: id.into() });
        out
    }
}
