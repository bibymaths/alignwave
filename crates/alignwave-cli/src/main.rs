//! The `alignwave` command line: `align`, `msa`, `serve`, `view`.
//!
//! Exit codes: 0 success, 1 runtime error (I/O, alignment), 2 usage error
//! (clap parsing and value validation). Progress and logs go to stderr, the
//! alignment display and the summary to stdout.

mod args;
mod cmd_align;
mod cmd_msa;
mod cmd_serve;
mod cmd_view;
mod color;
mod common;
mod progress;

use clap::Parser;

use crate::args::{Cli, Cmd};
use crate::progress::JsonSink;

fn main() {
    // Help and version exit 0; parse errors exit 2 (clap's usage code).
    let cli = Cli::try_parse().unwrap_or_else(|e| e.exit());
    let log_json = match &cli.cmd {
        Cmd::Align(a) => a.run.log_json,
        Cmd::Msa(m) => m.run.log_json,
        Cmd::Serve(_) | Cmd::View(_) => false,
    };
    let res = match cli.cmd {
        Cmd::Align(a) => cmd_align::run(a),
        Cmd::Msa(m) => cmd_msa::run(m),
        Cmd::Serve(s) => cmd_serve::run(s.bundle.as_deref(), &s.server),
        Cmd::View(v) => cmd_view::run(v),
    };
    if let Err(e) = res {
        if log_json {
            JsonSink::line(serde_json::json!({
                "event": "Error",
                "code": e.code(),
                "message": e.to_string(),
            }));
        } else {
            eprintln!("error: {e}");
        }
        std::process::exit(e.code());
    }
}
