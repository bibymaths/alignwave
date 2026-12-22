//! Embeds the web app page and the git hash into the `alignwave` binary.
//!
//! - `$OUT_DIR/index.html`: `web/dist/index.html` when it exists (Task 19's
//!   single-file build), otherwise a small stub page saying "web build
//!   missing". The binary serves it at `/` and writes it as every bundle's
//!   `viewer.html`.
//! - `ALIGNWAVE_GIT_HASH`: `git rev-parse --short HEAD`, or `unknown` when
//!   git or the repository is not available (e.g. a crates.io build).

use std::path::{Path, PathBuf};
use std::process::Command;

const STUB: &str = "<!DOCTYPE html>
<html lang=\"en\">
<head><meta charset=\"utf-8\"><title>alignwave</title></head>
<body>
<h1>alignwave</h1>
<p>web build missing: this binary was built without <code>web/dist/index.html</code>.
Build the web app (<code>npm --prefix web run build</code>) and rebuild alignwave
to get the viewer.</p>
</body>
</html>
";

fn main() {
    let manifest_dir = PathBuf::from(std::env::var_os("CARGO_MANIFEST_DIR").unwrap());
    let root = manifest_dir.join("../..");
    let out = PathBuf::from(std::env::var_os("OUT_DIR").unwrap()).join("index.html");

    let page = root.join("web/dist/index.html");
    println!("cargo:rerun-if-changed={}", page.display());
    match std::fs::read(&page) {
        Ok(bytes) => std::fs::write(&out, bytes).unwrap(),
        Err(_) => std::fs::write(&out, STUB).unwrap(),
    }

    git_rerun(&root.join(".git"));
    let hash = Command::new("git")
        .args(["rev-parse", "--short", "HEAD"])
        .current_dir(&root)
        .output()
        .ok()
        .filter(|o| o.status.success())
        .and_then(|o| String::from_utf8(o.stdout).ok())
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "unknown".into());
    println!("cargo:rustc-env=ALIGNWAVE_GIT_HASH={hash}");
}

/// Rerun when HEAD moves: `.git/HEAD` and the branch ref it points at.
fn git_rerun(git: &Path) {
    let head = git.join("HEAD");
    if !head.is_file() {
        return;
    }
    println!("cargo:rerun-if-changed={}", head.display());
    if let Ok(text) = std::fs::read_to_string(&head) {
        if let Some(r) = text.trim().strip_prefix("ref: ") {
            let p = git.join(r);
            if p.is_file() {
                println!("cargo:rerun-if-changed={}", p.display());
            }
        }
    }
    let packed = git.join("packed-refs");
    if packed.is_file() {
        println!("cargo:rerun-if-changed={}", packed.display());
    }
}
