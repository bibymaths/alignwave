//! Build-script helper shared by `alignwave-cli` and `alignwave-py`: embeds
//! the web app page and the git hash. Each crate's `build.rs` calls
//! [`embed`]; both crates live in `crates/<name>`, so the workspace root is
//! two directories above `CARGO_MANIFEST_DIR`.
//!
//! What [`embed`] does (unchanged from the CLI's former build script):
//!
//! - `$OUT_DIR/index.html`: the web app's single-file build, otherwise a
//!   small stub page saying "web build missing". The CLI serves it at `/`;
//!   the CLI and Python write it as every bundle's `viewer.html`. The page is
//!   `web/dist/index.html`, or, when the environment variable
//!   `ALIGNWAVE_WEB_DIST` is set, that path: a directory holding
//!   `index.html` or the HTML file itself (a missing path gives the stub,
//!   with a `cargo:warning`).
//!   A relative path is taken from the workspace root (build scripts run in
//!   the crate directory), so `ALIGNWAVE_WEB_DIST=web/dist` works from the
//!   root as CI uses it.
//! - `ALIGNWAVE_GIT_HASH`: `git rev-parse --short HEAD`, or `unknown` when
//!   git or the repository is not available (e.g. a crates.io build).
//!
//! Rerun triggers: the page when it exists; while it does not, the nearest
//! existing directory of `web/dist` and `web` (so creating the build is
//! seen without rerunning on every build); `ALIGNWAVE_WEB_DIST`; and the git
//! HEAD, the branch ref and `packed-refs`, located with `git rev-parse
//! --git-path` so worktrees (where `.git` is a file) work too.

use std::ffi::OsString;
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

fn rerun(p: &Path) {
    println!("cargo:rerun-if-changed={}", p.display());
}

/// The page to embed and the directories to watch while it is missing,
/// for workspace root `root` and the value of `ALIGNWAVE_WEB_DIST`.
pub fn page_and_watch(root: &Path, dist: Option<OsString>) -> (PathBuf, Vec<PathBuf>) {
    match dist {
        Some(p) => {
            let p = PathBuf::from(p);
            let p = if p.is_relative() { root.join(p) } else { p };
            // Watch the file's directory only inside the workspace: cargo
            // walks a watched directory on every build, and the parent of a
            // stray path can be `/` or a home directory.
            let parent = p
                .parent()
                .filter(|d| {
                    d.starts_with(root) || d.starts_with(root.canonicalize().unwrap_or_default())
                })
                .map(Path::to_path_buf);
            if p.is_dir() {
                (p.join("index.html"), vec![p])
            } else {
                (p, parent.into_iter().collect())
            }
        }
        None => (
            root.join("web/dist/index.html"),
            vec![root.join("web/dist"), root.join("web")],
        ),
    }
}

/// Run from a build script: write `$OUT_DIR/index.html` and set
/// `ALIGNWAVE_GIT_HASH` (see the crate docs).
pub fn embed() {
    let manifest_dir = PathBuf::from(std::env::var_os("CARGO_MANIFEST_DIR").unwrap());
    let root = manifest_dir.join("../..");
    let out = PathBuf::from(std::env::var_os("OUT_DIR").unwrap()).join("index.html");

    println!("cargo:rerun-if-env-changed=ALIGNWAVE_WEB_DIST");
    let dist = std::env::var_os("ALIGNWAVE_WEB_DIST");
    let explicit = dist.is_some();
    let (page, watch_dirs) = page_and_watch(&root, dist);
    if page.is_file() {
        rerun(&page);
        std::fs::write(&out, std::fs::read(&page).unwrap()).unwrap();
    } else {
        // Watching a missing path would rerun on every build.
        if let Some(d) = watch_dirs.iter().find(|d| d.is_dir()) {
            rerun(d);
        }
        if explicit {
            // Asked for a page that is not there: say so instead of
            // shipping the stub silently.
            println!(
                "cargo:warning=ALIGNWAVE_WEB_DIST is set but {} does not exist; \
                 embedding the stub page (build the app: npm --prefix web run build)",
                page.display()
            );
        }
        std::fs::write(&out, STUB).unwrap();
    }

    let git = |args: &[&str]| -> Option<String> {
        Command::new("git")
            .args(args)
            .current_dir(&root)
            .output()
            .ok()
            .filter(|o| o.status.success())
            .and_then(|o| String::from_utf8(o.stdout).ok())
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty())
    };
    let mut watch = vec!["HEAD".to_string(), "packed-refs".to_string()];
    if let Some(r) = git(&["rev-parse", "--symbolic-full-name", "HEAD"]) {
        if r.starts_with("refs/") {
            watch.push(r);
        }
    }
    for w in &watch {
        if let Some(p) = git(&["rev-parse", "--git-path", w]) {
            let p = root.join(p);
            if p.is_file() {
                rerun(&p);
            }
        }
    }
    let hash = git(&["rev-parse", "--short", "HEAD"]).unwrap_or_else(|| "unknown".into());
    println!("cargo:rustc-env=ALIGNWAVE_GIT_HASH={hash}");
}

#[cfg(test)]
mod tests {
    use super::page_and_watch;
    use std::path::{Path, PathBuf};

    fn tmp(name: &str) -> PathBuf {
        let d =
            std::env::temp_dir().join(format!("alignwave-buildinfo-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn default_is_web_dist_watching_dist_then_web() {
        let root = Path::new("/ws");
        let (page, watch) = page_and_watch(root, None);
        assert_eq!(page, root.join("web/dist/index.html"));
        assert_eq!(watch, vec![root.join("web/dist"), root.join("web")]);
    }

    #[test]
    fn relative_dist_is_taken_from_the_root() {
        let root = tmp("rel");
        std::fs::create_dir_all(root.join("web/dist")).unwrap();
        let (page, watch) = page_and_watch(&root, Some("web/dist".into()));
        assert_eq!(page, root.join("web/dist/index.html"));
        assert_eq!(watch, vec![root.join("web/dist")]);
    }

    #[test]
    fn a_file_path_watches_its_directory_only_inside_the_root() {
        let root = tmp("file");
        let (page, watch) = page_and_watch(&root, Some("out/page.html".into()));
        assert_eq!(page, root.join("out/page.html"));
        assert_eq!(watch, vec![root.join("out")]);
        // Outside the workspace: nothing watched.
        #[cfg(unix)]
        let (page, watch) = page_and_watch(&root, Some("/elsewhere/page.html".into()));
        #[cfg(unix)]
        {
            assert_eq!(page, PathBuf::from("/elsewhere/page.html"));
            assert!(watch.is_empty());
        }
    }
}
