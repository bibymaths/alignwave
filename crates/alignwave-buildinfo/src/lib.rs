//! Build-script helper shared by `alignwave-cli` and `alignwave-py`: embeds
//! the web app page and the git hash. Each crate's `build.rs` calls
//! [`embed`]; in the workspace both crates live in `crates/<name>`, so the
//! workspace root is two directories above `CARGO_MANIFEST_DIR`.
//!
//! What [`embed`] does:
//!
//! - `$OUT_DIR/index.html`: the web app's single-file build, otherwise a
//!   small stub page saying "web build missing". The CLI serves it at `/`;
//!   the CLI and Python write it as every bundle's `viewer.html`. The page
//!   is, in this order:
//!   1. `ALIGNWAVE_WEB_DIST` when set: a directory holding `index.html` or
//!      the HTML file itself (a missing path gives the stub, with a
//!      `cargo:warning`). A relative path is taken from the workspace root
//!      (build scripts run in the crate directory), so
//!      `ALIGNWAVE_WEB_DIST=web/dist` works from the root as CI uses it.
//!   2. `web/dist/index.html` of the workspace, unless the calling crate is
//!      a packaged one (it has `.cargo_vcs_info.json`, e.g. from crates.io):
//!      then there is no workspace around it.
//!   3. [`BUNDLED_DIR`]`/index.html`: the page the release jobs copy into
//!      this crate before packaging it (crates.io and the Python sdist; it
//!      is never committed to git), so a build from a package embeds the
//!      real page.
//!   4. The stub.
//! - `ALIGNWAVE_GIT_HASH`, in this order: the `git.sha1` of the calling
//!   crate's `.cargo_vcs_info.json` (written by `cargo package`, so a
//!   crates.io build gets the hash it was published from); `git rev-parse
//!   --short HEAD`, only when the workspace root has a `.git` (so a build
//!   inside some other enclosing repository, e.g. a cargo registry under a
//!   git-tracked home directory, never records that repository's hash);
//!   [`BUNDLED_DIR`]`/git-hash` (written next to the bundled page, for the
//!   sdist); else `unknown`. Hashes are shortened to 7 hex digits.
//!
//! Rerun triggers: the page when it exists; while it does not, the nearest
//! existing directory of `web/dist` and `web` (so creating the build is
//! seen without rerunning on every build); `ALIGNWAVE_WEB_DIST`; the
//! bundled files; and the git HEAD, the branch ref and `packed-refs`,
//! located with `git rev-parse --git-path` so worktrees (where `.git` is a
//! file) work too.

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

/// The directory of this crate holding the release's page and git hash
/// (`index.html`, `git-hash`), when a release job put them there before
/// packaging. Not in git (`.gitignore`); packaged through this crate's
/// `include`.
pub const BUNDLED_DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/bundled");

/// The marker of the stub page, which release checks look for.
pub const STUB_MARKER: &str = "web build missing";

/// The first 7 characters of `s` when it is a hex hash of at least 7.
fn short_hash(s: &str) -> Option<String> {
    let s = s.trim();
    (s.len() >= 7 && s.bytes().all(|b| b.is_ascii_hexdigit())).then(|| s[..7].to_string())
}

/// `git.sha1` of a `.cargo_vcs_info.json` text (`{"git": {"sha1": "..."},
/// "path_in_vcs": "..."}`), shortened.
pub fn vcs_info_hash(json: &str) -> Option<String> {
    let rest = &json[json.find("\"sha1\"")? + 6..];
    let rest = &rest[rest.find('"')? + 1..];
    short_hash(&rest[..rest.find('"')?])
}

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
    let vcs_info = manifest_dir.join(".cargo_vcs_info.json");
    let packaged = vcs_info.is_file();
    let bundled = Path::new(BUNDLED_DIR);

    println!("cargo:rerun-if-env-changed=ALIGNWAVE_WEB_DIST");
    let dist = std::env::var_os("ALIGNWAVE_WEB_DIST");
    let explicit = dist.is_some();
    let (page, watch_dirs) = page_and_watch(&root, dist);
    let bundled_page = bundled.join("index.html");
    // A packaged crate has no workspace around it: only an explicit page or
    // the bundled one.
    let usable = |p: &Path| p.is_file() && (explicit || !packaged || p == bundled_page);
    let page = if explicit || usable(&page) || !bundled_page.is_file() {
        page
    } else {
        bundled_page.clone()
    };
    if usable(&page) {
        rerun(&page);
        std::fs::write(&out, std::fs::read(&page).unwrap()).unwrap();
    } else {
        // Watching a missing path would rerun on every build.
        if !packaged {
            if let Some(d) = watch_dirs.iter().find(|d| d.is_dir()) {
                rerun(d);
            }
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

    let hash = if packaged {
        rerun(&vcs_info);
        std::fs::read_to_string(&vcs_info)
            .ok()
            .and_then(|j| vcs_info_hash(&j))
    } else {
        None
    };
    let hash = hash.or_else(|| {
        if packaged || !root.join(".git").exists() {
            return None;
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
        git(&["rev-parse", "HEAD"]).and_then(|h| short_hash(&h))
    });
    let hash = hash.or_else(|| {
        let f = bundled.join("git-hash");
        if f.is_file() {
            rerun(&f);
        }
        std::fs::read_to_string(&f)
            .ok()
            .and_then(|h| short_hash(&h))
    });
    let hash = hash.unwrap_or_else(|| "unknown".into());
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
    fn stub_carries_its_marker() {
        assert!(super::STUB.contains(super::STUB_MARKER));
    }

    #[test]
    fn vcs_info_hash_reads_git_sha1() {
        let j = r#"{
  "git": {
    "sha1": "8c5cab7d0e1f2a3b4c5d6e7f8091a2b3c4d5e6f7",
    "dirty": true
  },
  "path_in_vcs": "crates/alignwave-cli"
}"#;
        assert_eq!(super::vcs_info_hash(j).as_deref(), Some("8c5cab7"));
        assert_eq!(super::vcs_info_hash(r#"{"path_in_vcs": ""}"#), None);
        assert_eq!(super::vcs_info_hash(r#"{"git": {"sha1": "xyz"}}"#), None);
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
