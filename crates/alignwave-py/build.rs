//! Embeds the web app page (every bundle's `viewer.html`) and the git hash
//! (the manifest's `git_hash`) into the Python extension, as the CLI does:
//! see the `alignwave-buildinfo` crate.

fn main() {
    alignwave_buildinfo::embed();
}
