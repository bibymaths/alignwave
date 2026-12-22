//! Embeds the web app page and the git hash into the `alignwave` binary:
//! `$OUT_DIR/index.html` and `ALIGNWAVE_GIT_HASH`, with the rerun rules
//! described in the `alignwave-buildinfo` crate.

fn main() {
    alignwave_buildinfo::embed();
}
