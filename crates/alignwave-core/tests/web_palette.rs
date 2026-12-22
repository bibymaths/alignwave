//! The web app's copy of the plot palette (`web/src/lib/palette.json`)
//! must equal [`alignwave_core::plots::palette_json`], so the browser draws
//! with the same colours as the plots. Regenerate with
//! `ALIGNWAVE_REGEN_PALETTE=1 cargo test -p alignwave-core --test web_palette`.
#![cfg(not(target_arch = "wasm32"))]

use std::path::PathBuf;

use serde_json::Value;

#[test]
fn web_palette_matches_core() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../web/src/lib/palette.json");
    let want: Value = serde_json::from_str(&alignwave_core::plots::palette_json()).unwrap();
    if std::env::var_os("ALIGNWAVE_REGEN_PALETTE").is_some() {
        let mut s = serde_json::to_string_pretty(&want).unwrap();
        s.push('\n');
        std::fs::write(&path, s).unwrap();
    }
    let have = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("cannot read {}: {e}", path.display()));
    let have: Value = serde_json::from_str(&have).unwrap();
    assert_eq!(
        have, want,
        "web/src/lib/palette.json is stale; regenerate with ALIGNWAVE_REGEN_PALETTE=1"
    );
}
