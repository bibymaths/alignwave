use wasm_bindgen::prelude::*;

/// Library version, for the browser app's about box.
#[wasm_bindgen]
pub fn version() -> String {
    alignwave_core::VERSION.to_string()
}
