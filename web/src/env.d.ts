/// <reference types="svelte" />
/// <reference types="vite/client" />

declare module 'virtual:alignwave-wasm' {
  /** The wasm module, gzip -9, base64. */
  export const WASM_GZ_B64: string;
  /** Its size uncompressed. */
  export const WASM_BYTES: number;
}
