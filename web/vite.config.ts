// Build: one self-contained dist/index.html (vite-plugin-singlefile). The
// wasm module (scripts/build-wasm.sh -> src/wasm/) is inlined once, gzipped
// and base64-encoded, through the virtual module `virtual:alignwave-wasm`;
// the page decompresses it, compiles it and hands the compiled module to
// its workers. Workers are inlined as blob workers (`?worker&inline`).
import { existsSync, readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { gzipSync } from 'node:zlib';
import { svelte } from '@sveltejs/vite-plugin-svelte';
import { defineConfig, type Plugin } from 'vite';
import { viteSingleFile } from 'vite-plugin-singlefile';

const wasmPath = fileURLToPath(new URL('./src/wasm/alignwave_wasm_bg.wasm', import.meta.url));
const VIRTUAL = 'virtual:alignwave-wasm';

/** Drops the glue's default `new URL('…_bg.wasm', import.meta.url)`: the
 * module is always passed in, and the default would make Vite emit the
 * wasm file a second time. */
function stripWasmUrl(): Plugin {
  return {
    name: 'alignwave-strip-wasm-url',
    enforce: 'pre',
    transform(code, id) {
      if (!id.endsWith('alignwave_wasm.js')) return null;
      const out = code.replace(/new URL\('alignwave_wasm_bg\.wasm', import\.meta\.url\)/g, 'undefined');
      if (out === code) this.error('alignwave_wasm.js: default wasm URL not found (wasm-bindgen glue changed?)');
      return { code: out, map: null };
    },
  };
}

function inlineWasm(): Plugin {
  return {
    name: 'alignwave-inline-wasm',
    resolveId(id) {
      return id === VIRTUAL ? '\0' + VIRTUAL : null;
    },
    load(id) {
      if (id !== '\0' + VIRTUAL) return null;
      if (!existsSync(wasmPath)) {
        this.error(`${wasmPath} is missing: run scripts/build-wasm.sh first`);
      }
      this.addWatchFile(wasmPath);
      const raw = readFileSync(wasmPath);
      const gz = gzipSync(raw, { level: 9 });
      return `export const WASM_GZ_B64 = ${JSON.stringify(gz.toString('base64'))};\nexport const WASM_BYTES = ${raw.length};\n`;
    },
  };
}

export default defineConfig({
  base: './',
  plugins: [stripWasmUrl(), inlineWasm(), svelte(), viteSingleFile({ removeViteModuleLoader: true })],
  worker: {
    format: 'iife',
    plugins: () => [stripWasmUrl()],
  },
  // `vite preview` with the headers `alignwave serve` sends (cross-origin
  // isolation), for working on the app without rebuilding the CLI.
  preview: {
    headers: {
      'Cross-Origin-Opener-Policy': 'same-origin',
      'Cross-Origin-Embedder-Policy': 'require-corp',
      'Cross-Origin-Resource-Policy': 'same-origin',
    },
  },
  build: {
    target: 'es2022',
    assetsInlineLimit: Number.MAX_SAFE_INTEGER,
    chunkSizeWarningLimit: 100_000,
    reportCompressedSize: false,
  },
});
