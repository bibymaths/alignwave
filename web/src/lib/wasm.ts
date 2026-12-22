// The inlined wasm module: gunzip the base64 the build embedded and compile
// it once on the page; the compiled module goes to the workers, which each
// instantiate it. Compiling is not a DP; nothing here runs one.
import { WASM_GZ_B64 } from 'virtual:alignwave-wasm';

export async function compileModule(): Promise<WebAssembly.Module> {
  const bin = atob(WASM_GZ_B64);
  const gz = new Uint8Array(bin.length);
  for (let k = 0; k < bin.length; k++) gz[k] = bin.charCodeAt(k);
  const stream = new Blob([gz]).stream().pipeThrough(new DecompressionStream('gzip'));
  const raw = await new Response(stream).arrayBuffer();
  return WebAssembly.compile(raw);
}
