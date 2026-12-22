// What this page can use (spec §9). Without cross-origin isolation or OPFS
// (file://, a plain http host) the app runs in limited mode: one worker,
// tiles in memory, and a banner pointing at `alignwave serve`.
import type { Capabilities } from './types';

// (module (func (result v128) v128.const i32x4 0 0 0 0)): validates only with SIMD.
const SIMD_PROBE = new Uint8Array([
  0, 97, 115, 109, 1, 0, 0, 0, 1, 5, 1, 96, 0, 1, 123, 3, 2, 1, 0, 10, 22, 1, 20, 0, 253, 12, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 0, 0, 0, 0, 0, 0, 0, 11,
]);

async function opfsAvailable(): Promise<boolean> {
  try {
    if (!navigator.storage?.getDirectory) return false;
    await navigator.storage.getDirectory();
    return true;
  } catch {
    return false;
  }
}

export async function capabilities(): Promise<Capabilities> {
  const fileProtocol = location.protocol === 'file:';
  const crossOriginIsolated = !!globalThis.crossOriginIsolated;
  const workers = typeof Worker === 'function';
  const simd = typeof WebAssembly === 'object' && WebAssembly.validate(SIMD_PROBE);
  const opfs = !fileProtocol && (await opfsAvailable());
  const reasons: string[] = [];
  if (fileProtocol) reasons.push('opened from a file (file://)');
  else if (!crossOriginIsolated) reasons.push('the page is not cross-origin isolated');
  if (!fileProtocol && !opfs) reasons.push('the origin private file system is not available');
  return {
    crossOriginIsolated,
    opfs,
    workers,
    simd,
    fileProtocol,
    limited: fileProtocol || !crossOriginIsolated || !opfs,
    reasons,
  };
}

/** On an https host without COOP/COEP headers (GitHub Pages), load the
 * vendored service-worker shim, which reloads the page once isolated. */
export function maybeLoadCoiShim(caps: Capabilities): boolean {
  if (caps.crossOriginIsolated || location.protocol !== 'https:' || !('serviceWorker' in navigator)) return false;
  const s = document.createElement('script');
  s.src = './coi-serviceworker.js';
  document.head.appendChild(s);
  return true;
}
