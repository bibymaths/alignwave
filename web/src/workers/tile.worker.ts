// Pool worker: its own instance of the module, runs compute_tile /
// recompute_tile for the orchestrator (docs/worker-protocol.md).
import init from '../wasm/alignwave_wasm.js';
import { TileWorkerState, errorMessage, type TileMsg } from '../lib/tilework';

const scope = self as unknown as DedicatedWorkerGlobalScope;
const state = new TileWorkerState();
let ready: Promise<unknown> | null = null;

scope.onmessage = async (ev: MessageEvent) => {
  const msg = ev.data as ({ type: 'boot'; id: number; module: WebAssembly.Module | ArrayBuffer } | TileMsg);
  try {
    if (msg.type === 'boot') {
      ready = init({ module_or_path: msg.module });
      await ready;
      scope.postMessage({ type: 'result', id: msg.id, value: null });
      return;
    }
    if (!ready) throw new Error('worker not booted');
    await ready;
    const { value, transfer } = state.handle(msg);
    scope.postMessage({ type: 'result', id: msg.id, value }, transfer);
  } catch (e) {
    scope.postMessage({ type: 'error', id: msg.id, message: errorMessage(e) });
  }
};
