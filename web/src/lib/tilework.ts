// The pool side of the worker protocol (docs/worker-protocol.md): `init`,
// `compute_tile`, `recompute_tile`. Shared by the pool worker
// (workers/tile.worker.ts) and the in-process pool of limited mode, so both
// run exactly the same calls.
import * as aw from '../wasm/alignwave_wasm.js';

export type TileMsg =
  | { type: 'debug_trap'; id: number }
  | { type: 'init'; id: number; job_id: string; spec: unknown }
  | { type: 'init'; id: number; free: string }
  | {
      type: 'compute_tile' | 'recompute_tile';
      id: number;
      job_id: string;
      ti: number;
      tj: number;
      top: Int32Array | null;
      left: Int32Array | null;
      diag: Int32Array | null;
    }
  | {
      /** Several tiles of one job (playback of small tiles), in order. */
      type: 'recompute_tiles';
      id: number;
      job_id: string;
      tiles: { ti: number; tj: number; top: Int32Array | null; left: Int32Array | null; diag: Int32Array | null }[];
    };

/** Local job handles of this instance, by the orchestrator's job id. */
export class TileWorkerState {
  private jobs = new Map<string, number>();

  /** Runs one message; returns its value and the buffers to transfer. */
  handle(msg: TileMsg): { value: unknown; transfer: Transferable[] } {
    // Test hook (web/tests): a trap, as an out-of-memory would raise. Here,
    // not in the worker's message handler, so that both pools (the worker
    // pool and the in-process one of memory storage) take it the same way.
    if (msg.type === 'debug_trap') throw new WebAssembly.RuntimeError('unreachable (debug_trap)');
    if (msg.type === 'init') {
      if ('free' in msg) {
        this.free(msg.free);
        return { value: null, transfer: [] };
      }
      this.free(msg.job_id);
      const plan = aw.job_from_spec(msg.spec);
      this.jobs.set(msg.job_id, plan.job as number);
      return { value: { job: plan.job }, transfer: [] };
    }
    const h = this.jobs.get(msg.job_id);
    if (h === undefined) throw new Error(`invalid input: job '${msg.job_id}' is not initialised in this worker`);
    if (msg.type === 'compute_tile') {
      const r = aw.compute_tile(h, msg.ti, msg.tj, msg.top ?? undefined, msg.left ?? undefined, msg.diag ?? undefined);
      return { value: r, transfer: [r.bottom.buffer, r.right.buffer, r.lod.buffer] };
    }
    if (msg.type === 'recompute_tiles') {
      const out = [];
      const transfer: Transferable[] = [];
      for (const t of msg.tiles) {
        const c = aw.recompute_tile(h, t.ti, t.tj, t.top ?? undefined, t.left ?? undefined, t.diag ?? undefined);
        out.push(c);
        transfer.push(c.h.buffer, c.e.buffer, c.f.buffer);
      }
      return { value: out, transfer };
    }
    const c = aw.recompute_tile(h, msg.ti, msg.tj, msg.top ?? undefined, msg.left ?? undefined, msg.diag ?? undefined);
    return { value: c, transfer: [c.h.buffer, c.e.buffer, c.f.buffer] };
  }

  free(jobId: string): void {
    const h = this.jobs.get(jobId);
    if (h !== undefined) {
      this.jobs.delete(jobId);
      try {
        aw.free_job(h);
      } catch {
        /* already gone */
      }
    }
  }

  freeAll(): void {
    for (const k of [...this.jobs.keys()]) this.free(k);
  }
}

/** A trap of the module (out of memory, `unreachable`): the instance may be
 * left inconsistent, so the worker holding it is replaced. */
export function isFatal(e: unknown): boolean {
  return typeof WebAssembly !== 'undefined' && e instanceof WebAssembly.RuntimeError;
}

/** The message shown for a trap. */
export function fatalMessage(e: unknown): string {
  return `the alignment engine stopped (out of memory or an internal error: ${errorMessage(e)}). The workers were restarted; try a smaller input, a smaller tile, or the CLI for runs this large`;
}

export function errorMessage(e: unknown): string {
  if (e instanceof Error) return e.message;
  if (typeof e === 'string') return e;
  try {
    return JSON.stringify(e);
  } catch {
    return String(e);
  }
}
