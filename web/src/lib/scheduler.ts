// Drives one tile job (a pairwise run or one MSA merge) through the pool:
// every tile of a wavefront is dispatched at once, awaited, recorded,
// encoded and stored, then the next wavefront starts
// (docs/worker-protocol.md, "Pairwise flow" 2). Cancellable through an
// AbortSignal: no new tile is sent once it fires, late results are dropped.
import * as aw from '../wasm/alignwave_wasm.js';
import type { TileStore } from './memstore';
import type { Pool } from './pool';
import type { PathJson, ProgressEvent, TilePlan, TileResult } from './types';

export interface TileJob {
  /** The orchestrator's handle of the job. */
  handle: number;
  /** The id the pool workers know the job by. */
  key: string;
  runId: string;
  plan: TilePlan;
  /** Mosaic handle the tiles are added to as they arrive, or null. */
  mosaic: number | null;
}

/** Resolves on the next task (MessageChannel: no timer clamping), so
 * queued messages such as `cancel` are handled between wavefronts. */
export function yieldNow(): Promise<void> {
  return new Promise((resolve) => {
    const ch = new MessageChannel();
    ch.port1.onmessage = () => {
      ch.port1.close();
      resolve();
    };
    ch.port2.postMessage(null);
  });
}

function abortError(): DOMException {
  return new DOMException('cancelled', 'AbortError');
}

export function checkAbort(signal?: AbortSignal) {
  if (signal?.aborted) throw abortError();
}

export async function runWavefronts(
  job: TileJob,
  pool: Pool,
  store: TileStore,
  onProgress: (e: ProgressEvent) => void,
  signal?: AbortSignal,
): Promise<void> {
  const { handle: h, key, runId, plan } = job;
  const stage = `dp.forward`;
  onProgress({ type: 'stage_start', id: stage, label: `DP forward · ${runId}`, total: plan.wavefronts });
  // Results of the last two wavefronts: top/left come from d-1, diag from d-2.
  let prev = new Map<string, TileResult>();
  let prev2 = new Map<string, TileResult>();
  const look = (at: [number, number]) => {
    const k = `${at[0]}_${at[1]}`;
    const r = prev.get(k) ?? prev2.get(k);
    if (!r) throw new Error(`invalid input: boundary of tile (${at[0]},${at[1]}) is not available`);
    return r;
  };
  for (let d = 0; d < plan.wavefronts; d++) {
    checkAbort(signal);
    const tiles = aw.wavefront(h, d) as [number, number][];
    const cur = new Map<string, TileResult>();
    await Promise.all(
      tiles.map(async ([ti, tj]) => {
        const deps = aw.tile_deps(h, ti, tj) as {
          top: [number, number] | null;
          left: [number, number] | null;
          diag: [number, number] | null;
        };
        const top = deps.top ? look(deps.top).bottom : null;
        const left = deps.left ? look(deps.left).right : null;
        const diag = deps.diag ? look(deps.diag).right : null;
        const r = await pool.run<TileResult>({ type: 'compute_tile', job_id: key, ti, tj, top, left, diag });
        if (signal?.aborted) return;
        aw.record_tile(h, ti, tj, r);
        const bytes = aw.encode_tile(h, ti, tj, r) as Uint8Array;
        if (job.mosaic !== null) aw.mosaic_add(job.mosaic, ti, tj, bytes);
        await store.put(runId, ti, tj, bytes);
        cur.set(`${ti}_${tj}`, r);
      }),
    );
    checkAbort(signal);
    prev2 = prev;
    prev = cur;
    onProgress({ type: 'advance', id: stage, n: 1 });
    await yieldNow();
  }
  onProgress({ type: 'stage_end', id: stage });
}

/** The traceback of a forward-complete job: the resumable walk fed with
 * tiles read asynchronously (OPFS), or the synchronous `traceback` over
 * the memstore. Keeps the path in the job either way. */
export async function traceJob(job: TileJob, store: TileStore, signal?: AbortSignal): Promise<PathJson> {
  const { handle: h, runId } = job;
  if (store.getSync) {
    return aw.traceback(h, (ti: number, tj: number) => store.getSync!(runId, ti, tj)) as PathJson;
  }
  const tb = aw.traceback_begin(h);
  try {
    let tiles: { ti: number; tj: number; bytes: Uint8Array }[] = [];
    for (;;) {
      const r = aw.traceback_step(tb, tiles) as { done: boolean; need?: [number, number][]; path?: PathJson };
      if (r.done) return r.path!;
      checkAbort(signal);
      tiles = await Promise.all(
        r.need!.map(async ([ti, tj]) => {
          const bytes = await store.get(runId, ti, tj);
          if (!bytes) throw new Error(`store error: tile (${ti},${tj}) of ${runId} is not stored`);
          return { ti, tj, bytes };
        }),
      );
    }
  } finally {
    aw.free_job(tb);
  }
}
