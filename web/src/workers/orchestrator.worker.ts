// The orchestrator (docs/worker-protocol.md, "Roles"): one dedicated worker
// that owns the job. It parses inputs, plans pairwise runs and MSAs, drives
// the pool through the wavefronts, keeps the tiles (OPFS, or the memstore
// in limited mode), traces, renders plots, builds and opens bundles. The UI
// thread only sends commands and renders what comes back.
import init, * as aw from '../wasm/alignwave_wasm.js';
import TileWorker from './tile.worker.ts?worker&inline';
import { MemStore, type TileStore } from '../lib/memstore';
import { OpfsStore, opfsUsable, sweepStale } from '../lib/opfs';
import { InlinePool, PoolBrokenError, WorkerPool, liveWorkers, type Pool } from '../lib/pool';
import { checkAbort, runWavefronts, traceJob, type TileJob } from '../lib/scheduler';
import { errorMessage, fatalMessage, isFatal } from '../lib/tilework';
import type {
  BootInfo,
  Environment,
  Grid,
  ImportedBundle,
  MergePlan,
  Mosaic,
  MsaResult,
  PairResult,
  Parsed,
  PlaybackRun,
  ProgressEvent,
  RunOutcome,
  SeqRecord,
  TilePlan,
  Warning,
} from '../lib/types';

const scope = self as unknown as DedicatedWorkerGlobalScope;

interface InputFile {
  name: string;
  bytes: Uint8Array;
}

interface RunState {
  job: TileJob;
  playback: PlaybackRun;
}

interface Session {
  jobId: string;
  store: TileStore;
  controller: AbortController;
  runs: Map<string, RunState>;
  results: number[];
  /** Handles to free when the session ends (jobs, mosaics, results, msa, bundle). */
  handles: Set<number>;
  poolJobs: Set<string>;
  inputs: InputFile[];
  inputWarnings: Warning[];
  bundle: number | null;
  bundleBytes: Uint8Array | null;
  bundleSize: number;
  bundleFiles: string[];
  bundleName: string;
  imported: boolean;
}

let module: WebAssembly.Module | null = null;
let wantLimited = false;
let storage: 'opfs' | 'memory' = 'memory';
let pool: Pool | null = null;
let session: Session | null = null;
let nextJob = 1;
// Test hooks (web/tests): trap a pool worker when the next bundle import
// sets up playback; fail the next prepare_bundle once.
let trapNextImport = false;
let failNextBundle = false;
let environment: Environment | null = null;

const post = (msg: unknown, transfer: Transferable[] = []) => scope.postMessage(msg, transfer);

function status() {
  post({ type: 'status', workers: pool instanceof WorkerPool ? liveWorkers : 0, active: !!session && !session.controller.signal.aborted });
}

function makePool(): Pool {
  if (storage === 'memory' || wantLimited) return new InlinePool();
  return new WorkerPool(navigator.hardwareConcurrency - 1 || 1, () => new TileWorker());
}

async function ensurePool(): Promise<Pool> {
  // a pool that broke outside a command (a worker died between calls, or
  // a fire-and-forget `free` found it trapped) is replaced, not reused
  if (pool instanceof WorkerPool && pool.broken) dropPool();
  if (pool) return pool;
  const p = makePool();
  if (p instanceof WorkerPool) await p.broadcast({ type: 'boot', module });
  pool = p;
  status();
  return p;
}

function dropPool() {
  pool?.terminate();
  pool = null;
  // the jobs lived in the dropped workers: a new pool is told again (ensureInit)
  session?.poolJobs.clear();
  status();
}

/** Makes sure the current pool knows run `r`'s job (a replaced pool does not). */
async function ensureInit(s: Session, r: RunState, p: Pool) {
  if (s.poolJobs.has(r.job.key)) return;
  await p.broadcast({ type: 'init', job_id: r.job.key, spec: aw.job_spec(r.job.handle) });
  s.poolJobs.add(r.job.key);
}

function freeHandle(h: number) {
  try {
    aw.free_job(h);
  } catch {
    /* already freed */
  }
}

async function endSession(s: Session | null = session) {
  if (!s) return;
  if (session === s) session = null;
  s.controller.abort();
  for (const h of s.handles) freeHandle(h);
  if (pool) {
    for (const k of s.poolJobs) pool.broadcast({ type: 'init', free: k }).catch(() => {});
  }
  await s.store.destroy().catch(() => {});
}

async function newSession(inputs: InputFile[], inputWarnings: Warning[]): Promise<Session> {
  await endSession();
  // the OPFS store adds its `aw-` prefix (docs/worker-protocol.md)
  const jobId = `${Date.now().toString(36)}-${nextJob++}`;
  let store: TileStore;
  if (storage === 'opfs') {
    try {
      store = await OpfsStore.open(jobId);
    } catch {
      storage = 'memory';
      dropPool();
      store = new MemStore();
    }
  } else {
    store = new MemStore();
  }
  session = {
    jobId,
    store,
    controller: new AbortController(),
    runs: new Map(),
    results: [],
    handles: new Set(),
    poolJobs: new Set(),
    inputs,
    inputWarnings,
    bundle: null,
    bundleBytes: null,
    bundleSize: 0,
    bundleFiles: [],
    bundleName: '',
    imported: false,
  };
  status();
  return session;
}

// ---------- progress ----------

let lastAdvance = 0;
function progress(jobId: string) {
  return (event: ProgressEvent) => {
    // Advances are frequent in whole-job calls; others always go through.
    if (event.type === 'advance') {
      const now = performance.now();
      if (now - lastAdvance < 40) {
        pendingAdvance.set(event.id, (pendingAdvance.get(event.id) ?? 0) + (event.n ?? 1));
        return;
      }
      lastAdvance = now;
      const extra = pendingAdvance.get(event.id) ?? 0;
      pendingAdvance.delete(event.id);
      post({ type: 'progress', job_id: jobId, event: { ...event, n: (event.n ?? 1) + extra } });
      return;
    }
    if (event.type === 'stage_end') {
      const extra = pendingAdvance.get(event.id);
      if (extra) {
        pendingAdvance.delete(event.id);
        post({ type: 'progress', job_id: jobId, event: { type: 'advance', id: event.id, n: extra } });
      }
    }
    post({ type: 'progress', job_id: jobId, event });
  };
}
const pendingAdvance = new Map<string, number>();

// ---------- tile jobs ----------

function computedMask(h: number, grid: Grid): Uint8Array {
  const out = new Uint8Array(grid.tiles_r * grid.tiles_c);
  for (let ti = 0; ti < grid.tiles_r; ti++)
    for (let tj = 0; tj < grid.tiles_c; tj++) {
      out[ti * grid.tiles_c + tj] = (aw.tile_deps(h, ti, tj) as { computed: boolean }).computed ? 1 : 0;
    }
  return out;
}

async function driveJob(
  s: Session,
  plan: TilePlan,
  label: string,
  rowSeq: string | null,
  colSeq: string | null,
  onProgress: (e: ProgressEvent) => void,
): Promise<RunState> {
  const signal = s.controller.signal;
  const p = await ensurePool();
  const key = `${s.jobId}/${plan.run_id}`;
  s.handles.add(plan.job);
  await p.broadcast({ type: 'init', job_id: key, spec: aw.job_spec(plan.job) });
  s.poolJobs.add(key);
  checkAbort(signal);
  const mosaic = aw.mosaic_begin(plan.job) as number;
  s.handles.add(mosaic);
  const job: TileJob = { handle: plan.job, key, runId: plan.run_id, plan, mosaic };
  await runWavefronts(job, p, s.store, onProgress, signal);
  onProgress({ type: 'stage_start', id: 'dp.traceback', label: `Traceback · ${plan.run_id}`, total: null });
  const path = await traceJob(job, s.store, signal);
  onProgress({ type: 'stage_end', id: 'dp.traceback' });
  checkAbort(signal);
  const mv = aw.mosaic_values(mosaic) as Mosaic;
  const playback: PlaybackRun = {
    run_id: plan.run_id,
    label,
    grid: plan.grid,
    mode: plan.mode,
    mosaic: mv,
    path,
    computed: computedMask(plan.job, plan.grid),
    wavefronts: plan.wavefronts,
    rowSeq,
    colSeq,
    interactive: true,
  };
  const st: RunState = { job, playback };
  s.runs.set(plan.run_id, st);
  return st;
}

// ---------- commands ----------

async function boot(msg: { module: WebAssembly.Module | ArrayBuffer; limited: boolean }): Promise<BootInfo> {
  await init({ module_or_path: msg.module });
  module = msg.module instanceof WebAssembly.Module ? msg.module : await WebAssembly.compile(msg.module);
  wantLimited = msg.limited;
  storage = !wantLimited && (await opfsUsable()) ? 'opfs' : 'memory';
  if (storage === 'opfs') await sweepStale();
  const poolSize = storage === 'opfs' ? Math.max(1, Math.min((navigator.hardwareConcurrency || 2) - 1, 16)) : 1;
  const kernel = aw.kernel_name();
  environment = {
    cross_origin_isolated: !!(self as { crossOriginIsolated?: boolean }).crossOriginIsolated,
    opfs: storage === 'opfs',
    workers: poolSize,
    simd: kernel === 'simd128',
  };
  return {
    version: aw.version(),
    kernel,
    poolSize,
    storage,
    libraryMaxBytes: aw.library_default_max_bytes(),
    environment,
  };
}

function parse(msg: { files: InputFile[]; kind: 'pairwise' | 'msa' }): Parsed {
  return aw.parse_inputs(msg.files, msg.kind) as Parsed;
}

interface PairwiseOpts {
  mode: string;
  matrix?: string;
  gap_open?: number;
  gap_extend?: number;
  tile?: number;
  kernel?: string;
  anchoring?: string;
  local_hits?: number;
}

async function runPairwise(msg: {
  inputs: InputFile[];
  input_warnings: Warning[];
  a: SeqRecord;
  b: SeqRecord;
  opts: PairwiseOpts;
}): Promise<RunOutcome> {
  const s = await newSession(msg.inputs, msg.input_warnings);
  return guarded(s, () => pairwiseBody(s, msg));
}

/** Runs `f`; once the session is cancelled any failure is a cancel. */
async function guarded<T>(s: Session, f: () => Promise<T>): Promise<T> {
  try {
    return await f();
  } catch (e) {
    if (s.controller.signal.aborted) {
      await endSession(s);
      throw new DOMException('cancelled', 'AbortError');
    }
    throw e;
  }
}

async function pairwiseBody(
  s: Session,
  msg: { a: SeqRecord; b: SeqRecord; opts: PairwiseOpts },
): Promise<RunOutcome> {
  const onProgress = progress(s.jobId);
  const t0 = performance.now();
  const { a, b, opts } = msg;
  const cells = a.seq.length * b.seq.length;
  const anchoring = opts.anchoring ?? 'auto';
  const whole = (opts.local_hits ?? 1) > 1 || anchoring === 'force' || (anchoring === 'auto' && cells > 5e10);
  let result: PairResult;
  let runs: PlaybackRun[] = [];
  let note: string | null = null;
  if (whole) {
    note =
      'This run needs the whole-job path (anchoring or several local hits), which runs in one worker without tile playback.';
    onProgress({ type: 'stage_start', id: 'align', label: 'Aligning (whole job)', total: null });
    result = aw.align_pairwise(a, b, opts, onProgress) as PairResult;
    onProgress({ type: 'stage_end', id: 'align' });
  } else {
    const plan = aw.plan_pairwise(a, b, opts) as TilePlan;
    const label = `${a.id} × ${b.id}`;
    await driveJob(s, plan, label, a.seq, b.seq, onProgress);
    result = aw.finish_pairwise(plan.job) as PairResult;
    runs = [s.runs.get(plan.run_id)!.playback];
  }
  checkAbort(s.controller.signal);
  s.handles.add(result.result);
  s.results = [result.result];
  return { kind: 'pairwise', result, runs, note, timings: { align: Math.round(performance.now() - t0) }, tile_bytes: s.store.totalBytes };
}

interface MsaOptsIn {
  matrix?: string;
  gap_open?: number;
  gap_extend?: number;
  ref_gaps?: { open: number; extend: number };
  tree?: string;
  builders?: string[];
  refine_rounds?: number;
  refine_iters?: number;
  /** A u64: the page sends a BigInt (exact past 2^53); the module reads it as u64. */
  seed?: bigint;
  tile?: number;
  kernel?: string;
}

async function runMsa(msg: {
  inputs: InputFile[];
  input_warnings: Warning[];
  records: SeqRecord[];
  opts: MsaOptsIn;
}): Promise<RunOutcome> {
  const s = await newSession(msg.inputs, msg.input_warnings);
  return guarded(s, () => msaBody(s, msg));
}

async function msaBody(s: Session, msg: { records: SeqRecord[]; opts: MsaOptsIn }): Promise<RunOutcome> {
  const signal = s.controller.signal;
  const onProgress = progress(s.jobId);
  const t0 = performance.now();
  const plan = aw.plan_msa(msg.records, { ...msg.opts, playback: true }, onProgress) as {
    msa: number;
    builders: { name: string; merges: number }[];
    gaps: MsaResult['gaps'];
    warnings: Warning[];
    tile: number;
  };
  s.handles.add(plan.msa);
  checkAbort(signal);
  const tPlan = performance.now();
  const ids = msg.records.map((r) => r.id);
  const all = new Map<string, RunState>();
  for (const b of plan.builders) {
    const stage = `msa.merges.${b.name}`;
    onProgress({ type: 'stage_start', id: stage, label: `MSA merges (${b.name})`, total: b.merges });
    for (;;) {
      checkAbort(signal);
      const mp = aw.msa_next_merge(plan.msa, b.name) as MergePlan | null;
      if (!mp) break;
      const label = `${b.name} merge ${mp.index + 1}: ${mp.grid.m} × ${mp.grid.n} columns${mp.band ? ' (banded)' : ''}`;
      // the merge's own wavefronts, as one rolling stage under the merge count
      const k = mp.index + 1;
      const perMerge = (e: ProgressEvent) => {
        if (e.type === 'stage_start' && e.id === 'dp.forward') {
          onProgress({ ...e, id: 'msa.merge', label: `${b.name} merge ${k}/${b.merges}: wavefronts` });
        } else if (e.id === 'dp.forward') onProgress({ ...e, id: 'msa.merge' });
      };
      const st = await driveJob(s, mp, label, null, null, perMerge);
      all.set(mp.run_id, st);
      aw.msa_complete_merge(plan.msa, b.name, mp.job);
      onProgress({ type: 'advance', id: stage, n: 1 });
    }
    onProgress({ type: 'stage_end', id: stage });
  }
  const tMerge = performance.now();
  const result = aw.msa_finish(plan.msa, onProgress) as MsaResult;
  s.handles.add(result.result);
  checkAbort(signal);
  // Keep the chosen builder's merges (the bundle's dp/ runs); drop the rest.
  const keep = new Set(result.steps.map((st) => st.run_id));
  for (const [runId, st] of all) {
    if (keep.has(runId)) continue;
    s.runs.delete(runId);
    await s.store.dropRun(runId);
    pool?.broadcast({ type: 'init', free: st.job.key }).catch(() => {});
    s.poolJobs.delete(st.job.key);
  }
  const runs = result.steps
    .map((st) => {
      const r = s.runs.get(st.run_id);
      if (!r) return null;
      const name = (k: number) => (k < ids.length ? ids[k] : `node ${k}`);
      r.playback.label = `Step ${st.index + 1}: ${name(st.left)} (${st.left_len}) + ${name(st.right)} (${st.right_len})`;
      return r.playback;
    })
    .filter((x): x is PlaybackRun => !!x);
  s.results = [result.result];
  return {
    kind: 'msa',
    result,
    runs,
    plan: { builders: plan.builders, gaps: plan.gaps, warnings: plan.warnings },
    timings: {
      plan: Math.round(tPlan - t0),
      merges: Math.round(tMerge - tPlan),
      finish: Math.round(performance.now() - tMerge),
    },
    tile_bytes: s.store.totalBytes,
  };
}

async function recompute(msg: { run_id: string; ti: number; tj: number }) {
  const s = session;
  if (!s) throw new Error('invalid input: no run to play back');
  const r = s.runs.get(msg.run_id);
  if (!r) throw new Error(`invalid input: run '${msg.run_id}' has no stored tiles`);
  const h = r.job.handle;
  const deps = aw.tile_deps(h, msg.ti, msg.tj) as {
    computed: boolean;
    top: [number, number] | null;
    left: [number, number] | null;
    diag: [number, number] | null;
  };
  if (!deps.computed) return null;
  const read = async (at: [number, number] | null, side: 'bottom' | 'right') => {
    if (!at) return null;
    const bytes = await s.store.get(msg.run_id, at[0], at[1]);
    if (!bytes) throw new Error(`store error: tile (${at[0]},${at[1]}) of ${msg.run_id} is not stored`);
    return (aw.decode_tile(bytes) as Record<'bottom' | 'right', Int32Array>)[side];
  };
  const [top, left, diag] = await Promise.all([read(deps.top, 'bottom'), read(deps.left, 'right'), read(deps.diag, 'right')]);
  const p = await ensurePool();
  await ensureInit(s, r, p);
  return p.run({ type: 'recompute_tile', job_id: r.job.key, ti: msg.ti, tj: msg.tj, top, left, diag });
}

/** The cells of tiles `[ti0, ti1) x [tj0, tj1)` of a run, packed (playback
 * of small tiles fetches blocks, not single tiles): one `recompute_tiles`
 * call per pool worker, each tile's boundaries read from the store once.
 * Returns `null` if no tile of the block is computed, else `{r0, r1, c0,
 * c1, h, e, f, computed}` over the block's rectangle (row-major
 * `Int32Array`s; cells of uncomputed tiles are 0) with `computed` a
 * `Uint8Array` per tile of the block, row-major. */
async function recomputeBlock(msg: { run_id: string; ti0: number; tj0: number; ti1: number; tj1: number }) {
  const s = session;
  if (!s) throw new Error('invalid input: no run to play back');
  const r = s.runs.get(msg.run_id);
  if (!r) throw new Error(`invalid input: run '${msg.run_id}' has no stored tiles`);
  const g = r.playback.grid;
  const ti0 = Math.max(0, msg.ti0);
  const tj0 = Math.max(0, msg.tj0);
  const ti1 = Math.min(g.tiles_r, msg.ti1);
  const tj1 = Math.min(g.tiles_c, msg.tj1);
  if ((ti1 - ti0) * (tj1 - tj0) > 4096) throw new Error('invalid input: at most 4096 tiles per block');
  const h = r.job.handle;
  const decoded = new Map<string, Promise<Record<'bottom' | 'right', Int32Array>>>();
  const tileOf = (at: [number, number]) => {
    const k = `${at[0]}_${at[1]}`;
    let d = decoded.get(k);
    if (!d) {
      d = s.store.get(msg.run_id, at[0], at[1]).then((bytes) => {
        if (!bytes) throw new Error(`store error: tile (${at[0]},${at[1]}) of ${msg.run_id} is not stored`);
        return aw.decode_tile(bytes) as Record<'bottom' | 'right', Int32Array>;
      });
      decoded.set(k, d);
    }
    return d;
  };
  const side = async (at: [number, number] | null, which: 'bottom' | 'right') => (at ? (await tileOf(at))[which] : null);
  const reads: Promise<{ ti: number; tj: number; top: Int32Array | null; left: Int32Array | null; diag: Int32Array | null }>[] = [];
  for (let ti = ti0; ti < ti1; ti++)
    for (let tj = tj0; tj < tj1; tj++) {
      const deps = aw.tile_deps(h, ti, tj) as {
        computed: boolean;
        top: [number, number] | null;
        left: [number, number] | null;
        diag: [number, number] | null;
      };
      if (!deps.computed) continue;
      reads.push(
        Promise.all([side(deps.top, 'bottom'), side(deps.left, 'right'), side(deps.diag, 'right')]).then(([top, left, diag]) => ({
          ti,
          tj,
          top,
          left,
          diag,
        })),
      );
    }
  const items = await Promise.all(reads);
  if (!items.length) return null;
  const p = await ensurePool();
  await ensureInit(s, r, p);
  const n = Math.min(p.size, items.length);
  const per = Math.ceil(items.length / n);
  const parts = await Promise.all(
    Array.from({ length: n }, (_, k) =>
      p.run<unknown[]>({ type: 'recompute_tiles', id: 0, job_id: r.job.key, tiles: items.slice(k * per, (k + 1) * per) }),
    ),
  );
  // pack the tiles into one rectangle: one set of arrays per block, not
  // per tile (at tile size 1 a tile is one cell)
  const tile = g.tile;
  const r0 = ti0 * tile + 1;
  const c0 = tj0 * tile + 1;
  const r1 = Math.min(g.m, ti1 * tile) + 1;
  const c1 = Math.min(g.n, tj1 * tile) + 1;
  const W = c1 - c0;
  const size = (r1 - r0) * W;
  const H = new Int32Array(size);
  const E = new Int32Array(size);
  const F = new Int32Array(size);
  const computed = new Uint8Array((ti1 - ti0) * (tj1 - tj0));
  for (const c of parts.flat() as { r0: number; r1: number; c0: number; c1: number; h: Int32Array; e: Int32Array; f: Int32Array }[]) {
    const w = c.c1 - c.c0;
    for (let r = c.r0; r < c.r1; r++) {
      const from = (r - c.r0) * w;
      const to = (r - r0) * W + (c.c0 - c0);
      H.set(c.h.subarray(from, from + w), to);
      E.set(c.e.subarray(from, from + w), to);
      F.set(c.f.subarray(from, from + w), to);
    }
    computed[(Math.floor((c.r0 - 1) / tile) - ti0) * (tj1 - tj0) + (Math.floor((c.c0 - 1) / tile) - tj0)] = 1;
  }
  return { r0, r1, c0, c1, h: H, e: E, f: F, computed };
}

function renderPlot(msg: { kind: string; format: string; run_id?: string }): Uint8Array {
  const s = session;
  if (!s) throw new Error('invalid input: no result to plot');
  if (msg.kind === 'dp_heatmap') {
    const r = msg.run_id ? s.runs.get(msg.run_id) : undefined;
    if (!r || r.job.mosaic === null) throw new Error(`invalid input: run '${msg.run_id}' has no DP mosaic`);
    return aw.render_plot('dp_heatmap', { mosaic: r.job.mosaic }, msg.format);
  }
  if (!s.results.length) throw new Error('invalid input: no result to plot');
  return aw.render_plot(msg.kind, { result: s.results[0] }, msg.format);
}

interface PreparedBundle {
  name: string;
  size: number;
  files: string[];
}

/** Builds the run's bundle (the CLI's layout), keeps its bytes for
 * download and opens it, so its files (CLUSTAL, plots, reports) can be
 * shown and downloaded one by one. */
async function prepareBundle(msg: {
  viewer: Uint8Array;
  created_utc: string;
  command: string;
  png: boolean;
  no_inputs: boolean;
  bundle_name: string;
  timings_ms: Record<string, number>;
}): Promise<PreparedBundle> {
  const s = session;
  if (!s) throw new Error('invalid input: nothing to export yet: run an alignment first');
  if (s.imported) return { name: s.bundleName, size: s.bundleSize, files: s.bundleFiles };
  if (!s.results.length) throw new Error('invalid input: nothing to export yet: run an alignment first');
  if (failNextBundle) {
    failNextBundle = false;
    throw new Error('store error: the bundle could not be built (debug_fail_bundle)');
  }
  // Peak memory: the tiles are read into this Map (T bytes) and copied into
  // the module (T more; wasm memory does not shrink), the zip comes back (Z)
  // and open_bundle copies it in again (Z). The Map is dropped on return and
  // the JS copy of the zip on download (bundle_bytes hands it off). Hence the
  // app builds automatically only up to AUTO_BUNDLE_MAX_BYTES of tiles.
  let files = new Map<string, Uint8Array>();
  for (const f of s.inputs) files.set(`inputs/${f.name}`, f.bytes);
  files.set('viewer.html', msg.viewer);
  for (const runId of s.runs.keys()) {
    for (const [ti, tj] of s.store.tiles(runId)) {
      const b = await s.store.get(runId, ti, tj);
      if (b) files.set(`tiles/${runId}/t_${ti}_${tj}.bin`, b);
    }
  }
  const bytes = aw.build_bundle(
    {
      results: s.results,
      created_utc: msg.created_utc,
      command: msg.command,
      input_warnings: s.inputWarnings,
      png: msg.png,
      no_inputs: msg.no_inputs,
      bundle_name: msg.bundle_name,
      timings_ms: msg.timings_ms,
      // as the about panel shows it; `simd` is the run's kernel (the
      // module fills it from the results: a run with --kernel scalar has none)
      environment: environment ? { ...environment, simd: undefined } : undefined,
    },
    files,
  ) as Uint8Array;
  files = new Map();
  if (s.bundle !== null) {
    freeHandle(s.bundle);
    s.handles.delete(s.bundle);
  }
  const opened = aw.open_bundle(bytes) as { handle: number; files: string[] };
  s.bundle = opened.handle;
  s.handles.add(opened.handle);
  s.bundleBytes = bytes;
  s.bundleSize = bytes.length;
  s.bundleFiles = opened.files;
  s.bundleName = `${msg.bundle_name}.awb`;
  return { name: s.bundleName, size: bytes.length, files: opened.files };
}

/** Hands the built bundle's bytes to the page (transferred, not copied) and
 * forgets them: `null` once handed off (or for an import, whose bytes the
 * page has); the page then calls `prepare_bundle` again for another copy. */
function bundleBytes(): Uint8Array | null {
  const s = session;
  if (!s) throw new Error('invalid input: the bundle is not built yet');
  const b = s.bundleBytes;
  s.bundleBytes = null;
  return b;
}

// ---------- bundle import ----------

const dec = new TextDecoder();

function parseAligned(text: string): { ids: string[]; rows: string[] } {
  const ids: string[] = [];
  const rows: string[] = [];
  for (const line of text.split(/\r?\n/)) {
    if (line.startsWith('>')) {
      ids.push(line.slice(1).trim().split(/\s+/)[0] ?? '');
      rows.push('');
    } else if (rows.length) {
      rows[rows.length - 1] += line.trim();
    }
  }
  return { ids, rows };
}

function parseTsvMatrix(text: string): { ids: string[]; values: number[][] } {
  const lines = text.split(/\r?\n/).filter((l) => l.length);
  const ids: string[] = [];
  const values: number[][] = [];
  for (const l of lines.slice(1)) {
    const cells = l.split('\t');
    ids.push(cells[0]);
    values.push(cells.slice(1).map(Number));
  }
  return { ids, values };
}

/** Playback of an imported pairwise bundle's runs (its stored tiles
 * replayed into the session's store). A tile worker that traps here is not
 * swallowed: the pool is replaced on the spot, the remaining runs go
 * without playback, and `crash` says why (the page shows it). A trap of
 * this worker's own module is rethrown (the page replaces this worker). */
async function importPairPlayback(
  s: Session,
  files: string[],
  manifest: any,
  trap = false,
): Promise<{ runs: PlaybackRun[]; crash: string | null }> {
  const none = { runs: [], crash: null };
  const opts = manifest?.options ?? {};
  if (opts.kind !== 'pairwise') return none;
  const inputs = files.filter((f) => f.startsWith('inputs/'));
  if (!inputs.length || typeof opts.matrix !== 'string') return none;
  const parsed = aw.parse_inputs(
    inputs.map((f) => ({ name: f.slice(7), bytes: aw.bundle_file(s.bundle!, f) })),
    'pairwise',
  ) as Parsed;
  const find = (id: string) => parsed.records.find((r) => r.id === id || r.original_header === id);
  const a = find(opts.a);
  const b = find(opts.b);
  if (!a || !b) return none;
  const out: PlaybackRun[] = [];
  for (const run of manifest.runs ?? []) {
    if (run.kind !== 'pair') continue;
    const prefix = `dp/${run.run_id}/`;
    const tiles = files.filter((f) => f.startsWith(prefix) && f.endsWith('.awdp'));
    if (!tiles.length) continue;
    try {
      const plan = aw.plan_pairwise(a, b, {
        mode: run.mode,
        matrix: opts.matrix,
        gap_open: opts.gap_open,
        gap_extend: opts.gap_extend,
        tile: run.tile,
        anchoring: 'off',
      }) as TilePlan;
      s.handles.add(plan.job);
      if (plan.run_id !== run.run_id || plan.computed_tiles !== tiles.length) continue;
      const mosaic = aw.mosaic_begin(plan.job) as number;
      s.handles.add(mosaic);
      for (const f of tiles) {
        const bytes = aw.bundle_file(s.bundle!, f) as Uint8Array;
        const t = aw.decode_tile(bytes) as { ti: number; tj: number };
        aw.record_tile(plan.job, t.ti, t.tj, t);
        aw.mosaic_add(mosaic, t.ti, t.tj, bytes);
        await s.store.put(plan.run_id, t.ti, t.tj, bytes);
      }
      const job: TileJob = { handle: plan.job, key: `${s.jobId}/${plan.run_id}`, runId: plan.run_id, plan, mosaic };
      const path = await traceJob(job, s.store);
      const p = await ensurePool();
      if (trap) {
        trap = false;
        await p.run({ type: 'debug_trap', id: 0 });
      }
      await p.broadcast({ type: 'init', job_id: job.key, spec: aw.job_spec(plan.job) });
      s.poolJobs.add(job.key);
      const playback: PlaybackRun = {
        run_id: plan.run_id,
        label: `${a.id} × ${b.id} (${run.mode})`,
        grid: plan.grid,
        mode: plan.mode,
        mosaic: aw.mosaic_values(mosaic) as Mosaic,
        path,
        computed: computedMask(plan.job, plan.grid),
        wavefronts: plan.wavefronts,
        rowSeq: a.seq,
        colSeq: b.seq,
        interactive: true,
      };
      s.runs.set(plan.run_id, { job, playback });
      out.push(playback);
    } catch (e) {
      if (isFatal(e)) throw e; // a trap of this worker: the page replaces it
      if (e instanceof PoolBrokenError) {
        // a tile worker trapped: replace the pool now (no broken pool is
        // left for a later command to trip over) and stop replaying
        dropPool();
        return { runs: out, crash: e.message };
      }
      /* playback unavailable for this run: the figures remain */
    }
  }
  return { runs: out, crash: null };
}

async function openBundle(msg: { bytes: Uint8Array; name: string }): Promise<ImportedBundle> {
  // the test hook is for this import only, whether or not it has playback
  const trap = trapNextImport;
  trapNextImport = false;
  const opened = aw.open_bundle(msg.bytes) as { handle: number; manifest: any; files: string[] };
  const s = await newSession([], []);
  s.imported = true;
  s.bundleBytes = null; // the page keeps the imported file for downloads
  s.bundleSize = msg.bytes.length;
  s.bundleFiles = opened.files;
  s.bundleName = msg.name;
  // Imports keep their tiles in memory: they are in the bundle already.
  if (s.store.kind === 'opfs') await s.store.destroy();
  s.store = new MemStore();
  s.bundle = opened.handle;
  s.handles.add(opened.handle);
  const files = opened.files;
  const text = (rel: string) => dec.decode(aw.bundle_file(opened.handle, rel));
  const kind = opened.manifest?.options?.kind === 'msa' ? 'msa' : opened.manifest?.options?.kind === 'pairwise' ? 'pairwise' : 'unknown';
  const alignments = files
    .filter((f) => /^alignment\/.*\.fasta$/.test(f))
    .map((f) => ({ name: f.slice('alignment/'.length), ...parseAligned(text(f)) }));
  const nwk = files.find((f) => /^tree\/.*\.(nwk|newick)$/.test(f));
  const ident = files.find((f) => f === 'matrices/percent_identity.tsv');
  const summary = files.includes('report/summary.json') ? JSON.parse(text('report/summary.json')) : null;
  const stats = files.includes('alignment/stats.tsv') ? text('alignment/stats.tsv') : null;
  let runs: PlaybackRun[] = [];
  let crash: string | null = null;
  try {
    ({ runs, crash } = await importPairPlayback(s, files, opened.manifest, trap));
  } catch (e) {
    if (isFatal(e)) throw e;
    runs = [];
    // a tile worker failed outside a run's own setup: replace the pool now
    // and say so (the bundle still opens, without playback)
    if (e instanceof PoolBrokenError) {
      dropPool();
      crash = e.message;
    }
  }
  return {
    crash,
    manifest: opened.manifest,
    files,
    kind,
    alignments,
    newick: nwk ? text(nwk).trim() : null,
    identity: ident ? parseTsvMatrix(text(ident)) : null,
    summary,
    plots: files.filter((f) => f.startsWith('plots/') && f.endsWith('.svg')),
    runs,
    stats,
  };
}

function bundleFile(msg: { rel: string }): Uint8Array {
  if (!session?.bundle) throw new Error('invalid input: no bundle is open');
  return aw.bundle_file(session.bundle, msg.rel);
}

async function cancel() {
  const s = session;
  if (s) s.controller.abort();
  // Tiles in flight are dropped with the pool; a fresh one starts next run.
  dropPool();
  await endSession();
  status();
}

// ---------- dispatch ----------

const handlers: Record<string, (msg: any) => unknown> = {
  boot,
  parse,
  library_check: (m: { records: SeqRecord[]; tile: number }) => ({
    recommended: aw.library_recommended(m.records, m.tile),
    estimate: aw.library_memory_estimate(
      m.records.length,
      m.records.reduce((n, r) => n + r.seq.length, 0),
      m.tile,
    ),
  }),
  reference_gaps: (m: { matrix: string }) => aw.reference_gaps(m.matrix),
  run_pairwise: runPairwise,
  run_msa: runMsa,
  recompute,
  recompute_block: recomputeBlock,
  render_plot: renderPlot,
  prepare_bundle: prepareBundle,
  export_bundle: prepareBundle,
  bundle_bytes: bundleBytes,
  open_bundle: openBundle,
  bundle_file: bundleFile,
  cancel,
  // test hooks (web/tests): a trap here (`where: 'self'`), in a pool worker
  // now (`pool`) or in one when the next bundle import sets up playback
  // (`import`); a failure of the next bundle build
  debug_trap: async (m: { where: 'self' | 'pool' | 'import' }) => {
    if (m.where === 'import') {
      trapNextImport = true;
      return null;
    }
    if (m.where === 'pool') return (await ensurePool()).run({ type: 'debug_trap', id: 0 });
    throw new WebAssembly.RuntimeError('unreachable (debug_trap)');
  },
  debug_fail_bundle: () => {
    failNextBundle = true;
    return null;
  },
  cleanup: async () => {
    await endSession();
    if (storage === 'opfs') await sweepStale();
  },
  status: () => ({ workers: pool instanceof WorkerPool ? liveWorkers : 0, storage }),
};

function transferables(v: unknown): Transferable[] {
  if (v instanceof Uint8Array || v instanceof Int32Array || v instanceof Float32Array) return [v.buffer];
  // a packed playback block (recompute_block)
  if (v && typeof v === 'object' && (v as { h?: unknown }).h instanceof Int32Array) {
    const b = v as { h: Int32Array; e: Int32Array; f: Int32Array; computed?: Uint8Array };
    return [b.h.buffer, b.e.buffer, b.f.buffer, ...(b.computed ? [b.computed.buffer] : [])];
  }
  return [];
}

scope.onmessage = async (ev: MessageEvent) => {
  const msg = ev.data as { type: string; id: number };
  const h = handlers[msg.type];
  try {
    if (!h) throw new Error(`invalid input: unknown command '${msg.type}'`);
    const value = await h(msg);
    post({ type: 'result', id: msg.id, value }, transferables(value));
  } catch (e) {
    if (e instanceof DOMException && e.name === 'AbortError') {
      post({ type: 'error', id: msg.id, message: 'cancelled', cancelled: true });
      status();
      return;
    }
    if (e instanceof PoolBrokenError) {
      // a pool worker trapped or died during this command: replace the
      // pool, drop the run (and tell the page: its results of this session
      // are gone). Only then: any other error leaves the session as it is.
      dropPool();
      const had = session !== null;
      await endSession().catch(() => {});
      if (had) post({ type: 'reset', message: e instanceof Error ? e.message : errorMessage(e) });
      post({ type: 'error', id: msg.id, message: e instanceof Error ? e.message : errorMessage(e) });
    } else if (isFatal(e)) {
      // this worker's own module trapped: the page replaces this worker
      post({ type: 'error', id: msg.id, message: fatalMessage(e), fatal: true });
    } else {
      post({ type: 'error', id: msg.id, message: errorMessage(e) });
    }
  }
  status();
};
