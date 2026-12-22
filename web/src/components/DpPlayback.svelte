<script lang="ts">
  import { onDestroy, untrack } from 'svelte';
  import type { Orchestrator } from '../lib/client';
  import { formatCount } from '../lib/format';
  import { css, viridis, MISSING } from '../lib/palette';
  import type { PlaybackRun, TileCells } from '../lib/types';

  let {
    runs,
    orch,
    active = true,
    themeKey = 0,
    selected = $bindable(0),
  }: {
    runs: PlaybackRun[];
    orch: Orchestrator;
    active?: boolean;
    themeKey?: number;
    selected?: number;
  } = $props();

  // The recomputed-cell cache is bounded in cell units, whatever the tile
  // size: CACHE_CELLS, or the page's `?playback-cells=<n>` (tests). A block
  // costs its cells (H, E, F and a pixel: 16 bytes each) plus BLOCK_COST
  // units for its fixed part (objects, array headers, bitmap): about 5.7 KiB
  // a block measured in Chromium (web/README.md), which at tile size 1, 256
  // cells a block, is more than the cells themselves.
  const CACHE_CELLS = cacheCells();
  const BLOCK_COST = 320;
  const CELL_MODE = 3; // px per cell from which tiles are recomputed
  // Cell-level loading only while the cost of the visible blocks fits the
  // cache with room to spare: more would evict blocks still on screen, whose
  // redraw would load them again, forever.
  const MAX_VISIBLE_CELLS = Math.floor(CACHE_CELLS / 2);
  // Small tiles are fetched in square blocks of tiles about BLOCK cells
  // wide, one request (and one image) per block, so tile size 1 is not one
  // request per cell.
  const BLOCK = 16;
  const MAX_INFLIGHT = 4;
  const NUMBERS = 30; // px per cell from which values are printed
  const AXIS = 34; // px for the sequence axes

  let run = $derived(runs[Math.min(selected, runs.length - 1)]);
  let grid = $derived(run.grid);
  /** Tiles per block side. */
  let per = $derived(Math.max(1, Math.floor(BLOCK / grid.tile)));

  function cacheCells(): number {
    const v = typeof location === 'undefined' ? null : new URLSearchParams(location.search).get('playback-cells');
    const n = v === null ? NaN : Number(v);
    return Number.isFinite(n) && n >= 1 ? Math.floor(n) : 1 << 22;
  }

  // ---------- path ----------
  let path = $derived.by(() => {
    const p = run.path;
    if (!p) return null;
    const L = p.ops.length;
    const pi = new Int32Array(L + 1);
    const pj = new Int32Array(L + 1);
    pi[0] = p.start[0];
    pj[0] = p.start[1];
    for (let k = 0; k < L; k++) {
      const o = p.ops.charCodeAt(k);
      pi[k + 1] = pi[k] + (o === 76 ? 0 : 1); // L: gap in a
      pj[k + 1] = pj[k] + (o === 85 ? 0 : 1); // U: gap in b
    }
    return { pi, pj, L };
  });

  // ---------- tiles ----------
  const tileOf = (i: number, j: number) => ({
    ti: Math.min(grid.tiles_r - 1, Math.max(0, Math.floor((i - 1) / grid.tile))),
    tj: Math.min(grid.tiles_c - 1, Math.max(0, Math.floor((j - 1) / grid.tile))),
  });
  const tileRect = (ti: number, tj: number) => ({
    r0: ti * grid.tile + 1,
    r1: Math.min(grid.m, (ti + 1) * grid.tile) + 1,
    c0: tj * grid.tile + 1,
    c1: Math.min(grid.n, (tj + 1) * grid.tile) + 1,
  });
  const isComputed = (ti: number, tj: number) => !run.computed.length || run.computed[ti * grid.tiles_c + tj] === 1;

  let focus = $state<{ ti: number; tj: number }>({ ti: 0, tj: 0 });

  // ---------- timeline ----------
  let timeline = $derived.by(() => {
    const W = run.wavefronts;
    const df = focus.ti + focus.tj;
    const fr = tileRect(focus.ti, focus.tj);
    const fh = fr.r1 - fr.r0;
    const fw = fr.c1 - fr.c0;
    const K = isComputed(focus.ti, focus.tj) ? fh + fw - 1 : 0;
    const L = path ? path.L + 1 : 0;
    return { W, df, K, F: W + K, L, total: W + K + L, fh, fw, fr };
  });

  type Step =
    | { phase: 'forward'; d: number }
    | { phase: 'cells'; d: number; k: number }
    | { phase: 'traceback'; k: number }
    | { phase: 'none' };

  let step = $state(0);
  let playing = $state(false);
  let speed = $state(1);
  let follow = $state(true);
  const SPEEDS = [0.25, 0.5, 1, 2, 4, 8, 16];

  function info(t: number): Step {
    const tl = timeline;
    if (tl.total === 0) return { phase: 'none' };
    if (t <= tl.df) return { phase: 'forward', d: t };
    if (t <= tl.df + tl.K) return { phase: 'cells', d: tl.df, k: t - tl.df - 1 };
    if (t < tl.F) return { phase: 'forward', d: t - tl.K };
    return { phase: 'traceback', k: t - tl.F };
  }
  let cur = $derived(info(step));

  /** The cell the current step is about, 1-based DP coordinates. */
  let currentCell = $derived.by((): [number, number] => {
    const s = cur;
    if (s.phase === 'traceback' && path) {
      const idx = path.L - s.k;
      return [path.pi[idx], path.pj[idx]];
    }
    if (s.phase === 'cells') {
      const { fr, fw } = timeline;
      const a = Math.max(0, s.k - (fw - 1));
      return [fr.r0 + a, fr.c0 + (s.k - a)];
    }
    if (s.phase === 'forward') {
      const lo = Math.max(0, s.d - (grid.tiles_c - 1));
      for (let ti = lo; ti <= Math.min(s.d, grid.tiles_r - 1); ti++) {
        if (isComputed(ti, s.d - ti)) {
          const r = tileRect(ti, s.d - ti);
          return [r.r0, r.c0];
        }
      }
      const r = tileRect(lo, s.d - lo);
      return [r.r0, r.c0];
    }
    return [0, 0];
  });

  let phaseText = $derived.by(() => {
    const s = cur;
    const tl = timeline;
    if (s.phase === 'forward') return `Forward · wavefront ${s.d + 1} of ${tl.W}`;
    if (s.phase === 'cells') return `Forward · tile (${focus.ti}, ${focus.tj}) · cell diagonal ${s.k + 1} of ${tl.K}`;
    if (s.phase === 'traceback') return `Traceback · step ${s.k + 1} of ${tl.L}`;
    return 'No playback data';
  });

  // ---------- view ----------
  let host: HTMLDivElement | undefined = $state();
  let canvas: HTMLCanvasElement | undefined = $state();
  let W = $state(800);
  let H = $state(520);
  let view = $state({ scale: 1, ox: 0, oy: 0 });
  let hoverCell = $state<[number, number] | null>(null);

  /** Whether the view is the fitted one (no zoom, pan or go-to since): a
   * resize then fits again, otherwise it keeps the view's centre. */
  let fitted = true;

  function fit() {
    fitted = true;
    const mw = W - AXIS;
    const mh = H - AXIS;
    const s = Math.min(mw / Math.max(1, grid.n), mh / Math.max(1, grid.m));
    view = {
      scale: s,
      ox: -(mw / s - grid.n) / 2,
      oy: -(mh / s - grid.m) / 2,
    };
  }

  function zoomAt(f: number, px: number, py: number) {
    const s0 = view.scale;
    const maxS = 80;
    const minS = Math.min((W - AXIS) / grid.n, (H - AXIS) / grid.m) * 0.5;
    const s = Math.min(maxS, Math.max(minS, s0 * f));
    const cx = view.ox + (px - AXIS) / s0;
    const cy = view.oy + (py - AXIS) / s0;
    fitted = false;
    view = { scale: s, ox: cx - (px - AXIS) / s, oy: cy - (py - AXIS) / s };
  }

  /** Centre the view on cell (i, j) at `scale` px per cell. */
  function centerOn(i: number, j: number, scale = view.scale) {
    const mw = W - AXIS;
    const mh = H - AXIS;
    fitted = false;
    view = { scale, ox: j - 0.5 - mw / scale / 2, oy: i - 0.5 - mh / scale / 2 };
  }

  export function goToTile(ti: number, tj: number) {
    ti = Math.max(0, Math.min(grid.tiles_r - 1, ti));
    tj = Math.max(0, Math.min(grid.tiles_c - 1, tj));
    focus = { ti, tj };
    const r = tileRect(ti, tj);
    const s = Math.max(CELL_MODE + 1, Math.min((W - AXIS) / (r.c1 - r.c0), (H - AXIS) / (r.r1 - r.r0)));
    fitted = false;
    view = { scale: s, ox: r.c0 - 1, oy: r.r0 - 1 };
  }

  function cellLevel() {
    const [i, j] = currentCell;
    centerOn(Math.max(1, i), Math.max(1, j), Math.max(view.scale, 34));
  }

  // ---------- mosaic image ----------
  let mosaicImg = $derived.by(() => {
    const mo = run.mosaic;
    if (!mo || typeof document === 'undefined') return null;
    let lo = Infinity;
    let hi = -Infinity;
    for (const v of mo.values) {
      if (Number.isFinite(v)) {
        if (v < lo) lo = v;
        if (v > hi) hi = v;
      }
    }
    if (!Number.isFinite(lo)) {
      lo = 0;
      hi = 1;
    }
    if (hi === lo) hi = lo + 1;
    const R = Math.min(mo.m, 1400);
    const C = Math.min(mo.n, 1400);
    const binOf = (starts: number[], x: number) => {
      let a = 0;
      let b = starts.length - 1;
      while (a < b) {
        const mid = (a + b + 1) >> 1;
        if (starts[mid] <= x) a = mid;
        else b = mid - 1;
      }
      return a;
    };
    const rmap = new Int32Array(R);
    const cmap = new Int32Array(C);
    for (let y = 0; y < R; y++) rmap[y] = binOf(mo.row_start, Math.floor((y * mo.m) / R) + 1);
    for (let x = 0; x < C; x++) cmap[x] = binOf(mo.col_start, Math.floor((x * mo.n) / C) + 1);
    const c = document.createElement('canvas');
    c.width = C;
    c.height = R;
    const ctx = c.getContext('2d')!;
    const img = ctx.createImageData(C, R);
    const miss = [0xd9, 0xd9, 0xd9];
    for (let y = 0; y < R; y++)
      for (let x = 0; x < C; x++) {
        const v = mo.values[rmap[y] * mo.cols + cmap[x]];
        const col = Number.isFinite(v) ? viridis((v - lo) / (hi - lo)) : miss;
        const o = (y * C + x) * 4;
        img.data[o] = col[0];
        img.data[o + 1] = col[1];
        img.data[o + 2] = col[2];
        img.data[o + 3] = 255;
      }
    ctx.putImageData(img, 0, 0);
    return { canvas: c, lo, hi, R, C };
  });

  function binValue(i: number, j: number): number | null {
    const mo = run.mosaic;
    if (!mo || i < 1 || j < 1) return null;
    let r = 0;
    while (r + 1 < mo.rows && mo.row_start[r + 1] <= i) r++;
    let c = 0;
    while (c + 1 < mo.cols && mo.col_start[c + 1] <= j) c++;
    const v = mo.values[r * mo.cols + c];
    return Number.isFinite(v) ? v : null;
  }

  // ---------- recomputed blocks (LRU, bounded in cells) ----------
  /** One block's cells, packed over its rectangle (one set of arrays per
   * block, whatever the tile size: 12 bytes per cell plus the image's 4). */
  interface Loaded {
    r0: number;
    r1: number;
    c0: number;
    c1: number;
    h: Int32Array;
    e: Int32Array;
    f: Int32Array;
    /** Per tile of the block, row-major: 1 if computed (its cells are valid). */
    computed: Uint8Array;
    ti0: number;
    tj0: number;
    /** Tiles per row of the block. */
    bw: number;
    /** The block's cells as one image (transparent where not computed): a
     * bitmap, not a canvas, since a canvas and its context cost kilobytes
     * each, which at tile size 1 (256 cells a block) is most of the cache. */
    img: ImageBitmap;
    cells: number;
  }
  interface Packed {
    r0: number;
    r1: number;
    c0: number;
    c1: number;
    h: Int32Array;
    e: Int32Array;
    f: Int32Array;
    computed: Uint8Array;
  }
  /** Blocks by the key of their first tile, least recently drawn first. */
  let cache = new Map<string, Loaded>();
  let cachedCells = 0;
  /** The cache's cost: its cells plus BLOCK_COST per block. */
  let cachedCost = 0;
  let loading = new Set<string>();
  let tileErrors = $state<string | null>(null);
  let loadedKeys = $state('');
  let loadedCells = $state(0);
  let cacheRun = '';
  let recomputeRequests = 0;
  let tooManyTiles = $state(false);
  /** Whether the last frame was at cell level (tests). */
  let lastCellMode = false;
  let failed = new Set<string>(); // not retried until the run changes

  /** The block holding tile (ti, tj): its first tile and its tile range. */
  function blockOf(ti: number, tj: number) {
    const bi = Math.floor(ti / per) * per;
    const bj = Math.floor(tj / per) * per;
    return { key: `${bi}_${bj}`, ti0: bi, tj0: bj, ti1: Math.min(grid.tiles_r, bi + per), tj1: Math.min(grid.tiles_c, bj + per) };
  }
  type Block = ReturnType<typeof blockOf>;

  function blockRect(b: Block) {
    const a = tileRect(b.ti0, b.tj0);
    const z = tileRect(b.ti1 - 1, b.tj1 - 1);
    return { r0: a.r0, r1: z.r1, c0: a.c0, c1: z.c1 };
  }

  /** Per block (row-major over the block grid): whether any of its tiles
   * is computed. Built once per run, so drawing never scans a block's tiles. */
  let blockFlags = $derived.by(() => {
    const br = Math.ceil(grid.tiles_r / per);
    const bc = Math.ceil(grid.tiles_c / per);
    const out = new Uint8Array(br * bc);
    for (let ti = 0; ti < grid.tiles_r; ti++)
      for (let tj = 0; tj < grid.tiles_c; tj++) if (isComputed(ti, tj)) out[Math.floor(ti / per) * bc + Math.floor(tj / per)] = 1;
    return { bc, out };
  });

  function blockComputed(b: Block): boolean {
    return blockFlags.out[(b.ti0 / per) * blockFlags.bc + b.tj0 / per] === 1;
  }

  /** The loaded block holding cell (i, j), if that cell's tile is computed. */
  function blockAt(i: number, j: number): Loaded | undefined {
    const t = tileOf(i, j);
    const b = cache.get(blockOf(t.ti, t.tj).key);
    return b && b.computed[(t.ti - b.ti0) * b.bw + (t.tj - b.tj0)] ? b : undefined;
  }

  /** H of cell (i, j) in quarter units, if its block is loaded. */
  function hAt(i: number, j: number): number | undefined {
    const b = blockAt(i, j);
    return b ? b.h[(i - b.r0) * (b.c1 - b.c0) + (j - b.c0)] : undefined;
  }

  /** The recomputed cells of tile (ti, tj), copied out of its block (tests). */
  function cellsOf(ti: number, tj: number): TileCells | undefined {
    const r = tileRect(ti, tj);
    const b = blockAt(r.r0, r.c0);
    if (!b) return undefined;
    const w = r.c1 - r.c0;
    const W = b.c1 - b.c0;
    const pick = (a: Int32Array) => {
      const out = new Int32Array((r.r1 - r.r0) * w);
      for (let i = r.r0; i < r.r1; i++) out.set(a.subarray((i - b.r0) * W + (r.c0 - b.c0), (i - b.r0) * W + (r.c0 - b.c0) + w), (i - r.r0) * w);
      return out;
    };
    return { ...r, h: pick(b.h), e: pick(b.e), f: pick(b.f) };
  }

  function touch(key: string) {
    const v = cache.get(key);
    if (v) {
      cache.delete(key);
      cache.set(key, v);
    }
    return v;
  }

  function blockImage(p: Packed, b: Block): Promise<ImageBitmap> {
    const W = p.c1 - p.c0;
    const img = new ImageData(Math.max(1, W), Math.max(1, p.r1 - p.r0)); // transparent: the mosaic shows through
    const mi = mosaicImg;
    const lo = mi?.lo ?? 0;
    const hi = mi?.hi ?? 1;
    const bw = b.tj1 - b.tj0;
    for (let ti = b.ti0; ti < b.ti1; ti++)
      for (let tj = b.tj0; tj < b.tj1; tj++) {
        if (!p.computed[(ti - b.ti0) * bw + (tj - b.tj0)]) continue;
        const t = tileRect(ti, tj);
        for (let r = t.r0; r < t.r1; r++)
          for (let q = t.c0; q < t.c1; q++) {
            const at = (r - p.r0) * W + (q - p.c0);
            const col = viridis((p.h[at] / 4 - lo) / (hi - lo));
            img.data[at * 4] = col[0];
            img.data[at * 4 + 1] = col[1];
            img.data[at * 4 + 2] = col[2];
            img.data[at * 4 + 3] = 255;
          }
      }
    return createImageBitmap(img);
  }

  async function load(b: Block) {
    const key = b.key;
    const runId = run.run_id;
    if (cache.has(key) || loading.has(key) || failed.has(key) || !run.interactive || !blockComputed(b)) return;
    loading.add(key);
    recomputeRequests++;
    try {
      const got = await orch.call<Packed | null>('recompute_block', { run_id: runId, ti0: b.ti0, tj0: b.tj0, ti1: b.ti1, tj1: b.tj1 });
      if (run.run_id !== runId) return;
      if (!got) {
        failed.add(key); // nothing computed in it after all: don't ask again
        return;
      }
      const img = await blockImage(got, b);
      if (run.run_id !== runId) {
        img.close();
        return;
      }
      const cells = (got.r1 - got.r0) * (got.c1 - got.c0);
      cache.set(key, { ...got, ti0: b.ti0, tj0: b.tj0, bw: b.tj1 - b.tj0, img, cells });
      cachedCells += cells;
      cachedCost += cells + BLOCK_COST;
      // evict least recently drawn blocks down to the budget (the visible
      // ones fit in half of it, so they stay)
      while (cachedCost > CACHE_CELLS && cache.size > 1) {
        const [k, v] = cache.entries().next().value!;
        cache.delete(k);
        v.img.close();
        cachedCells -= v.cells;
        cachedCost -= v.cells + BLOCK_COST;
      }
      loadedKeys = [...cache.keys()].sort().join(' ');
      loadedCells = cachedCells;
      tileErrors = null;
      schedule();
    } catch (e) {
      failed.add(key);
      tileErrors = `Tile${per > 1 ? 's' : ''} (${b.ti0}, ${b.tj0})${per > 1 ? ` to (${b.ti1 - 1}, ${b.tj1 - 1})` : ''}: ${e instanceof Error ? e.message : String(e)}`;
    } finally {
      loading.delete(key);
    }
  }

  function visibleTiles() {
    const i0 = Math.max(1, Math.floor(view.oy) + 1);
    const j0 = Math.max(1, Math.floor(view.ox) + 1);
    const i1 = Math.min(grid.m, Math.ceil(view.oy + (H - AXIS) / view.scale));
    const j1 = Math.min(grid.n, Math.ceil(view.ox + (W - AXIS) / view.scale));
    if (i1 < i0 || j1 < j0) return { i0, i1, j0, j1, tiles: 0, blocks: [] as Block[], cells: 0, cost: 0 };
    const a = tileOf(i0, j0);
    const b = tileOf(i1, j1);
    // a count, not a list: at tile size 1 a view holds tens of thousands
    const tiles = (b.ti - a.ti + 1) * (b.tj - a.tj + 1);
    // the blocks those tiles are in, their cells and what loading them costs
    const blocks: Block[] = [];
    let cells = 0;
    const ba = blockOf(a.ti, a.tj);
    for (let bi = ba.ti0; bi <= b.ti; bi += per)
      for (let bj = ba.tj0; bj <= b.tj; bj += per) {
        const blk = blockOf(bi, bj);
        const r = blockRect(blk);
        blocks.push(blk);
        cells += (r.r1 - r.r0) * (r.c1 - r.c0);
      }
    return { i0, i1, j0, j1, tiles, blocks, cells, cost: cells + blocks.length * BLOCK_COST };
  }

  // ---------- drawing ----------
  let colors = { bg: '#fff', text: '#222', text3: '#777', grid: 'rgba(0,0,0,.1)', path: '#d55e00', hl: '#cc79a7', dim: 'rgba(255,255,255,.8)', surface: '#f0f2f5' };
  function readColors() {
    const cs = getComputedStyle(document.documentElement);
    const v = (n: string) => cs.getPropertyValue(n).trim();
    colors = {
      bg: v('--canvas-bg'),
      text: v('--text'),
      text3: v('--text-3'),
      grid: v('--grid-line'),
      path: v('--path'),
      hl: v('--highlight'),
      dim: v('--dim'),
      surface: v('--surface-2'),
    };
  }

  let raf = 0;
  function schedule() {
    if (raf) return;
    raf = requestAnimationFrame(() => {
      raf = 0;
      draw();
    });
  }

  function draw() {
    if (!canvas) return;
    const dpr = window.devicePixelRatio || 1;
    if (canvas.width !== Math.round(W * dpr) || canvas.height !== Math.round(H * dpr)) {
      canvas.width = Math.round(W * dpr);
      canvas.height = Math.round(H * dpr);
    }
    const ctx = canvas.getContext('2d')!;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = colors.bg;
    ctx.fillRect(0, 0, W, H);
    const s = view.scale;
    const X = (j: number) => AXIS + (j - 1 - view.ox) * s; // left edge of column j
    const Y = (i: number) => AXIS + (i - 1 - view.oy) * s; // top edge of row i
    const vis = visibleTiles();
    const cellMode = s >= CELL_MODE && run.interactive && vis.cost <= MAX_VISIBLE_CELLS;
    const over = s >= CELL_MODE && run.interactive && vis.cost > MAX_VISIBLE_CELLS;
    if (over !== tooManyTiles) tooManyTiles = over;
    lastCellMode = cellMode;

    ctx.save();
    ctx.beginPath();
    ctx.rect(AXIS, AXIS, W - AXIS, H - AXIS);
    ctx.clip();

    // mosaic, cropped to the visible part
    const mi = mosaicImg;
    if (mi) {
      const jA = Math.max(0, view.ox);
      const iA = Math.max(0, view.oy);
      const jB = Math.min(grid.n, view.ox + (W - AXIS) / s);
      const iB = Math.min(grid.m, view.oy + (H - AXIS) / s);
      if (jB > jA && iB > iA) {
        ctx.imageSmoothingEnabled = s < 1;
        const sx = (jA / grid.n) * mi.C;
        const sy = (iA / grid.m) * mi.R;
        const sw = Math.max(0.01, ((jB - jA) / grid.n) * mi.C);
        const sh = Math.max(0.01, ((iB - iA) / grid.m) * mi.R);
        ctx.drawImage(mi.canvas, sx, sy, sw, sh, X(jA + 1), Y(iA + 1), (jB - jA) * s, (iB - iA) * s);
      }
    } else {
      ctx.fillStyle = MISSING;
      ctx.fillRect(X(1), Y(1), grid.n * s, grid.m * s);
    }

    // recomputed tiles on top
    if (cellMode) {
      ctx.imageSmoothingEnabled = false;
      for (const b of vis.blocks) {
        const t = touch(b.key);
        if (!t) continue;
        ctx.drawImage(t.img, X(t.c0), Y(t.r0), (t.c1 - t.c0) * s, (t.r1 - t.r0) * s);
      }
    }

    // timeline state: dim what is not computed yet
    const st = cur;
    if (st.phase === 'forward' || st.phase === 'cells') {
      ctx.fillStyle = colors.dim;
      for (let ti = 0; ti < grid.tiles_r; ti++) {
        for (let tj = 0; tj < grid.tiles_c; tj++) {
          const d = ti + tj;
          const r = tileRect(ti, tj);
          if (st.phase === 'cells' && ti === focus.ti && tj === focus.tj) {
            // the focused tile fills by anti-diagonals
            const fw = r.c1 - r.c0;
            for (let a = 0; a < r.r1 - r.r0; a++) {
              const from = Math.max(0, st.k - a + 1);
              if (from < fw) ctx.fillRect(X(r.c0 + from), Y(r.r0 + a), (fw - from) * s, s);
            }
            continue;
          }
          if (d > st.d) ctx.fillRect(X(r.c0), Y(r.r0), (r.c1 - r.c0) * s, (r.r1 - r.r0) * s);
        }
      }
    }

    // grid lines at cell level, tile borders always
    if (s >= 12) {
      ctx.strokeStyle = colors.grid;
      ctx.lineWidth = 1;
      ctx.beginPath();
      for (let j = vis.j0; j <= vis.j1 + 1; j++) {
        ctx.moveTo(Math.round(X(j)) + 0.5, Y(vis.i0));
        ctx.lineTo(Math.round(X(j)) + 0.5, Y(vis.i1 + 1));
      }
      for (let i = vis.i0; i <= vis.i1 + 1; i++) {
        ctx.moveTo(X(vis.j0), Math.round(Y(i)) + 0.5);
        ctx.lineTo(X(vis.j1 + 1), Math.round(Y(i)) + 0.5);
      }
      ctx.stroke();
    }
    if (grid.tile * s >= 6) {
      ctx.strokeStyle = colors.grid;
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      for (let tj = 0; tj <= grid.tiles_c; tj++) {
        const x = X(Math.min(grid.n, tj * grid.tile) + 1);
        ctx.moveTo(x, Y(1));
        ctx.lineTo(x, Y(grid.m + 1));
      }
      for (let ti = 0; ti <= grid.tiles_r; ti++) {
        const y = Y(Math.min(grid.m, ti * grid.tile) + 1);
        ctx.moveTo(X(1), y);
        ctx.lineTo(X(grid.n + 1), y);
      }
      ctx.stroke();
    }

    // values
    if (cellMode && s >= NUMBERS) {
      ctx.font = `${Math.min(13, s / 3.2)}px ui-monospace, SFMono-Regular, Menlo, monospace`;
      ctx.textAlign = 'center';
      ctx.textBaseline = 'middle';
      // at least 30 px per cell: a few hundred cells at most
      for (let i = vis.i0; i <= vis.i1; i++)
        for (let j = vis.j0; j <= vis.j1; j++) {
          const q = hAt(i, j);
          if (q === undefined) continue;
          const v = q / 4;
          const t01 = mi ? (v - mi.lo) / (mi.hi - mi.lo) : 0.5;
          ctx.fillStyle = t01 > 0.6 ? '#1d2128' : '#ffffff';
          ctx.fillText(Number.isInteger(v) ? String(v) : v.toFixed(2), X(j) + s / 2, Y(i) + s / 2);
        }
    }

    // highlights of the current step
    ctx.strokeStyle = colors.hl;
    ctx.fillStyle = colors.hl;
    if (st.phase === 'forward') {
      ctx.lineWidth = 2.5;
      for (let ti = 0; ti < grid.tiles_r; ti++) {
        const tj = st.d - ti;
        if (tj < 0 || tj >= grid.tiles_c || !isComputed(ti, tj)) continue;
        const r = tileRect(ti, tj);
        ctx.strokeRect(X(r.c0), Y(r.r0), (r.c1 - r.c0) * s, (r.r1 - r.r0) * s);
      }
    } else if (st.phase === 'cells') {
      const r = tileRect(focus.ti, focus.tj);
      const fw = r.c1 - r.c0;
      ctx.globalAlpha = 0.85;
      for (let a = 0; a < r.r1 - r.r0; a++) {
        const b = st.k - a;
        if (b < 0 || b >= fw) continue;
        ctx.fillRect(X(r.c0 + b), Y(r.r0 + a), Math.max(1, s), Math.max(1, s));
      }
      ctx.globalAlpha = 1;
      ctx.lineWidth = 2;
      ctx.strokeRect(X(r.c0), Y(r.r0), fw * s, (r.r1 - r.r0) * s);
    }

    // path: whole at the end, growing back from the end cell during traceback
    if (path && st.phase === 'traceback') {
      const from = path.L - st.k;
      ctx.strokeStyle = colors.path;
      ctx.lineWidth = Math.max(1.5, Math.min(4, s / 6));
      ctx.lineJoin = 'round';
      ctx.beginPath();
      const stepK = s < 0.5 ? Math.max(1, Math.floor(0.5 / s)) : 1;
      for (let k = path.L; k >= from; k -= stepK) {
        const x = X(path.pj[k] + 0.5);
        const y = Y(path.pi[k] + 0.5);
        if (k === path.L) ctx.moveTo(x, y);
        else ctx.lineTo(x, y);
      }
      ctx.lineTo(X(path.pj[from] + 0.5), Y(path.pi[from] + 0.5));
      ctx.stroke();
      const [ci, cj] = currentCell;
      ctx.strokeStyle = colors.hl;
      ctx.lineWidth = 2.5;
      const rad = Math.max(5, s * 0.7);
      ctx.beginPath();
      ctx.arc(X(cj + 0.5), Y(ci + 0.5), rad, 0, Math.PI * 2);
      ctx.stroke();
    }

    if (hoverCell && s >= 6) {
      ctx.strokeStyle = colors.text;
      ctx.lineWidth = 1.5;
      ctx.strokeRect(X(hoverCell[1]), Y(hoverCell[0]), s, s);
    }
    ctx.restore();

    // axes: residues at cell level, positions otherwise
    ctx.fillStyle = colors.surface;
    ctx.fillRect(0, 0, W, AXIS);
    ctx.fillRect(0, 0, AXIS, H);
    ctx.fillStyle = colors.text3;
    ctx.textAlign = 'center';
    ctx.textBaseline = 'middle';
    const showRes = s >= 11;
    ctx.font = showRes ? `${Math.min(13, s * 0.7)}px ui-monospace, Menlo, monospace` : '10px system-ui, sans-serif';
    if (showRes && run.colSeq && run.rowSeq) {
      ctx.fillStyle = colors.text;
      for (let j = vis.j0; j <= vis.j1; j++) ctx.fillText(run.colSeq[j - 1] ?? '', X(j) + s / 2, AXIS / 2);
      for (let i = vis.i0; i <= vis.i1; i++) ctx.fillText(run.rowSeq[i - 1] ?? '', AXIS / 2, Y(i) + s / 2);
    } else {
      const span = (W - AXIS) / s;
      const p = Math.pow(10, Math.floor(Math.log10(Math.max(1, span / 5))));
      const tick = span / p > 25 ? p * 5 : span / p > 10 ? p * 2 : p;
      for (let j = Math.ceil(vis.j0 / tick) * tick; j <= vis.j1; j += tick) {
        ctx.fillText(formatCount(j), X(j) + s / 2, AXIS / 2);
      }
      ctx.save();
      ctx.translate(AXIS / 2, 0);
      ctx.rotate(-Math.PI / 2);
      for (let i = Math.ceil(vis.i0 / tick) * tick; i <= vis.i1; i += tick) ctx.fillText(formatCount(i), -(Y(i) + s / 2), 0);
      ctx.restore();
    }

    if (cellMode) loadVisible(vis);
  }

  /** Loads the visible blocks that are missing, nearest to the view centre first, a few at a time. */
  function loadVisible(vis: ReturnType<typeof visibleTiles>) {
    const ci = (vis.i0 + vis.i1) / 2;
    const cj = (vis.j0 + vis.j1) / 2;
    const want = vis.blocks
      .filter((b) => !cache.has(b.key) && !loading.has(b.key) && !failed.has(b.key) && blockComputed(b))
      .map((b) => {
        const r = blockRect(b);
        return { b, d: Math.hypot((r.r0 + r.r1) / 2 - ci, (r.c0 + r.c1) / 2 - cj) };
      })
      .sort((x, y) => x.d - y.d);
    for (const t of want) {
      if (loading.size >= MAX_INFLIGHT) break;
      load(t.b);
    }
  }

  // ---------- playback loop ----------
  let last = 0;
  let acc = 0;
  let loop = 0;
  function tick(ts: number) {
    loop = 0;
    if (!playing) return;
    const dt = last ? Math.min(0.1, (ts - last) / 1000) : 0;
    last = ts;
    const s = cur;
    const tl = timeline;
    const len = s.phase === 'traceback' ? tl.L : s.phase === 'cells' ? tl.K : tl.W;
    const rate = speed * Math.max(3, len / 12);
    acc += dt * rate;
    if (acc >= 1) {
      const n = Math.floor(acc);
      acc -= n;
      setStep(step + n);
      if (step >= tl.total - 1) playing = false;
    }
    if (playing) loop = requestAnimationFrame(tick);
  }
  function setStep(t: number) {
    step = Math.max(0, Math.min(timeline.total - 1, t));
  }
  function play() {
    if (playing) {
      playing = false;
      return;
    }
    if (step >= timeline.total - 1) step = 0;
    playing = true;
    last = 0;
    acc = 0;
    loop = requestAnimationFrame(tick);
  }
  onDestroy(() => {
    cancelAnimationFrame(loop);
    cancelAnimationFrame(raf);
    for (const v of cache.values()) v.img.close();
    cache = new Map();
  });

  // follow the current cell at cell level
  $effect(() => {
    void step;
    if (!follow) return;
    // only a step change moves the view; panning and zooming do not
    untrack(() => {
      if (view.scale < CELL_MODE) return;
      const [i, j] = currentCell;
      if (i < 1 || j < 1) return;
      const mw = (W - AXIS) / view.scale;
      const mh = (H - AXIS) / view.scale;
      if (j - 1 < view.ox || j > view.ox + mw || i - 1 < view.oy || i > view.oy + mh) centerOn(i, j);
    });
  });

  // ---------- run changes ----------
  $effect(() => {
    const r = run;
    if (cacheRun !== r.run_id) {
      cacheRun = r.run_id;
      for (const v of cache.values()) v.img.close();
      cache = new Map();
      cachedCells = 0;
      cachedCost = 0;
      loadedCells = 0;
      loading = new Set();
      failed = new Set();
      loadedKeys = '';
      tileErrors = null;
      playing = false;
      // focus: the tile holding the path's end (where the traceback starts)
      const end = r.path ? r.path.end : [r.grid.m, r.grid.n];
      focus = tileOf(Math.max(1, end[0]), Math.max(1, end[1]));
      fit();
      step = Math.max(0, timeline.total - 1);
    }
  });

  $effect(() => {
    void themeKey;
    readColors();
    // tile images depend on the colour range only, not the theme
    schedule();
  });

  $effect(() => {
    void view;
    void step;
    void W;
    void H;
    void hoverCell;
    void mosaicImg;
    void focus;
    schedule();
  });

  $effect(() => {
    if (!host) return;
    const ro = new ResizeObserver(() => {
      const w = host!.clientWidth;
      const h = Math.max(360, Math.min(680, Math.round(window.innerHeight * 0.62)));
      if (w !== W || h !== H) {
        // The first size can come after a go-to or zoom (WebKit delivers it
        // later than Chromium): fit only a view nobody has moved, and keep
        // the centre of one they have.
        const dx = (w - W) / 2 / view.scale;
        const dy = (h - H) / 2 / view.scale;
        W = w;
        H = h;
        if (fitted) fit();
        else view = { scale: view.scale, ox: view.ox - dx, oy: view.oy - dy };
      }
    });
    ro.observe(host);
    return () => ro.disconnect();
  });

  // ---------- pointer ----------
  let drag: { x: number; y: number; ox: number; oy: number; moved: boolean } | null = null;
  function cellAt(e: MouseEvent): [number, number] | null {
    const rect = canvas!.getBoundingClientRect();
    const x = e.clientX - rect.left;
    const y = e.clientY - rect.top;
    if (x < AXIS || y < AXIS) return null;
    const j = Math.floor(view.ox + (x - AXIS) / view.scale) + 1;
    const i = Math.floor(view.oy + (y - AXIS) / view.scale) + 1;
    if (i < 1 || j < 1 || i > grid.m || j > grid.n) return null;
    return [i, j];
  }
  function onWheel(e: WheelEvent) {
    e.preventDefault();
    const rect = canvas!.getBoundingClientRect();
    const f = Math.pow(1.0018, -e.deltaY * (e.deltaMode === 1 ? 30 : 1));
    zoomAt(f, e.clientX - rect.left, e.clientY - rect.top);
  }
  function onDown(e: PointerEvent) {
    drag = { x: e.clientX, y: e.clientY, ox: view.ox, oy: view.oy, moved: false };
    canvas!.setPointerCapture(e.pointerId);
  }
  function onMove(e: PointerEvent) {
    if (drag) {
      const dx = e.clientX - drag.x;
      const dy = e.clientY - drag.y;
      if (Math.abs(dx) + Math.abs(dy) > 3) drag.moved = true;
      if (drag.moved) fitted = false;
      if (drag.moved) view = { scale: view.scale, ox: drag.ox - dx / view.scale, oy: drag.oy - dy / view.scale };
    }
    hoverCell = cellAt(e);
  }
  function onUp(e: PointerEvent) {
    const d = drag;
    drag = null;
    if (d && !d.moved) {
      const c = cellAt(e);
      if (c) focus = tileOf(c[0], c[1]);
    }
  }

  let hoverText = $derived.by(() => {
    const c = hoverCell;
    void loadedKeys;
    if (!c) return '';
    const [i, j] = c;
    const t = tileOf(i, j);
    const q = hAt(i, j);
    let val: string;
    if (q !== undefined && view.scale >= CELL_MODE) {
      val = `H = ${q / 4}`;
    } else {
      const b = binValue(i, j);
      val = b === null ? 'not computed' : `≈ ${b.toFixed(1)} (tile summary)`;
    }
    const res = run.rowSeq && run.colSeq ? ` · ${run.rowSeq[i - 1]} / ${run.colSeq[j - 1]}` : '';
    return `cell (${i}, ${j})${res} · tile (${t.ti}, ${t.tj}) · ${val}`;
  });

  // ---------- keyboard ----------
  function onKey(e: KeyboardEvent) {
    if (!active) return;
    const t = e.target as HTMLElement | null;
    if (t && (t.tagName === 'INPUT' || t.tagName === 'SELECT' || t.tagName === 'TEXTAREA' || t.isContentEditable)) return;
    if (e.ctrlKey || e.metaKey || e.altKey) return;
    const n = e.shiftKey ? 10 : 1;
    switch (e.key) {
      case ' ':
        // Space on a focused button or link presses it; only play elsewhere
        if (t && t.closest('button, a, [role="button"], summary, [tabindex]:not([tabindex="-1"])')) return;
        e.preventDefault();
        play();
        break;
      case 'ArrowRight':
        e.preventDefault();
        playing = false;
        setStep(step + n);
        break;
      case 'ArrowLeft':
        e.preventDefault();
        playing = false;
        setStep(step - n);
        break;
      case 'Home':
        e.preventDefault();
        setStep(0);
        break;
      case 'End':
        e.preventDefault();
        setStep(timeline.total - 1);
        break;
      case '+':
      case '=':
        speed = SPEEDS[Math.min(SPEEDS.length - 1, SPEEDS.indexOf(speed) + 1)];
        break;
      case '-':
      case '_':
        speed = SPEEDS[Math.max(0, SPEEDS.indexOf(speed) - 1)];
        break;
      case 'z':
      case 'Z':
        zoomAt(1.5, (W + AXIS) / 2, (H + AXIS) / 2);
        break;
      case 'x':
      case 'X':
        zoomAt(1 / 1.5, (W + AXIS) / 2, (H + AXIS) / 2);
        break;
      case 'f':
      case 'F':
        fit();
        break;
      case 'c':
      case 'C':
        cellLevel();
        break;
      case '[':
        if (selected > 0) selected--;
        break;
      case ']':
        if (selected < runs.length - 1) selected++;
        break;
    }
  }

  let goto = $state('');
  let gotoError = $state('');
  function doGoto() {
    gotoError = '';
    const m = /^\s*(tile\s*)?(\d+)\s*[, ]\s*(\d+)\s*$/i.exec(goto);
    if (!m) {
      gotoError = 'Type "row, column" or "tile ti, tj".';
      return;
    }
    const a = Number(m[2]);
    const b = Number(m[3]);
    if (m[1]) goToTile(a, b);
    else {
      const i = Math.max(1, Math.min(grid.m, a));
      const j = Math.max(1, Math.min(grid.n, b));
      focus = tileOf(i, j);
      centerOn(i, j, Math.max(view.scale, 34));
    }
  }

  // Test and debugging hook: the recomputed cells the view holds.
  if (typeof window !== 'undefined') {
    (window as any).__awPlayback = {
      tile: (ti: number, tj: number) => {
        const t = cellsOf(ti, tj);
        return t ? { ...t, h: Array.from(t.h), e: Array.from(t.e), f: Array.from(t.f) } : null;
      },
      /** Client coordinates of the centre of cell (i, j) as drawn now. */
      cellCenter: (i: number, j: number) => {
        const r = canvas!.getBoundingClientRect();
        return {
          x: r.left + AXIS + (j - 1 - view.ox) * view.scale + view.scale / 2,
          y: r.top + AXIS + (i - 1 - view.oy) * view.scale + view.scale / 2,
        };
      },
      state: () => {
        const vis = visibleTiles();
        return {
          recomputeRequests,
          visibleTiles: vis.tiles,
          visibleBlocks: vis.blocks.length,
          visibleCells: vis.cells,
          visibleCost: vis.cost,
          maxVisibleCost: MAX_VISIBLE_CELLS,
          cacheCells: CACHE_CELLS,
          blockCost: BLOCK_COST,
          loadedCells: cachedCells,
          loadedCost: cachedCost,
          loadedBlocks: cache.size,
          tooMany: tooManyTiles,
          cellMode: lastCellMode,
          step,
          total: timeline.total,
          phase: cur.phase,
          cell: currentCell,
          scale: view.scale,
          width: W,
          height: H,
          run: run.run_id,
        };
      },
    };
  }
</script>

<svelte:window onkeydown={onKey} />

<div class="pb" data-testid="dp-playback">
  <div class="toolbar">
    {#if runs.length > 1}
      <label class="sel">
        <span class="sr-only">DP run</span>
        <select bind:value={selected} data-testid="playback-step-select" aria-label="Merge step">
          {#each runs as r, k}<option value={k}>{r.label}</option>{/each}
        </select>
      </label>
    {:else}
      <span class="title">{run.label}</span>
    {/if}
    <span class="pill">{formatCount(grid.m)} × {formatCount(grid.n)} · {grid.tiles_r * grid.tiles_c} tile{grid.tiles_r * grid.tiles_c === 1 ? '' : 's'} of {grid.tile}</span>
    <span class="grow"></span>
    <form
      class="goto"
      onsubmit={(e) => {
        e.preventDefault();
        doGoto();
      }}
    >
      <input bind:value={goto} placeholder="row, col · tile i, j" aria-label="Go to a cell or tile" data-testid="playback-goto" />
      <button type="submit">Go</button>
    </form>
    <button class="icon" title="Zoom out (X)" aria-label="Zoom out" onclick={() => zoomAt(1 / 1.5, (W + AXIS) / 2, (H + AXIS) / 2)}>−</button>
    <button class="icon" title="Zoom in (Z)" aria-label="Zoom in" onclick={() => zoomAt(1.5, (W + AXIS) / 2, (H + AXIS) / 2)}>+</button>
    <button title="Fit (F)" onclick={fit}>Fit</button>
    <button title="Cell level at the current cell (C)" onclick={cellLevel} data-testid="playback-cells">Cells</button>
  </div>

  <div class="stage" bind:this={host} style:height="{H}px">
    <canvas
      bind:this={canvas}
      style:width="{W}px"
      style:height="{H}px"
      onwheel={onWheel}
      onpointerdown={onDown}
      onpointermove={onMove}
      onpointerup={onUp}
      onpointerleave={() => (hoverCell = null)}
      ondblclick={(e) => {
        const c = cellAt(e);
        if (c) {
          const t = tileOf(c[0], c[1]);
          goToTile(t.ti, t.tj);
        }
      }}
      aria-label="DP matrix of {run.label}: {phaseText}"
      data-testid="playback-canvas"
      data-loaded-tiles={loadedKeys}
      data-loaded-cells={loadedCells}
      data-scale={view.scale.toFixed(3)}
    ></canvas>
    {#if hoverText}<div class="tip mono" data-testid="playback-hover">{hoverText}</div>{/if}
    {#if !run.interactive}
      <div class="note">Cell values are not available for this run (no stored tiles).</div>
    {/if}
  </div>

  <div class="controls">
    <button class="icon" title="First step (Home)" aria-label="First step" onclick={() => setStep(0)} data-testid="playback-first">⏮</button>
    <button class="icon" title="Step back (←)" aria-label="Step back" onclick={() => { playing = false; setStep(step - 1); }} data-testid="playback-prev">◀</button>
    <button class="primary play" title="Play / pause (Space)" onclick={play} data-testid="playback-play">{playing ? '❚❚ Pause' : '▶ Play'}</button>
    <button class="icon" title="Step forward (→)" aria-label="Step forward" onclick={() => { playing = false; setStep(step + 1); }} data-testid="playback-next">▶</button>
    <button class="icon" title="Last step (End)" aria-label="Last step" onclick={() => setStep(timeline.total - 1)}>⏭</button>
    <input
      class="scrub"
      type="range"
      min="0"
      max={Math.max(0, timeline.total - 1)}
      bind:value={step}
      aria-label="Timeline"
      data-testid="playback-scrub"
    />
    <label class="speed">
      <span class="muted small">Speed</span>
      <select bind:value={speed} aria-label="Speed">
        {#each SPEEDS as s}<option value={s}>{s}×</option>{/each}
      </select>
    </label>
    <label class="check small"><input type="checkbox" bind:checked={follow} /> Follow</label>
  </div>

  <div class="readout">
    <span class="phase {cur.phase}">{cur.phase === 'traceback' ? 'Traceback' : cur.phase === 'none' ? '—' : 'Forward'}</span>
    <span data-testid="playback-readout" data-cell="{currentCell[0]},{currentCell[1]}" data-phase={cur.phase} data-step={step}>
      {phaseText} · cell ({currentCell[0]}, {currentCell[1]})
    </span>
    <span class="grow"></span>
    {#if mosaicImg}
      <span class="bar">
        <span class="muted small">{mosaicImg.lo.toFixed(0)}</span>
        <span class="ramp" style:background="linear-gradient(90deg, {[0, 0.25, 0.5, 0.75, 1].map((t) => css(viridis(t))).join(',')})"></span>
        <span class="muted small">{mosaicImg.hi.toFixed(0)}</span>
      </span>
    {/if}
  </div>
  {#if tileErrors}<p class="err small">{tileErrors}</p>{/if}
  {#if tooManyTiles}<p class="muted small" data-testid="playback-too-many">Too many cells in view (the limit is about {formatCount(MAX_VISIBLE_CELLS)}): zoom in further for cell values.</p>{/if}
  <p class="muted small hint">
    Scroll to zoom, drag to pan, click a tile to focus its cell-diagonal playback, double-click to open it at cell level. Press <kbd>?</kbd> for all shortcuts.
  </p>
</div>

<style>
  .pb {
    display: flex;
    flex-direction: column;
    gap: 0.55rem;
  }
  .toolbar,
  .controls,
  .readout {
    display: flex;
    align-items: center;
    gap: 0.45rem;
    flex-wrap: wrap;
  }
  .grow {
    flex: 1;
  }
  .title {
    font-weight: 600;
    font-size: 0.9rem;
  }
  .sel select {
    max-width: 30rem;
  }
  .goto {
    display: inline-flex;
    gap: 0.3rem;
  }
  .goto input {
    width: 11rem;
  }
  .stage {
    position: relative;
    border: 1px solid var(--border);
    border-radius: var(--radius-sm);
    overflow: hidden;
    background: var(--canvas-bg);
  }
  canvas {
    display: block;
    cursor: crosshair;
    touch-action: none;
  }
  .tip {
    position: absolute;
    right: 8px;
    bottom: 8px;
    padding: 0.25rem 0.5rem;
    border-radius: 4px;
    background: var(--surface);
    border: 1px solid var(--border);
    font-size: 0.78rem;
    pointer-events: none;
    box-shadow: var(--shadow);
  }
  .note {
    position: absolute;
    left: 50%;
    top: 12px;
    transform: translateX(-50%);
    background: var(--warn-bg);
    color: var(--warn-text);
    border: 1px solid var(--warn-border);
    padding: 0.2rem 0.6rem;
    border-radius: 4px;
    font-size: 0.8rem;
  }
  .play {
    min-width: 6.5rem;
  }
  .scrub {
    flex: 1;
    min-width: 10rem;
    accent-color: var(--accent);
  }
  .speed,
  .check {
    display: inline-flex;
    align-items: center;
    gap: 0.3rem;
  }
  .readout {
    font-size: 0.85rem;
  }
  .phase {
    font-size: 0.72rem;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.04em;
    padding: 0.1em 0.5em;
    border-radius: 4px;
    background: var(--accent-soft);
    color: var(--accent);
  }
  .phase.traceback {
    background: var(--err-bg);
    color: var(--err-text);
  }
  .bar {
    display: inline-flex;
    align-items: center;
    gap: 0.35rem;
  }
  .ramp {
    display: inline-block;
    width: 110px;
    height: 10px;
    border-radius: 2px;
  }
  .err {
    color: var(--err-text);
    margin: 0;
  }
  .hint {
    margin: 0;
  }
</style>
