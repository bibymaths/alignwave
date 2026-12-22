# alignwave web app

The browser app: Svelte 5 + TypeScript, built by Vite into **one
self-contained `dist/index.html`** (the wasm module, the workers, the styles
and the code are all inlined). It makes no network requests and never
uploads a sequence. `alignwave serve` embeds this page and serves it with the
cross-origin isolation headers the worker pool and OPFS need.

## Build and run

From the repository root:

```sh
# 1. The wasm module (needs the wasm32 target and wasm-bindgen-cli at the
#    Cargo.lock version; wasm-opt is optional). Writes web/src/wasm/.
rustup target add wasm32-unknown-unknown
scripts/build-wasm.sh

# 2. The page: web/dist/index.html (plus coi-serviceworker.js for static hosts)
npm --prefix web ci
npm --prefix web run build

# 3. The CLI with the page embedded (a relative ALIGNWAVE_WEB_DIST is taken
#    from the repository root; without a build the CLI embeds a stub page)
ALIGNWAVE_WEB_DIST=web/dist cargo build --release -p alignwave-cli

# 4. Run it: opens http://127.0.0.1:<port>/ in your browser
target/release/alignwave serve
target/release/alignwave view result.awb     # open a bundle
```

Opening `web/dist/index.html` directly (`file://`) also works, in **limited
mode**: one worker, tiles kept in memory, and a banner pointing at
`alignwave serve` for large runs.

## Using the app

1. Drop FASTA files (plain or gzipped) on the drop zone, or try one of the
   examples. Two sequences give a pairwise alignment, three or more an MSA.
   A `.awb` bundle (from the CLI or the app) opens as a result.
2. Check the detected sequences (and any input changes, which are recorded
   in the bundle's manifest), choose the options (advanced ones are folded
   away), and press **Run** (`Ctrl`+`Enter`). Progress is shown per stage;
   **Cancel** (`Esc`) stops every worker.
3. Results: the coloured alignment, DP playback, guide tree, identity
   heatmap, every plot of the bundle, and its text files (CLUSTAL,
   Stockholm, FASTA, stats). **Download bundle (.awb)** writes the CLI's
   bundle layout; single files can be downloaded too.

Press `?` in the app for the keyboard shortcuts. The theme follows the
system setting; `T` or the header button switches it.

## Development

```sh
cd web
npm run dev          # Vite dev server (needs src/wasm from step 1)
npm run check        # svelte-check + tsc
npm run build
npm run test:e2e     # Playwright; needs steps 1-3 (and, for the 20 kb test,
                     # cargo builds the native tile_cells example)
ALIGNWAVE_E2E_PREVIEW=1 npm run test:e2e   # against `vite preview` with the
                     # same headers, without rebuilding the CLI
```

Playwright runs Chromium and Firefox; WebKit too with `ALIGNWAVE_E2E_WEBKIT=1`
once it and its system libraries are installed (`npx playwright install
--with-deps webkit`; CI's `e2e` job installs all three browsers). The CLI
binary is `ALIGNWAVE_BIN`, default `target/release/alignwave`; the port is `ALIGNWAVE_TEST_PORT`, default 18790.

## Known limitations

- **Very wide alignments.** The alignment view scrolls a box as wide as the
  alignment (11 px per column), and browsers cap an element's size (Firefox
  at about 17.9 million pixels, Chromium at about 33.5 million), so past
  about **1.6 million columns** in Firefox (3 million in Chromium) the last
  columns cannot be scrolled to. The bundle's files hold the whole alignment.
- **Bundles of large runs** are built on request (above 64 MiB of DP tiles),
  since building one holds the tiles and the zip in memory more than once.
- **Limited mode** (`file://`) keeps all tiles in memory with one worker.
- **DP playback at cell level** keeps a cache of 4,194,304 cell units and
  loads cells only while the view's blocks cost at most half of that;
  zoomed out further it shows the tile summaries and says so. Small tiles
  are fetched in blocks about 16 cells wide (tile size 1: 256 tiles per
  request), each block packed into one set of H/E/F arrays and one bitmap.
  A block costs its cells plus 320 units for its fixed part. Measured with
  the cache full in headless Chromium 159 (Playwright 1.65.2) on an AMD
  EPYC 7451, as the JS heap plus array buffers plus Blink's heap (CDP
  `Runtime.getHeapUsage` after a forced GC, against the same page before
  playback):
  - default tile size 256, 2100 × 2100 cells: 4,146,688 cells in 70 blocks,
    48.3 MiB (12.2 bytes per cell);
  - tile size 1, 400 × 400 cells, with the cache cut to 131,072 units
    (`?playback-cells=131072`): 56,592 cells in 225 blocks, 1.87 MiB, that
    is 15.2 bytes per unit, of which about 5.7 KiB per block is the fixed
    part. At the default budget that would be about 61 MiB for about 1.86
    million cells: extrapolated from the 131,072-unit run, not measured (a
    tile-size-1 run big enough to fill the default budget takes hours in
    the browser).

  The bitmaps add 4 bytes per cell outside these heaps, computed from their
  size, not measured. A full cache at the default budget is then:
  - tile size 256: 48.3 MiB measured plus about 16 MiB of bitmaps
    (computed), about 64 MiB;
  - tile size 1: about 61 MiB (extrapolated) plus about 7 MiB of bitmaps
    (computed), about 68 MiB.

The about panel (ⓘ in the header) shows the version, the kernel and an
Environment line (cross-origin isolated, OPFS, worker count, SIMD), which
every bundle the app writes also records in `manifest.json`.

## Layout

| Path | What |
|---|---|
| `src/main.ts`, `src/App.svelte`, `src/theme.css` | entry, app shell, light and dark themes |
| `src/workers/orchestrator.worker.ts` | owns the job: plans, drives the pool, OPFS, traceback, bundles |
| `src/workers/tile.worker.ts` | pool worker: `compute_tile` / `recompute_tile` |
| `src/lib/pool.ts`, `scheduler.ts` | worker pool; wavefront scheduler (cancellable) |
| `src/lib/opfs.ts`, `memstore.ts` | tile stores (OPFS; in memory for limited mode) |
| `src/lib/isolation.ts` | capabilities and limited mode; the service-worker shim loader |
| `src/lib/client.ts` | the UI's handle on the orchestrator (cancel, respawn) |
| `src/lib/palette.json` | the plot palette, kept equal to core's by `crates/alignwave-core/tests/web_palette.rs` |
| `src/components/` | drop zone, sequence list, options, run panel, alignment view, tree, identity heatmap, DP playback, plots, export |
| `public/coi-serviceworker.js` | vendored COOP/COEP shim (MIT) for static hosts such as GitHub Pages |
| `tests/` | Playwright end-to-end tests |

The message protocol between the page, the orchestrator and the pool is in
`docs/worker-protocol.md`.
