# Worker protocol

How the browser app (Task 19) drives alignwave's tiled DP from Web Workers
through the `alignwave-wasm` bindings. The spec (§9) requires that the UI
thread never runs a DP and that nothing leaves the machine; everything here
runs in workers, and the module makes no network requests.

## Build and test

- `scripts/build-wasm.sh [OUT_DIR]` builds `alignwave-wasm` in release for
  `wasm32-unknown-unknown` with `-C target-feature=+simd128`, then runs
  `wasm-bindgen --target web --out-dir web/src/wasm` (the default `OUT_DIR`).
  It needs wasm-bindgen-cli at the `Cargo.lock` version of wasm-bindgen
  (the script checks). wasm-pack is not used. wasm-opt (binaryen) is
  optional but recommended: when it is on `PATH` the module is also
  optimised with `-O3`, otherwise the script warns. It prints the module's
  size raw and gzipped; CI's wasm job installs binaryen and reports the size
  in the job summary.
- The workspace `[profile.release]` is `lto = "fat"`, `codegen-units = 1`,
  `strip = true`. The wasm build overrides `strip` to `debuginfo`
  (`CARGO_PROFILE_RELEASE_STRIP`): a full strip drops the `target_features`
  section that wasm-bindgen reads to see simd128. wasm-bindgen removes the
  name and producers sections instead.
- Tests: `CARGO_TARGET_WASM32_UNKNOWN_UNKNOWN_RUNNER=wasm-bindgen-test-runner
  RUSTFLAGS="-C target-feature=+simd128" cargo test -p alignwave-wasm
  --target wasm32-unknown-unknown` runs `crates/alignwave-wasm/tests/web.rs`
  in Node (CI's wasm job does this; it stands in for `wasm-pack test
  --node`). Headless Chrome is covered by Task 19's Playwright tests, not by
  wasm-bindgen-test. The native test `tests/fixtures.rs` (run by
  `cargo test --workspace`) regenerates the JSON fixtures the wasm test
  replays and fails if the committed copies are stale.

## Roles

- **UI thread**: drop zone, options, progress, results. Sends commands to the
  orchestrator and renders what comes back. Never calls a DP export.
- **Orchestrator** (one dedicated worker): owns the job, schedules the
  wavefronts, writes tile boundaries to OPFS, runs the traceback, the MSA's
  whole-job steps (gap search, distances, tree, refinement) and the bundle.
- **Pool workers** (`navigator.hardwareConcurrency - 1` or so): each has its
  own instance of the module and runs `compute_tile` / `recompute_tile`.

Every worker instance has its own handle registry: a handle from one worker
means nothing in another. The orchestrator sends a job's **spec**
(`job_spec(job)`, plain data) to the pool; each pool worker calls
`job_from_spec(spec)` once and keeps the handle it gets for that job.

Degraded mode (`file://`, no cross-origin isolation, no OPFS): one worker
does everything, and tiles are kept in memory (a `Map` of `compute_tile`
results) with the size warning of spec §9. This is the **memstore path**:
the synchronous `traceback(job, fetch_tile)` and `render_plot("dp_heatmap",
{job, fetch_tile})` read the `Map` from the callback. With OPFS, whose reads
are promises, the orchestrator uses the **async path**:
`traceback_begin` / `traceback_step` and `mosaic_begin` / `mosaic_add`
(below), which ask for the tiles they need and are fed between awaits. Both
paths give the same path and the same heatmap.

## Messages

Every message is a structured-clone object with a `type` and the request
`id` it answers. Typed arrays are transferred (`postMessage(msg, [buf...])`)
where the sender does not need them again.

| type | direction | payload |
|---|---|---|
| `boot` | orchestrator → pool | `{id, module}`: the compiled `WebAssembly.Module` (compiled once by the page from the inlined bytes and passed down); the worker instantiates it and answers `result`. |
| `init` | orchestrator → pool | `{id, spec}`: the job spec from `job_spec`. The worker calls `job_from_spec(spec)` and answers `result` with `{job}` (its local handle). |
| `compute_tile` | orchestrator → pool | `{id, job_id, ti, tj, top, left, diag}`: boundaries as `Int32Array` or `null`, exactly as `tile_deps` says. The worker calls `compute_tile(handle, ti, tj, top, left, diag)`. |
| `recompute_tile` | orchestrator → pool | `{id, job_id, ti, tj, top, left, diag}`: for DP playback; `recompute_tile(...)`. |
| `recompute_tiles` | orchestrator → pool | `{id, job_id, tiles: [{ti, tj, top, left, diag}, ...]}`: several tiles of one job in one message (playback of small tiles); answers the array of `recompute_tile` values, in order. |
| `result` | pool → orchestrator, orchestrator → UI | `{id, value}`: the call's return value (`{bottom, right, best, lod}` for `compute_tile`, `{r0, r1, c0, c1, h, e, f}` for `recompute_tile`). |
| `error` | any → requester | `{id, message}`: the thrown `Error`'s message, the core error text (`invalid input: ...`, `store error: ...`, `unsupported: ...`). The job is left as it was; the orchestrator cancels the run. |
| `progress` | orchestrator → UI | `{job_id, event}`: one progress event, `{type: "stage_start", id, label, total}`, `{type: "advance", id, n}` or `{type: "stage_end", id}`. The tile schedule reports stage `dp.forward` (one advance per wavefront), as the native engine does; whole-job calls forward the module's own events through their `on_progress` callback. |

### UI ↔ orchestrator

The page (`web/src/lib/client.ts`) talks to the orchestrator
(`web/src/workers/orchestrator.worker.ts`) with the same envelope: a
command `{type, id, ...payload}`, answered by `result` `{id, value}` or
`error` `{id, message}`. A command that failed because the run was
cancelled answers `{type: "error", id, message: "cancelled", cancelled:
true}`. Unprompted messages: `progress` (above) and `status`
`{workers, active}` (live pool workers, run in progress) after every
command and whenever the pool changes.

| command | payload | value |
|---|---|---|
| `boot` | `{module}`: the compiled `WebAssembly.Module`, `limited` | `{version, kernel, poolSize, storage: "opfs" \| "memory", libraryMaxBytes, environment: {cross_origin_isolated, opfs, workers, simd}}` (the about panel's Environment line; `opfs`: tiles in OPFS, `workers`: `poolSize`, `simd`: the kernel is `simd128`) |
| `parse` | `{files: [{name, bytes}]}` | `parse_inputs`'s `{records, warnings}`; a parse failure is an `error` with core's text |
| `library_check` | `{records, tile}` | `{recommended, estimate}` (`library_recommended`, `library_memory_estimate`: the expected-case model times 2, capped by the worst-case bound `library_memory_worst_case`; see the MSA flow) |
| `reference_gaps` | `{matrix}` | `reference_gaps(matrix)` |
| `run_pairwise` | `{inputs, input_warnings, a, b, opts}` | the pairwise result plus its playback run (mosaic, path, wavefront order) |
| `run_msa` | `{inputs, input_warnings, records, opts}` | the MSA result plus one playback run per merge step of the chosen builder |
| `recompute` | `{run_id, ti, tj}` | `{r0, r1, c0, c1, h, e, f}`: the tile's cells for DP playback (boundaries read from the store, `recompute_tile` on the pool) |
| `recompute_block` | `{run_id, ti0, tj0, ti1, tj1}` | `null` if no tile of `[ti0, ti1) × [tj0, tj1)` (at most 4096 tiles) is computed, else `{r0, r1, c0, c1, h, e, f, computed}`: the block's cells packed over its rectangle (row-major `Int32Array`s, transferred; cells of uncomputed tiles are 0) and `computed`, a `Uint8Array` with 1 per computed tile of the block, row-major. One set of arrays per block, not per tile. Each boundary is read from the store once and the tiles are split over the pool (`recompute_tiles`). Playback fetches small tiles this way, in blocks about 16 cells wide (tile size 1: 16 × 16 tiles per request) |
| `render_plot` | `{kind, data}` | SVG text |
| `prepare_bundle` (alias `export_bundle`) | `{viewer, created_utc, command, png, no_inputs, bundle_name, timings_ms}` | `{name, size, files}`: builds the `.awb` of the last run (`build_bundle`, with its stored tiles and the boot `environment`; `simd` comes from the run's kernel), keeps the bytes and opens it for the gallery. If it fails, the page offers "Build bundle" again (as for a bundle above the automatic limit) |
| `bundle_bytes` | none | the built bundle's bytes, transferred, and then forgotten by the orchestrator (`null` once handed off; the page calls `prepare_bundle` again for another copy; an import's bytes stay with the page) |
| `open_bundle` | `{name, bytes}` | the imported result (alignment, tree, identity, stats, plots, files, `crash`); a pairwise bundle with `dp/` tiles gets its playback back. `crash` is `null`, or the message of a tile worker that trapped while playback was set up: the pool was replaced there and then, the bundle opened without the remaining playback, and the page shows the message (see recovery) |
| `bundle_file` | `{path}` | one file of the current bundle, as bytes |
| `cancel` | none | aborts the run: no more `compute_tile`, the pool is terminated, the job freed, its tile directory removed |
| `cleanup` | none | ends the session and removes stale tile directories (below) |
| `status` | none | `{workers, storage}` |
| `debug_trap` | `{where: "self" \| "pool" \| "import"}` | test hook: raises a `WebAssembly.RuntimeError` in the orchestrator, in a pool worker now, or in a pool worker when the next `open_bundle` sets up playback (see recovery below) |
| `debug_fail_bundle` | none | test hook: the next `prepare_bundle` fails once |

If the orchestrator has not acknowledged `cancel` within 600 ms the page
terminates it (which ends its nested pool workers too), starts a new one,
boots it and sends `cleanup`, so no worker outlives a cancel.

`run_pairwise` and `run_msa` values carry `tile_bytes`, the bytes of the
run's stored tiles. The page builds the bundle automatically only up to
`AUTO_BUNDLE_MAX_BYTES` (64 MiB, `web/src/lib/bundle.ts`); above it, it
offers "Build bundle". Building holds the tiles twice (a JS `Map` and its
copy in the module, whose memory never shrinks), plus the zip twice (the
module's output and `open_bundle`'s copy); the `Map` is dropped when
`build_bundle` returns and the zip's JS copy when it is handed to the page.

**Recovery.** A `WebAssembly.RuntimeError` (out of memory, a trap) may leave
a module instance inconsistent, so its worker is replaced. In a pool
worker: it answers `error` with `fatal: true`; the pool fails every pending
call, the run ends with that error, the orchestrator ends the session and
posts `{type: "reset", message}` (the page drops the session's results),
and it starts a fresh pool for the next run. `reset` is posted only for a
`PoolBrokenError` raised by the command that failed: any other error
leaves the session and the page's results as they are. A pool that broke
outside a command (a worker died between calls) is replaced at the next
call that needs one, and a replaced pool is told each job again (`init`)
before its next playback call. During `open_bundle` a tile-worker trap
does not end the import: the pool is replaced on the spot, the bundle
opens without the rest of its playback, and `crash` carries the message. With memory storage the tile
calls run in the orchestrator's own instance (the in-process pool), so a
trap there is the orchestrator's own (below). The `debug_trap` hook is
handled in the shared tile code, so it takes whichever of the two paths
the real calls take. In the orchestrator: it answers `error` with
`fatal: true`; the page shows the error, terminates the orchestrator and
starts and boots a new one (as for a hard cancel). A worker that dies
(`onerror`) is handled the same way.

Cancel: the orchestrator stops sending `compute_tile`, ignores late results,
calls `free_job` on its handle and tells the pool to `free_job` theirs (an
`init`-style message with `{free: job_id}`), then deletes `/<job_id>/`
from OPFS.

## OPFS layout

```
/aw-<job_id>/<run_id>/t_<ti>_<tj>.bin
```

The app prefixes the job directory with `aw-` and holds the Web Lock
`alignwave-opfs-<job_id>` while it is in use; at start-up and on `cleanup`
it removes every `aw-*` directory whose lock nobody holds (a tab that was
closed mid-run), so tiles do not pile up in the origin's storage.

- `<job_id>`: the app's id of one run (one pairwise alignment or one MSA).
- `<run_id>`: the DP run: `pair-<mode>-<a>-<b>` for pairwise
  (`plan_pairwise`'s `run_id`), `<builder>-m<k>` for MSA merge `k`
  (`msa_next_merge`'s `run_id`).
- Each file is one tile in the **dpbin** format (`docs/formats.md`, the
  CLI's `.awdp` files): the bytes `encode_tile(job, ti, tj, result)` returns,
  unchanged. `decode_tile(bytes)` reads them back; `traceback_step` and
  `mosaic_add` take them as they are (as do `traceback` and
  `render_plot("dp_heatmap")` from `fetch_tile`).
- Export copies them into the bundle under `dp/<run>/t_<ti>_<tj>.awdp`
  (`build_bundle` with keys `tiles/<run_id>/t_<ti>_<tj>.bin`).

## Pairwise flow

1. `plan_pairwise(recA, recB, opts)` in the orchestrator →
   `{job, run_id, grid: {m, n, tile, tiles_r, tiles_c}, wavefronts,
   computed_tiles, kernel, gaps}`. Send `init` with `job_spec(job)` to the
   pool.
2. For `d = 0 .. wavefronts - 1`: for each `[ti, tj]` of `wavefront(job, d)`,
   read `tile_deps(job, ti, tj)` → `{top, left, diag}` (each a neighbour
   `[ti, tj]` or `null`), load those boundaries (the neighbour's `bottom`
   for `top`, its `right` for `left` and `diag`) and send `compute_tile` to a
   free pool worker. Tiles of one wavefront are independent. On each
   `result`: `record_tile(job, ti, tj, value)` (the end cell), write
   `encode_tile(job, ti, tj, value)` to OPFS, keep `bottom`/`right` while the
   next wavefront needs them, post a `progress` advance after the wavefront.
3. `forward_summary(job)` → `{score, end, kernel}` once every tile is
   recorded.
4. The traceback, with tiles read asynchronously from OPFS:

   ```js
   const tb = traceback_begin(job);
   let tiles = [];
   for (;;) {
     const r = traceback_step(tb, tiles);        // walks until it needs a tile
     if (r.done) { path = r.path; break; }      // {start, end, ops}; also kept in the job
     tiles = await Promise.all(r.need.map(async ([ti, tj]) => ({
       ti, tj, bytes: await readOpfs(`/${jobId}/${runId}/t_${ti}_${tj}.bin`),
     })));
   }
   free_job(tb);
   ```

   Each step asks for at most the two stored neighbours of the
   next tile the walk enters (above or, below a skipped tile, diagonal, and
   left), never for a tile twice and never for a tile the band skips. The
   walk recomputes only the tiles on the path, so it reads a small part of
   the store, and it keeps only the tiles it was handed (dropped at the
   end). Memstore path: `traceback(job, fetch_tile)` with `fetch_tile(ti,
   tj)` returning the `Map`'s result object (or dpbin bytes), or `null`;
   called synchronously.
5. The DP heatmap (optional, for the viewer): `mosaic_begin(job)`, then
   `mosaic_add(mosaic, ti, tj, bytes)` for every computed tile in any order
   (`mosaic_missing(mosaic)` lists those not yet added; only each tile's
   LOD summary is kept), then `render_plot("dp_heatmap", {mosaic}, format)`
   once the job is traced, or `mosaic_values(mosaic)` for the raw bins.
   Bins of tiles the band skips are `NaN`; any other tile not added is an
   error naming it. `free_job(mosaic)`. Memstore path:
   `render_plot("dp_heatmap", {job, fetch_tile}, format)`.
6. `finish_pairwise(job)` → the result object plus a `result` handle (for
   `build_bundle`, `render_plot`). `free_job(job)` when done.

What the tile path does not cover, `align_pairwise(recA, recB, opts,
on_progress)` runs as one whole job in a worker: anchoring (`anchoring:
"force"`, or `auto` above 5·10¹⁰ cells), several local hits and Global
without playback. The tile path equals native `align()` with anchoring off
and one hit.

## MSA flow

1. `plan_msa(records, opts, on_progress)` in the orchestrator: validation,
   the gap search when no gaps are given (whole job, stage
   `msa.gap_search`), the distances, the guide tree and, for the Library
   builder, its pair library (stage `msa.library.pairs`). Returns `{msa,
   gaps, grid, newick, builders: [{name, merges}], kernel, tile}`. Check
   `library_recommended(records, tile)` first and leave Library out of
   `builders` unless the user opts in. The estimate,
   `library_memory_estimate`, is an expected-case model fitted to the peaks
   measured in docs/benchmarks.md times a 2× safety margin (capped by the
   derived worst-case bound, core's `library_memory_worst_case`); the
   threshold is `library_default_max_bytes()`, 1 GiB. At tile 64 it admits
   up to 71 sequences of 300 residues, and two sequences up to 34 176
   residues each.
2. For each builder (they are independent and may interleave):
   `msa_next_merge(msa, builder)` → `null` when done, else a tile job plan
   `{job, run_id, index, left, right, band, grid, wavefronts,
   computed_tiles}`. Drive its tiles exactly as in the pairwise flow
   (`init` the pool with `job_spec(job)`, the wavefronts through
   `compute_tile`, `record_tile`, OPFS under `/<job_id>/<run_id>/`, then
   the `traceback_begin` / `traceback_step` loop, or `traceback` on the
   memstore path). An `fft` merge computes only the tiles of
   its band: `wavefront` lists only those and `tile_deps` names the `diag`
   neighbour below a skipped tile. Then `msa_complete_merge(msa, builder,
   job)` records the path and score and builds the merged profile;
   `free_job(job)`. A merge whose job cannot be set up goes back to its
   builder (the call throws, the session stays usable); a job without a
   path, or with one that does not span the merge, is refused and the merge
   stays out.
3. `msa_finish(msa, on_progress)`: the best builder by SP score, refinement
   (whole job, stage `msa.refine`), identity, consensus. Returns the result
   object and a `result` handle. `free_job(msa)`. Once it gets past its
   checks (every merge complete) the session is finished, also if
   refinement fails.

The result equals native `run_msa` for the same options: `plan_msa`,
`msa_next_merge`/`msa_complete_merge` and `msa_finish` are core's
`prepare_msa`, `StepwiseBuild` and `finish_msa`, the pieces `run_msa` is
made of, and each merge job scores with core's `MergeScorer` (the profile
scorer plus the library bonus). The wasm tests check this for all three
builders.

## Exports

All exports take and return plain JS objects, arrays and typed arrays.
Boundaries are planar `Int32Array`s: `h` layer, then `e`, then `f` (a top
boundary of a tile `w` wide has `3 (w + 1)` values, a left one `3 h`).
Internal scores are quarter units (keys ending in `_units`, tile `best`,
dpbin); other scores are reported units. Errors throw a JS `Error` whose
message is the core error text; bad input (lengths, handles, indices,
boundary values outside the DP range) never panics.

| export | returns |
|---|---|
| `version()` | crate version |
| `kernel_name()` | `"simd128"` (release build) or `"scalar"` |
| `parse_inputs(files: [{name, bytes}], kind)` | `{records, warnings, alphabet}`; `kind` `"pairwise"` (ids unique per file, as the CLI's `align`) or `"msa"` (also across files) |
| `plan_pairwise(recA, recB, opts)` | job plan |
| `job_spec(job)` / `job_from_spec(spec)` | spec / job plan in this worker |
| `wavefront(job, d)` | `[[ti, tj], ...]` computed tiles of wavefront `d` |
| `tile_deps(job, ti, tj)` | `{computed, top, left, diag}` |
| `compute_tile(job, ti, tj, top, left, diag)` | `{bottom, right, best, lod}` |
| `record_tile(job, ti, tj, result)` | — |
| `forward_summary(job)` | `{score, score_units, end, kernel, computed_tiles}` |
| `recompute_tile(job, ti, tj, top, left, diag)` | `{r0, r1, c0, c1, h, e, f}` |
| `traceback(job, fetch_tile)` | `{start, end, ops}` (memstore path) |
| `traceback_begin(job)` | traceback handle |
| `traceback_step(tb, [{ti, tj, bytes}])` | `{done: false, need: [[ti, tj], ...]}` or `{done: true, path: {start, end, ops}}` |
| `mosaic_begin(job)` | mosaic handle |
| `mosaic_add(mosaic, ti, tj, bytes)` | — |
| `mosaic_missing(mosaic)` | `[[ti, tj], ...]` |
| `mosaic_values(mosaic)` | `{rows, cols, m, n, row_start, col_start, values: Float32Array}` |
| `encode_tile(job, ti, tj, result)` / `decode_tile(bytes)` | dpbin bytes / tile object |
| `finish_pairwise(job)` | pairwise result + `result` handle |
| `align_pairwise(recA, recB, opts, on_progress)` | pairwise result + `result` handle |
| `plan_msa(records, opts, on_progress)` | MSA plan + `msa` handle |
| `msa_next_merge(msa, builder)` | merge job plan or `null` |
| `msa_complete_merge(msa, builder, job)` | `{index, score, completed, merges}` |
| `msa_finish(msa, on_progress)` | MSA result + `result` handle |
| `library_memory_estimate(n, total_len, tile)` | bytes: the expected-case peak × 2, capped by the worst-case bound (core's `library_memory_estimate`; the bound alone is `library_memory_worst_case`) |
| `library_recommended(records, tile)` | boolean |
| `library_default_max_bytes()` | bytes (1 GiB) |
| `reference_gaps(matrix)` | `{open, extend}` or `null` |
| `build_bundle(request, files: Map)` | `.awb` bytes |
| `open_bundle(bytes)` | `{handle, manifest, files}` |
| `bundle_file(handle, rel)` | entry bytes |
| `render_plot(kind, data, format)` | PDF, SVG or PNG bytes |
| `free_job(handle)` | frees any handle (job, msa session, result, bundle, traceback, mosaic) |

Options. Pairwise: `{mode, matrix?, alphabet?, gap_open?, gap_extend?,
tile?, kernel?, anchoring?, local_hits?}` (defaults as the CLI's `align`).
MSA: `{alphabet?, matrix?, gap_open?, gap_extend?, ref_gaps?: {open,
extend}, tree?, builders?, refine_rounds?, refine_iters?, seed?, tile?,
kernel?, playback?}` (defaults as the CLI's `msa`). `matrix` is a built-in
name or `{name, text}` with an NCBI matrix file's text.

`build_bundle(request, files)`: `request = {results: [handle...],
created_utc, command, input_warnings, png?, no_inputs?, bundle_name?,
timings_ms?, environment?}` (`created_utc` and `command` come from JS; the
module never reads the clock). `environment`, `{cross_origin_isolated?,
opfs?, workers?, simd?}`, goes to the manifest as given, a missing `simd`
filled from the results' kernels; without it the manifest has none. `input_warnings` is required: the `warnings` that
`parse_inputs` returned (`[]` if none), so every input change reaches
`manifest.json`; a code core never emits is refused; `files` maps `inputs/<name>`, `viewer.html` and
`tiles/<run_id>/t_<ti>_<tj>.bin` to bytes. The bundle has the CLI's layout
(core's `write_pairwise_bundle_pairs` / `write_msa_bundle` into the
in-memory `BundleBuilder`).

`render_plot(kind, data, format)`: `kind` one of `identity_heatmap`,
`dendrogram`, `conservation`, `gap_grid`, `builder_comparison`,
`refine_trace` (`data = {result, title?}` with an MSA result handle) or
`dp_heatmap` (`data = {mosaic, title?}` with a filled mosaic of a traced
job, or `data = {job, fetch_tile, title?}` on the memstore path);
`format` `pdf`, `svg` or `png`.

Callbacks (`fetch_tile`, `on_progress`) are called synchronously during the
call. They may call other exports (`encode_tile` on the same job, say); a
call that needs the job mutably while it is in use (another `compute_tile`
on it from inside its own `traceback`) is an error ("is busy"). Exceptions
from `fetch_tile` become a `store error`; exceptions from `on_progress` are
ignored.
