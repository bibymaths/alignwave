# Browser app

One self-contained HTML page, with the wasm module, the workers, the styles
and the code all inlined. It runs every alignment on your own machine, in a
pool of Web Workers. It makes no network requests and never uploads a
sequence, and the UI thread never runs a DP. Each release ships the page as
`alignwave-web-<version>.html`. The CLI embeds the same page
(`alignwave serve`).

## Three ways to open it

| How | Isolation | Workers | Tiles kept in |
|---|---|---|---|
| `alignwave serve` / `alignwave view result.awb` (localhost) | COOP/COEP headers from the CLI | a pool | OPFS (origin private file system) |
| GitHub Pages (<https://bibymaths.github.io/alignwave/>) | `coi-serviceworker.js`, a COOP/COEP service-worker shim, loaded by a relative URL | a pool | OPFS |
| the downloaded `.html` opened from disk (`file://`) | none | one | memory |

The worker pool and OPFS need a secure, cross-origin-isolated context,
which `file://` does not give. A page opened from disk runs in **limited
mode**: one worker, tiles kept in memory, and a banner pointing to
`alignwave serve` for large runs. It still aligns, replays and exports
bundles. Before anything is published, the release workflow opens the
release page this way (Chromium and Firefox) and checks that it aligns
`prot1`/`prot2` with the release CLI's score.

Pages deployment runs only as the last job of a successful `v*` tag release
(`pages-deploy` in `.github/workflows/release.yml`, after the GitHub release);
`.github/workflows/pages.yml` only builds the page, on pushes and pull
requests. Whether the shim gives isolation on Pages in Chrome, Firefox and
Safari was not tested before the 0.1.0 release. Where it does not, the page
falls back to limited mode rather than failing; the about panel's
Environment line shows whether it is cross-origin isolated.

## Using it

1. Drop FASTA files (plain or gzip) on the drop zone, or load an example.
   Two sequences give a pairwise alignment, three or more an MSA. A `.awb`
   bundle from the CLI, Python or the app opens as a result.
2. Check the detected sequences and any input changes (each is recorded in
   the bundle's manifest), then pick the options. The advanced options are
   folded away. Press **Run** (`Ctrl`+`Enter`). Progress is shown per stage,
   and **Cancel** (`Esc`) stops every worker.
3. Results: the coloured alignment, DP playback (zoom from tile summaries
   down to single cells), guide tree, identity heatmap,
   every plot, and the text files (CLUSTAL, Stockholm, FASTA, stats).
   **Download bundle (.awb)** writes the CLI's bundle layout. Single files
   can be downloaded too.

The about panel (ⓘ) shows the version, the kernel and an Environment line:
cross-origin isolated yes/no, OPFS yes/no, worker count, SIMD yes/no. Every
bundle the app writes records the same in `manifest.json` (`environment`,
see [formats.md](formats.md)). `?` lists the keyboard shortcuts. The theme
follows the system setting, and `T` switches it.

## Memory limits

The app's WebAssembly modules are wasm32: each one (the orchestrator and
every tile worker) can address at most 4 GiB, and browsers may stop it
earlier. Two costs follow from that. Neither has been measured in a
browser; both are counted from the code.

- **Opening a bundle.** The page reads the `.awb` file, the orchestrator
  copies it into its module's memory, and `Bundle::open` copies it once
  more (it keeps its own reference-counted copy of the archive). While a
  bundle opens, the orchestrator's memory therefore holds it about twice,
  plus each file it decodes. A bundle above about 1 to 1.5 GiB (a CLI run
  with playback over long sequences) may not open in the browser (served by
  `alignwave view` or not); the CLI and Python (`read_bundle`) are 64-bit
  and open it. Until the
  reader streams from the file (or from OPFS), the bound stays.
- **Substitution scores.** A pairwise alignment, and each pair of an MSA's
  distance and library stages, keeps a score profile of its second (column)
  sequence: matrix size × its length × 4 bytes, about 100 bytes per column
  residue for the 24-letter protein matrices (about 64 for EDNAFULL). A 5 Mb column sequence costs about 0.5 GB, 10 Mb about 1 GB, in
  each module that scores it (the orchestrator for the traceback and every
  tile worker for its tiles). The CLI and Python have the same cost, but in
  64-bit memory.

The browser kernel is simd128 (4 × i32 lanes). AVX2 and NEON are native
only. See [benchmarks.md](benchmarks.md) for what has and has not been
measured.

## Building it

```sh
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --version <the wasm-bindgen version in Cargo.lock> --locked
scripts/build-wasm.sh                 # web/src/wasm/ (wasm-opt from binaryen is optional)
npm --prefix web ci
npm --prefix web run build            # web/dist/index.html + coi-serviceworker.js
ALIGNWAVE_WEB_DIST=web/dist cargo build --release -p alignwave-cli   # embed it in the CLI
```

[web/README.md](../web/README.md) covers development, the Playwright tests
and the known limitations: very wide alignments, bundles of large runs
built on request, and the memory of the cell-level playback cache with its
measurements. [worker-protocol.md](worker-protocol.md) describes the
messages between the page, the orchestrator and the pool.
