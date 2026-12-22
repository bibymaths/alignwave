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
| GitHub Pages (`https://bibymaths.github.io/alignwave/`, once deployed) | `coi-serviceworker.js`, a COOP/COEP service-worker shim, loaded by a relative URL | a pool | OPFS |
| the downloaded `.html` opened from disk (`file://`) | none | one | memory |

The worker pool and OPFS need a secure, cross-origin-isolated context,
which `file://` does not give. A page opened from disk runs in **limited
mode**: one worker, tiles kept in memory, and a banner pointing to
`alignwave serve` for large runs. It still aligns, replays and exports
bundles. The release workflow's last job opens the release page this way
(Chromium and Firefox) and checks that it aligns `prot1`/`prot2` with the
release CLI's score.

Pages deployment runs only as the last job of a successful `v*` tag release
(`pages-deploy` in `.github/workflows/release.yml`, after the GitHub release);
`.github/workflows/pages.yml` only builds the page, on pushes and pull
requests. The `github-pages` environment must allow `v*` tags for it.
Until the first release is deployed, whether the shim gives isolation on
Pages in Chrome, Firefox and Safari is untested. If it does not, the page
falls back to limited mode rather than failing.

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

`web/README.md` covers development, the Playwright tests and the known
limitations: very wide alignments, bundles of large runs built on request,
and the memory of the cell-level playback cache with its measurements.
`docs/worker-protocol.md` describes the messages between the page, the
orchestrator and the pool.
