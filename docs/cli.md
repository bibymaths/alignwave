# Command line: `alignwave`

The `alignwave` binary has four commands. `alignwave <command> --help`
lists every option with its default; this page covers what they do.

| Command | Does |
|---|---|
| `align MODE QUERY TARGET` | pairwise alignment, `MODE` = `global`, `local`, `semiglobal`, `lcs` or `all` |
| `msa FASTA...` | multiple sequence alignment of every record of every file |
| `serve [BUNDLE.awb]` | the browser app on `127.0.0.1`, optionally with a bundle loaded |
| `view BUNDLE.awb` | `serve` with a bundle |

Every run writes a result bundle (`.awb`, see [formats.md](formats.md)):
`--bundle out.awb`, or `--outdir DIR` for the same files unzipped. With
neither, the bundle is `alignwave-<UTC timestamp>.awb` in the current
directory. The last line of the summary names it.

## Input

FASTA, plain or gzip, several records per file. The alphabet (DNA, RNA,
protein) is detected from the sequences unless `--alphabet` is given. RNA is
scored with U as T and written as it was read. The tool never changes input
silently. Case folding, U→T for scoring (`u_scored_as_t`), unknown
characters, renamed or de-duplicated headers, a leading UTF-8 byte-order mark
(`utf8_bom`, removed) and old Mac line endings (`cr_line_endings`: a lone CR
reads as a line end) each produce a warning. So do residues the substitution
matrix does not have (`matrix_fallback`, with each letter's count: they score
as the matrix's `*`, `N` or `X` row, or its minimum), sequences whose alphabet
does not match the matrix (`matrix_alphabet_mismatch`, e.g. protein under
EDNAFULL) and a matrix that is not symmetric (`asymmetric_matrix`). Warnings
go to stderr and into the bundle's `manifest.json`.

`align` uses the first record of each file. `--pair-all` aligns every
query record against every target record into one bundle.

## Scoring

- `--matrix NAME|PATH`: a built-in matrix (EDNAFULL, BLOSUM45/50/62/80/90,
  PAM30/40/70/120/200/250) or an NCBI-format matrix file. The default is EDNAFULL
  for DNA/RNA and BLOSUM62 for protein. A built-in name wins over a file of
  the same name, so write `./NAME` to load the file.
- Gaps: the first residue of a gap costs `--gap-open`, each further residue
  `--gap-extend`. The pairwise defaults are −5 and −1. For `msa`, the gaps
  come from the gap-penalty grid search unless both `--gap-open` and
  `--gap-extend` are given. `--ref-gaps OPEN,EXTEND` sets the model the
  search scores its candidates under.
- Penalties and matrix values must be multiples of 0.25; others are an error.
  Scores are computed in quarter units and reported as `internal / 4`.

## `align`

```sh
alignwave align global tests/data/prot1.fasta tests/data/prot2.fasta
alignwave align all a.fasta b.fasta --bundle ab.awb        # global, local, semiglobal, lcs
alignwave align local a.fasta b.fasta --hits 3             # up to 3 non-overlapping local hits
```

- `--anchor auto|off|force`: FM-index seed-and-chain anchoring. `auto`
  anchors very large global and LCS inputs and falls back to the full DP
  (with a warning) when anchoring fails.
- `--tile N`: tile side of the tiled DP engine (default 256). The result does
  not depend on it: tiled and untiled runs give the same score, path and
  tie-breaking.
- `--no-playback`: keep no DP checkpoints. The bundle then has no `dp/`
  tiles and the viewer has no playback. A global alignment then runs the
  parallel tiled engine in memory when that fits 1 GiB, and the
  linear-space Hirschberg algorithm above that; the result is the same.

## `msa`

```sh
alignwave msa tests/data/prot1.fasta tests/data/prot2.fasta tests/data/prot3.fasta tests/data/prot4.fasta
alignwave msa seqs.fasta --builder library --tree nj --seed 7
```

The steps are: the gap-penalty grid search, the pairwise distance matrix, a
guide tree (`--tree upgma|nj`) and the builders (`--builder
progressive|fft|library|all`). With `all` (the default), the builder with the
best sum-of-pairs score is kept. Then comes randomised iterative refinement
(`--refine-rounds`, `--refine-iters`, `--seed`, default 42, recorded in the
manifest). Every progressive merge is recorded as a step, and the viewer can
replay its DP. The `msa` tile side (`--tile`) defaults to 64.

## Shared options

- `--kernel auto|scalar|avx2|neon`: the DP kernel. `auto` picks the best one
  the CPU supports at run time. Every kernel gives the same result.
- `--threads N`: worker threads (default: all logical CPUs).
- `--png`: also render the plots as PNG. PDF and SVG are always written.
- `--no-inputs`: do not copy the inputs into the bundle. Their sha256 stays
  in the manifest.
- Terminal output: coloured alignment blocks (`--width`, `--no-color`,
  automatically off when stdout is not a terminal), and one progress bar per
  stage on stderr. `-q` hides the bars and the alignment and keeps the
  summary. `--log-json` writes progress events, warnings and errors as JSON
  lines on stderr.
- Exit codes: 0 on success, 2 for a usage error (bad options or
  arguments), 1 for any other error. The message goes to stderr.

## `serve` and `view`

`alignwave serve` starts a small HTTP server on `127.0.0.1`. It serves the
web app embedded in the binary, with the cross-origin isolation headers
(COOP/COEP) the worker pool and OPFS need, and opens the browser unless
`--no-open` is given. `--port 0` (the default) picks a free port. With a
bundle (`serve result.awb`, or `view result.awb`), the app opens it. See
[browser.md](browser.md).

The page is embedded when the binary is built: `ALIGNWAVE_WEB_DIST` when
set, else `web/dist/index.html` in a checkout, else the page packaged in the
`alignwave-buildinfo` crate. The release copies the built page into that
crate before publishing it, so `cargo install alignwave-cli` from crates.io
embeds the release's page, and the binary records the commit the crate was
published from (`.cargo_vcs_info.json`). A build with none of these (a
checkout without the web build) serves a stub page saying "web build
missing" and writes that stub as each bundle's `viewer.html`. To embed the
app when building from a checkout, build it first (see
[browser.md](browser.md)), or point `ALIGNWAVE_WEB_DIST` at a downloaded
`alignwave-web-<version>.html`:

```sh
ALIGNWAVE_WEB_DIST=/path/to/alignwave-web-0.1.0.html cargo install alignwave-cli
```
