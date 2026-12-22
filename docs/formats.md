# Output formats

The files alignwave writes, alone or inside a result bundle (`.awb`, below).
The [docs index](index.md) links the rest of the documentation.

All writers live in `alignwave_core::io` and also build for wasm32. Text
formats are UTF-8 with `\n` line ends. Reported scores are internal units / 4.

## FASTA alignment (`write_fasta_aln`)

For each sequence: line `>id`, then the gapped row (`-` for gaps) wrapped at
`width` columns (default 60; `0` = one line). No blank lines.

## Clustal (`write_clustal`)

- Line 1: `CLUSTAL multiple sequence alignment by alignwave`; line 2: blank.
- Per block of `block` columns (default 60): one line per sequence,
  `id` left-aligned and right-padded to `max(16, longest id)` characters, one space, the slice
  of the row; then a conservation line (same padding of spaces, one space, one
  symbol per column); then a blank line.
- Whitespace in ids becomes `_`; ids that collide after cleaning are
  `InvalidInput` (ids must be unique and whitespace-free). The same holds for
  TSV matrices (tabs and line breaks become `_`) and Stockholm.
- Conservation symbol per column, case-insensitive:
  - `*`: all residues identical, no gap;
  - `:`: all residues inside one strong group
    `STA NEQK NHQK NDEQ QHRK MILV MILF HY FYW`;
  - `.`: all residues inside one weak group
    `CSA ATV SAG STNK STPA SGND SNDEQK NDEQHK NEQHRK FVLIM HFY`;
  - space: anything else, and any column containing a gap.
  Nucleotide alignments (DNA/RNA by alphabet detection) get only `*`.
  The groups are the Clustal X / Clustal Omega sets (Larkin et al. 2007,
  Bioinformatics 23:2947).

## Stockholm (`write_stockholm`)

`# STOCKHOLM 1.0`, a blank line, one line per sequence (`id`, padded to
`max(len("#=GC seq_cons"), longest id)`, a space, the whole gapped row),
`#=GC seq_cons <consensus>` (one symbol per column), `//`.

## Newick (`write_newick`)

The string as given, plus `\n` if it does not end with one.

## TSV matrix (`write_tsv_matrix`)

Header row: an empty cell, then the ids, tab separated. Then one row per id:
the id, then the values. Values use Rust's shortest round-trip `f64` Display
(`0`, `0.25`, `0.3333333333333333`), so they parse back exactly. Tabs and line
breaks in ids become `_`.

## Pairwise plain text (`write_pair_plain`)

Two FASTA records, `>id` + gapped row each, as upstream SequenceAligner
`savePlainAlignment` (`src/main.cpp` 319-329). `width > 0` wraps rows (upstream
never wraps); `0` matches upstream.

## Pairwise statistics (`write_pair_stats_json`)

Pretty-printed JSON, keys sorted alphabetically: `gaps {extend, open}`
(reported units), `kernel`, `mode`, `path {columns, end, start}`, `run_id`,
`score`, `score_scale` (4), `stats {gap_opens, gaps, identities,
identity_pct, length, similarities, similarity_pct}`,
`warnings [{code, message}]`. Ends with `\n`.

## Submission XML (`write_submission_xml`)

Port of upstream SequenceMSAligner `write_submission_xml` (`src/main.cpp`
2322-2397): `<execution>` with `commandLine`, a `userParameters` block of
fixed entries (`program`, `version`, `guidetreeout`, `dismatout`, `dealign`,
`mbed`, `mbediteration`, `iterations`, `outfmt`, `order`) plus `stype` and
`sequence`, `outputLocation` and `errorLocation` (`file:<zip>`), `toolId`,
`jobId`, `jobTitle`, `emailNotification`, `executionContext`. `& < > " '` are
escaped. Deviation: `iterations` is `SubmissionInfo::iterations` (the bundle
passes the refinement rounds) instead of upstream's fixed 3.

## Full DP matrix text (`write_full_matrix_tsv`)

The H layer of cells `(0..=m) x (0..=n)`, one line per row, cells tab
separated, no header, in reported units (internal / 4) printed with the
shortest round-trip `f64` Display (`-2.5`, `3`). Only when
`(m+1)(n+1) <= 4 000 000`; otherwise `InvalidInput`. Deviation from upstream
`writeRawDPMatrix` (`src/main.cpp` 422-439): tab instead of `setw(5)` plus
space, and reported units instead of integer scores. Assembled by
`assemble_h`, which recomputes every tile from the checkpoint store.

## Traceback matrix text (`write_traceback_tsv`)

One character per DP cell `(0..=m) x (0..=n)`, one line per row, cells tab
separated, no header; only when `(m+1)(n+1) <= 4 000 000`. Built by
`traceback_chars`, which recomputes H, E and F of every tile. The character
is the move the traceback makes out of the H layer at that cell, by the
tie-break of `dp/tiebreak.rs` (`h_move`: Diag, then Up, then Left; Lcs takes
Diag only on a match): `D`, `U` or `L`; `S` where Local stops (`H == 0`).
Edges: `(0, 0)` is `S`; row 0 is `L` and column 0 `U` in Global and Lcs
mode, `S` (path start) in Local and SemiGlobal. Inside a gap run (E or F
layer) the traceback can continue differently from the H-layer letter; one
byte per cell does not encode the gap-layer open/extend choice. Layout of
upstream SequenceAligner's `writeRawCharMatrix`, the text twin of
`writeCharMatrix` (`src/main.cpp`), whose LCS pointer matrix uses the same
`D`/`U`/`L`; deviation: tab instead of one space between cells. The binary
`writeCharMatrix` format is not ported.

## dpbin tile files (`.awdp`)

One tile per file, written by `DirStore` as `t_<ti>_<tj>.awdp` (atomically:
`.tmp`, fsync, rename). The store refuses `put` before `set_meta` and a
load whose header mode/gaps differ from the set meta. Little-endian throughout.

| Offset | Size | Field |
|---|---|---|
| 0 | 4 | magic `AWDP` |
| 4 | 2 | `u16` major, 1 |
| 6 | 2 | `u16` minor, 0 |
| 8 | 4 | `u32` header length `H` (at most 65536) |
| 12 | `H` | JSON header |
| 12+`H` | 4 each | `i32` arrays in the order below |

JSON header:

```json
{"mode":"global","gaps":{"open":-20,"extend":-4},
 "tile":{"ti":0,"tj":0,"r0":1,"r1":9,"c0":1,"c1":9},
 "layers":{"bottom_h":9,"bottom_e":9,"bottom_f":9,"right_h":8,"right_e":8,
           "right_f":8,"best":3,"lod":64},
 "score_scale":4}
```

`mode` is `global`, `local`, `semiglobal` or `lcs`; gaps are quarter units;
`score_scale` must be 4. Array order is fixed: `bottom_h`, `bottom_e`,
`bottom_f` (each `w + 1`), `right_h`, `right_e`, `right_f` (each `h`), `best`
(`[score, i, j]`, length 3; `i` and `j` must fit an `i32`, the writer returns
`Store` otherwise), `lod` (`min(LOD_MAX,h) * min(LOD_MAX,w)` with `LOD_MAX` = 16, row-major).
`h = r1 - r0`, `w = c1 - c0`, each between 1 and 2^24. Every `layers` length
must equal these values and the file must hold exactly that many bytes.

Versioning: readers accept major 1 only (`Unsupported` otherwise). A minor
bump may add header keys and append arrays after `lod`; a 1.0 reader ignores
unknown header keys and, for minor > 0, trailing bytes. Anything else changes
the major. Corrupt input (bad magic, truncation, bad header, length mismatch,
trailing bytes at minor 0) is `AwError::Store`; the reader never panics.
Files written before dpbin (`.bin`, magic `AWT0`) are not read.

## Result bundle (`.awb`)

The layout of spec §7 (`docs/superpowers/specs/2026-12-21-alignwave-design.md`),
written by `alignwave_core::bundle`. A bundle is a zip archive; `--outdir`
writes the same tree unzipped (`write_outdir`), from the same file list, so
both always hold the same paths and bytes.

`viewer.html` and the manifest's `git_hash` come from the build of the
writer, not from the run. The release CLI binaries and the release wheels
write the web app page and the commit they were built from, and the browser
app writes its own page; so do `cargo install alignwave-cli` from crates.io
and a wheel built from the sdist, which carry the release's page and commit
(see [cli.md](cli.md)). A writer built from a checkout without the web build
writes a stub page saying "web build missing", and one built without any of
these sources of the commit (no packaged hash and no `.git` at the workspace
root) records `git_hash: "unknown"`. Both bundles are otherwise complete and
open like any other.

Archive rules:

- Paths are relative and `/`-separated. Writers and readers reject (as
  `InvalidInput`) empty paths or components, `.` and `..` components, a
  leading `/`, backslashes, `:` and control characters (NUL included); a
  reader rejects a bundle with such an entry name, directory entries
  included (zip-slip), and one whose central directory names an entry
  twice (zip's `has_duplicate_names`; its name index keeps only one).
- `dp/` entries are Stored (uncompressed, for random access), and a reader
  rejects a bundle with a compressed `dp/` entry; all others are Deflated
  (pure-Rust deflate).
- Size limits on reading (against zip bombs): a `dp/` entry may decompress
  to at most `MAX_DP_ENTRY_BYTES` = the largest possible dpbin tile
  (`MAX_TILE_BYTES`: 12 + 65 536 + 4 (3 (2^24 + 1) + 3 * 2^24 + 3 + 256)
  bytes), any other entry to `MAX_ENTRY_BYTES` = 256 MiB. An entry whose
  declared size is over its limit is refused before decompressing, and
  every read stops one byte past the limit, so a forged declared size does
  not help; both are `InvalidInput`. Entry times are the zip epoch (1980-01-01),
  modes 0644: the same contents give the same bytes.
- A file bundle is written to `<name>.awb.part`, synced and renamed to
  `<name>.awb`, then (Unix) the directory is fsynced; on any error before
  the rename the `.part` is deleted. `--outdir` (`write_outdir`) is not
  atomic and does not remove files of an earlier run.
- Run ids map to `dp/<dir>`: characters outside `[A-Za-z0-9._-]` become `_`
  (a name of only dots becomes underscores). Two run ids of one bundle that
  map to the same `<dir>` are an error naming both.

### `manifest.json`

Pretty-printed JSON, keys in alphabetical order, all snake_case and stable
within a format version. Readers ignore unknown keys and reject another
`format_version` (`Unsupported`).

| Key | Type | Content |
|---|---|---|
| `format_version` | int | 1 |
| `tool_version` | string | crate version that wrote it |
| `git_hash` | string | `ALIGNWAVE_GIT_HASH` at build time, else `"unknown"` |
| `created_utc` | string | supplied by the caller (core never reads the clock) |
| `command` | string | supplied by the caller |
| `options` | object | the run options (below) |
| `seeds` | [u64] | MSA: `[seed]`; pairwise: `[]` (no random step) |
| `score_scale` | int | 4 (internal units per reported unit) |
| `inputs` | [{`file`, `sha256`, `records`}] | per input file: name as given, sha256 (hex) of its bytes as read, FASTA record count |
| `warnings` | [{`code`, `message`, `run_id`?}] | input warnings, then each result's, then the bundle's; `run_id` is omitted when the warning is not about one result |
| `timings_ms` | {string: u64} | supplied by the caller |
| `kernel` | string | resolved kernel (`scalar`, `avx2`, `neon`, `simd128`); comma-separated if results differ |
| `runs` | [{`run_id`, `kind`, `m`, `n`, `tile`, `mode`}] | every DP run: `kind` `pair` (one per pairwise result), `window` (a window of an anchored result) or `merge` (an MSA merge); `m` x `n` its size, `tile` its tile side, `mode` `global`/`local`/`semiglobal`/`lcs` |
| `environment` | object, optional | where the run ran (below); absent in bundles written before it was added, which still open |

`environment`: every key optional, and a writer leaves out what does not
apply. `cross_origin_isolated` (bool, browser only: the page was
cross-origin isolated), `opfs` (bool, browser only: tiles were kept in the
origin private file system, otherwise in memory), `workers` (int: tile
workers in the browser, 1 for the in-process pool of limited mode; worker
threads, the rayon pool of `--threads`, natively), `simd` (bool: a SIMD
kernel ran, i.e. `kernel` is not `scalar`). The CLI (and Python) write
`workers` and `simd`; the browser app writes all four, as its about panel's
Environment line shows them.

Python bundles (`alignwave.write_bundle`): `command` is the call with its
resolved options as Python source (values in Python's `repr`), e.g.
`alignwave.align('a', 'b', mode='global', matrix='EDNAFULL', gap_open=-5.0,
...)` or `alignwave.msa(<4 sequences>, alphabet='dna', ..., gap_open=None,
...)` (the sequences are not repeated there); `timings_ms`
has `align` or `msa`. `inputs` lists the FASTA files the records were read
from (`alignwave.read_fasta`, bytes as read), and, when plain strings or
records made in Python were passed, one synthetic `python_input.fasta`
holding them as given (ids `a`/`b` for `align`, `seq1`, `seq2`, ... for
`msa` unless a `Record` names them). Ids are renamed as the CLI would:
`msa` makes them unique (`duplicate_id` warning), `align` leaves them as
given (each argument is its own input, like two CLI files). Both go through the same FASTA parser
as files, so every change to them is a warning.

`options`, pairwise: `kind` `"pairwise"`, `a`, `b` (ids), `modes`, `matrix`,
`gap_open`, `gap_extend` (reported units), `tile`, `kernel` (as requested),
`playback`, `anchoring` (`auto`/`off`/`force`), `local_hits`, `png`,
`no_inputs`; a bundle of several pairs (`write_pairwise_bundle_pairs`, the
CLI's `--pair-all`) has `pairs` (`[[a id, b id], ...]`) in place of `a` and
`b`, and `modes` without repeats. MSA: `kind` `"msa"`, `alphabet`, `matrix`, `gap_open` and
`gap_extend` (given, `null` when the grid search chose them), `gaps_used`
`{open, extend}`, `ref_gaps` (`{open, extend}` given for the grid search,
`null` for the matrix's reference model), `tree` (`upgma`/`nj`), `builders`, `refine_rounds`,
`refine_iters`, `seed`, `tile`, `kernel`, `playback`, `png`, `no_inputs`.

Bundle warnings, each with the `run_id` it is about:
`dp_tiles_skipped_no_store` (playback was on, but a pairwise run, window or MSA merge has no
checkpoint store: no `dp/<id>/` tiles), `full_matrix_skipped` (anchored, or
more than 4 000 000 cells), `dp_heatmap_skipped_no_store` (a pairwise run
with no store and too large to recompute, or an anchored run without any
window store), `dp_heatmap_skipped_large` (an MSA merge with no store and
more than 4 000 000 cells);
`local_support_approx` comes from the support analysis.

### Paths

`<id>` is a run's directory name (above). TSV files have a header line, tab
separators and `\n` line ends; numbers use Rust's shortest round-trip `f64`
Display, `NaN` for undefined scores and `NA` for missing values.

| Path | Pairwise | MSA |
|---|---|---|
| `manifest.json` | yes | yes |
| `viewer.html` | yes (caller-supplied viewer) | yes |
| `inputs/<name>` | each input (last path component, made path-safe), unless `--no-inputs` | same |
| `alignment/<id>.fasta` | `write_pair_plain`, width 0 (upstream layout) | |
| `alignment/<id>.stats.json` | `write_pair_stats_json` | |
| `alignment/stats.tsv` | one row per result: `run_id mode score length identities similarities gaps gap_opens identity_pct similarity_pct` | |
| `alignment/msa.fasta`, `msa.aln`, `msa.sto` | | aligned FASTA (60 columns), Clustal (60-column blocks), Stockholm with consensus |
| `tree/guide_tree.nwk` | | Newick |
| `matrices/percent_identity.tsv`, `distances.tsv` | | `write_tsv_matrix` (identity x 100; distances `1 - identity` of the pairwise alignments) |
| `dp/<id>/t_<ti>_<tj>.awdp` | the run's dpbin tiles (and `dp/<window id>/` per window) when a store was kept | per merge step with a store (FFT-banded merges: only band tiles) |
| `dp/<id>/h.tsv` | full H matrix (`write_full_matrix_tsv`) of a non-anchored run with `(m+1)(n+1) <= 4e6`, recomputed from its tiles, or for a run without a store from a forward pass into a `MemStore` | |
| `dp/<id>/traceback.tsv` | traceback pointer matrix (`write_traceback_tsv`, below), same runs | |
| `plots/dp_heatmap_<mode>_<id>.*` | per result: its store, or the recomputed one when small; an anchored result gets one mosaic stitched from its window stores in global coordinates (`stitched_mosaic`, at most 512 x 512 bins, NaN outside the windows) with the anchors drawn as white diagonal segments under the path | |
| `plots/dp_heatmap_merge_<id>.*` | | per merge step: its store, or for a merge of at most 4 000 000 cells without one a recompute into a `MemStore` (replayed from the recorded merge paths); FFT-banded merges' skipped tiles are NaN |
| `plots/residue_support_<id>.*`, `substitution_heatmap_<id>.*` | per result | |
| `plots/blocks_comparison.*`, `method_comparison.*` | all results | |
| `plots/identity_heatmap.*`, `dendrogram.*`, `conservation.*`, `gap_grid.*` (grid search only), `builder_comparison.*`, `refine_trace.*` | | `msa_plots` |
| `report/<id>.support.tsv` | `a_pos dp_score local_support in_strong_block gap_distance gap_proximity` (window 5) | |
| `report/<id>.substitution.tsv` | `a b count` | |
| `report/conserved_blocks.tsv` | `run_id mode a_start b_start len identity` (min length 5, identity 0.8) | |
| `report/consensus.fasta` | | `>consensus` and the consensus row |
| `report/conservation.tsv` | | `column identity gap` (column from 1) |
| `report/builder_scores.tsv` | | `builder sp_score chosen` |
| `report/refine_trace.tsv` | | `round sp_score` |
| `report/merge_steps.tsv` | | `index run_id left right left_len right_len score` |
| `report/gap_grid.tsv` | | grid search only: first a `#` line naming the reference gaps (the one TSV with a line before its header), then `gap_open gap_extend sp_ref sp_self`, one row per grid point (open outer, extend inner), `NA` for skipped points; `sp_ref` is the selection score (deviation 8 below) |
| `report/summary.json` | pair, results with score, path, stats | sizes, chosen builder, gaps, `gap_search_ref_gaps` (`{open, extend}` or `null`), SP scores |
| `report/submission.xml` | | `write_submission_xml` from this run (command, bundle name, inputs, alphabet, refinement rounds as `iterations`) |

Plots are PDF and SVG, plus PNG with `--png`.

Several pairs in one bundle (`write_pairwise_bundle_pairs`): every result
keeps the per-result paths above; `report/summary.json` has `pairs`
(`[{"a": {id, length}, "b": {id, length}}, ...]`) in place of `a` and `b`,
and each result entry adds `a` and `b` (the ids); `blocks_comparison` and
`method_comparison` label each result by its run id instead of its mode.
One pair gives exactly the bundle of `write_pairwise_bundle`.

### Reading

`Bundle::open(&[u8])` (all targets, wasm32 included) checks every entry name
and parses the manifest; truncated or non-zip bytes are an error, never a
panic. `Bundle::store(run_id)` returns a read-only `CheckpointStore` over
`dp/<id>/`: tiles are read with dpbin on demand, `put` is
`Store("read-only bundle store")`, and meta checks follow `DirStore` (no
`set_meta`: any header accepted; after it, a mismatching header is an
error); tiles are read within `MAX_DP_ENTRY_BYTES`. The run is looked up by
its exact id in the manifest's `runs` (not by directory name): an id not
listed there is `InvalidInput`, a listed run without tiles a `Store` error.

## Gap-penalty grid search: deviation 8 from upstream

Upstream SequenceMSAligner's `find_optimal_gap_penalties` (`src/main.cpp`
at c56be4d, lines 3171–3359) builds one progressive MSA per grid point and
scores it under that point's own gaps. Milder gaps always cost less, so the
search always picks the mildest corner of the grid (protein −6 / −0.25,
DNA −5 / −0.25).

alignwave builds each point's MSA the same way, under the point's gaps,
but scores every candidate under one fixed reference gap model and picks
the highest reference SP (ties to the first point, open outer, extend
inner). Both scores are kept: `GapGrid::sp_ref` (selection) and
`GapGrid::sp_self` (upstream's score), in `report/gap_grid.tsv`; the
`gap_grid` plot shows `sp_ref` and names the reference model in its title.

Reference models, used literally as alignwave `open` (first gap residue)
and `extend`: for the protein matrices the NCBI BLAST+ `blastp` default
gap costs of each matrix (NCBI BLAST Command Line Applications User Manual,
options `-gapopen` / `-gapextend`); for EDNAFULL the EMBOSS `needle`
defaults (`-gapopen 10.0 -gapextend 0.5`, the EMBOSS needle manual page):

| Matrix | open | extend |
|---|---|---|
| BLOSUM62 | −11 | −1 |
| EDNAFULL | −10 | −0.5 |
| BLOSUM45 | −15 | −2 |
| BLOSUM50 | −13 | −2 |
| BLOSUM80 | −10 | −1 |
| BLOSUM90 | −10 | −1 |
| PAM30 | −9 | −1 |
| PAM70 | −10 | −1 |
| PAM250 | −14 | −2 |

Any other matrix (PAM40, PAM120, PAM200, a matrix file, a match/mismatch matrix) needs an
explicit reference model: `MsaOptions::ref_gaps` / `gap_search(.., ref_gaps,
..)`, `--ref-gaps OPEN,EXTEND` on the CLI. Without one, a grid search is
`InvalidInput("no reference gap model for matrix NAME; pass ref_gaps
(--ref-gaps OPEN,EXTEND)")`. An explicit model wins over the table. The
other MSA deviations (1–7) are documented in the rustdoc of the functions
they concern (`gap_search`, `sp_score`, `fft_band`, `refine`).
