# Output formats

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
escaped.

## Full DP matrix text (`write_full_matrix_tsv`)

The H layer of cells `(0..=m) x (0..=n)`, one line per row, cells tab
separated, no header, in reported units (internal / 4) printed with the
shortest round-trip `f64` Display (`-2.5`, `3`). Only when
`(m+1)(n+1) <= 4 000 000`; otherwise `InvalidInput`. Deviation from upstream
`writeRawDPMatrix` (`src/main.cpp` 422-439): tab instead of `setw(5)` plus
space, and reported units instead of integer scores. Assembled by
`assemble_h`, which recomputes every tile from the checkpoint store.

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
