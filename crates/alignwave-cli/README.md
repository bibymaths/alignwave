# alignwave-cli

The `alignwave` command: pairwise and multiple sequence alignment from the
command line, with the browser app built in. Part of
[alignwave](https://github.com/bibymaths/alignwave).

```sh
cargo install alignwave-cli        # Rust >= 1.90; or download a binary from the GitHub release
```

```sh
alignwave align global a.fasta b.fasta --bundle pair.awb      # also local, semiglobal, lcs, all
alignwave msa s1.fasta s2.fasta s3.fasta --bundle msa.awb    # gap penalties from a grid search
alignwave view msa.awb                                       # open a bundle in the browser app
alignwave serve                                              # the browser app on localhost
```

Every run can write an `.awb` bundle (a zip with the alignment, statistics,
plots, the DP data for playback and a manifest of inputs, options, seed and
warnings). Gaps: the first residue of a gap costs `--gap-open`, each further
residue `--gap-extend` (pairwise default -5 / -1).

All commands and options: [docs/cli.md](https://github.com/bibymaths/alignwave/blob/main/docs/cli.md), or
`alignwave <command> --help`.

Licence: MIT.
