//! `alignwave align`: one pair (or every pair with `--pair-all`) in one
//! mode or all four, into one bundle.

use std::collections::BTreeMap;
use std::io::Write;
use std::time::Instant;

use alignwave_core::bundle::{write_pairwise_bundle_pairs, PairResults};
use alignwave_core::{
    align, detect_alphabet, Alphabet, GapModel, Mode, PairwiseOptions, PairwiseResult, SeqRecord,
    Warning,
};

use crate::args::{AlignArgs, ALIGN_TILE};
use crate::color;
use crate::common::{
    bundle_options, input_files, install_threads, load_matrix, ms_since, read_input, utc_now,
    CliError, CliResult, Outputs, Stores,
};
use crate::progress::Reporter;

pub fn run(args: AlignArgs) -> CliResult<()> {
    let rep = Reporter::new(args.run.quiet, args.run.log_json);
    let modes = args.mode.modes();
    if args.hits > 1 && !modes.contains(&Mode::Local) {
        return Err(CliError::Usage(
            "--hits above 1 needs local mode (local or all)".into(),
        ));
    }
    let gaps = GapModel::new(args.gap_open, args.gap_extend)
        .map_err(|e| CliError::Usage(format!("--gap-open/--gap-extend: {e}")))?;
    install_threads(args.run.threads)?;
    let (created, compact) = utc_now();

    let t_read = Instant::now();
    let (q, t) = rep.stage("cli.read", "read inputs", 2, || {
        Ok::<_, CliError>((read_input(&args.query)?, read_input(&args.target)?))
    })?;
    let read_ms = ms_since(t_read);

    let mut input_warnings: Vec<Warning> = Vec::new();
    input_warnings.extend(q.warnings.iter().cloned());
    input_warnings.extend(t.warnings.iter().cloned());
    let (queries, targets): (&[SeqRecord], &[SeqRecord]) = if args.pair_all {
        (&q.records, &t.records)
    } else {
        for f in [&q, &t] {
            if f.records.len() > 1 {
                let rest: Vec<&str> = f.records[1..].iter().map(|r| r.id.as_str()).collect();
                input_warnings.push(Warning {
                    code: "ignored_records",
                    message: format!(
                        "{}: only the first record '{}' is aligned (use --pair-all for every pair); ignored {} record(s): {}",
                        f.name,
                        f.records[0].id,
                        rest.len(),
                        rest.join(", ")
                    ),
                });
            }
        }
        (&q.records[..1], &t.records[..1])
    };
    for w in &input_warnings {
        rep.warn(w.code, &w.message);
    }

    let alphabet: Alphabet = match args.alphabet {
        Some(a) => a.into(),
        None => {
            let all: Vec<u8> = queries
                .iter()
                .chain(targets)
                .flat_map(|r| r.seq.iter().copied())
                .collect();
            detect_alphabet(&all)
        }
    };
    let matrix = load_matrix(args.matrix.as_deref(), alphabet)?;
    let base = PairwiseOptions {
        mode: modes[0],
        matrix,
        gaps,
        tile: args.run.tile.map_or(ALIGN_TILE, |t| t as usize),
        kernel: args.run.kernel.into(),
        playback: !args.run.no_playback,
        anchoring: args.anchor.into(),
        local_hits: 1,
    };

    let stores = Stores::new()?;
    let t_align = Instant::now();
    let mut pairs: Vec<(&SeqRecord, &SeqRecord, Vec<PairwiseResult>)> = Vec::new();
    for a in queries {
        for b in targets {
            let mut results = Vec::new();
            for &mode in &modes {
                let o = PairwiseOptions {
                    mode,
                    local_hits: if mode == Mode::Local {
                        args.hits as usize
                    } else {
                        1
                    },
                    ..base.clone()
                };
                let store_for = |id: &str| {
                    if o.playback {
                        stores.store_for(id)
                    } else {
                        // Without playback the store is dropped unused.
                        Ok(Box::new(alignwave_core::MemStore::new())
                            as Box<dyn alignwave_core::CheckpointStore>)
                    }
                };
                results.push(align(a, b, &o, &store_for, rep.sink())?);
            }
            pairs.push((a, b, results));
        }
    }
    let align_ms = ms_since(t_align);

    let outputs = Outputs::resolve(&args.run, &compact);
    let timings = BTreeMap::from([
        ("read".to_string(), read_ms),
        ("align".to_string(), align_ms),
    ]);
    let bo = bundle_options(
        &args.run,
        &created,
        input_files(&[&q, &t]),
        input_warnings,
        timings,
        outputs.bundle_name(),
    );
    let run_stores = stores.run_stores();
    // The manifest records the requested hits (they apply to local mode).
    let base = PairwiseOptions {
        local_hits: args.hits as usize,
        ..base
    };
    let pr: Vec<PairResults> = pairs
        .iter()
        .map(|(a, b, results)| PairResults { a, b, results })
        .collect();
    let mut contents = rep.stage("cli.assemble", "plots and reports", 1, || {
        write_pairwise_bundle_pairs(&pr, &base, &run_stores, &bo)
    })?;
    // The manifest lists the input warnings (printed above) first, then the
    // results' and the bundle's.
    rep.warn_all(&contents.manifest.warnings[bo.input_warnings.len()..]);
    let written = outputs.write(&mut contents, &rep)?;

    let mut out = color::stdout(args.run.no_color);
    let io = |e: std::io::Error| CliError::Runtime(format!("cannot write to stdout: {e}"));
    for (a, b, results) in &pairs {
        for r in results {
            if !args.run.quiet {
                writeln!(out, "# {} ({})", r.run_id, r.mode.name()).map_err(io)?;
                color::write_pair(&mut out, r, (&a.id, &b.id), args.run.width as usize)
                    .map_err(io)?;
            }
            let s = &r.stats;
            writeln!(
                out,
                "{:<10} {}  score {}  length {}  identity {:.2}%  similarity {:.2}%  gaps {}",
                r.mode.name(),
                r.run_id,
                r.score,
                s.length,
                s.identity_pct,
                s.similarity_pct,
                s.gaps
            )
            .map_err(io)?;
        }
    }
    for line in written {
        writeln!(out, "{line}").map_err(io)?;
    }
    Ok(())
}
