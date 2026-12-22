//! `alignwave msa`: every record of the given FASTA files into one MSA.

use std::collections::BTreeMap;
use std::io::Write;
use std::time::Instant;

use alignwave_core::bundle::write_msa_bundle;
use alignwave_core::msa::{run_msa, MsaOptions};
use alignwave_core::{detect_alphabet, from_units, make_ids_unique, GapModel, SeqRecord};

use crate::args::{MsaArgs, MSA_DEFAULT_TILE};
use crate::color;
use crate::common::{
    bundle_options, input_files, install_threads, load_matrix, ms_since, read_input, utc_now,
    CliError, CliResult, InputFile, Outputs, Stores,
};
use crate::progress::Reporter;

pub fn run(args: MsaArgs) -> CliResult<()> {
    let rep = Reporter::new(args.run.quiet, args.run.log_json);
    let gaps = match (args.gap_open, args.gap_extend) {
        (Some(o), Some(e)) => Some(
            GapModel::new(o, e)
                .map_err(|err| CliError::Usage(format!("--gap-open/--gap-extend: {err}")))?,
        ),
        _ => None,
    };
    install_threads(args.run.threads)?;
    let (created, compact) = utc_now();

    let t_read = Instant::now();
    let files: Vec<InputFile> =
        rep.stage("cli.read", "read inputs", args.fasta.len() as u64, || {
            args.fasta
                .iter()
                .map(|p| read_input(p))
                .collect::<CliResult<_>>()
        })?;
    let read_ms = ms_since(t_read);

    let mut warnings = Vec::new();
    let mut seqs: Vec<SeqRecord> = Vec::new();
    for f in &files {
        warnings.extend(f.warnings.iter().cloned());
        seqs.extend(f.records.iter().cloned());
    }
    // Ids are unique per file; records of different files may still clash.
    make_ids_unique(&mut seqs, &mut warnings);
    for w in &warnings {
        rep.warn(w.code, &w.message);
    }

    let alphabet = match args.alphabet {
        Some(a) => a.into(),
        None => {
            let all: Vec<u8> = seqs.iter().flat_map(|r| r.seq.iter().copied()).collect();
            detect_alphabet(&all)
        }
    };
    let mut opts = MsaOptions::new(alphabet)?;
    opts.matrix = load_matrix(args.matrix.as_deref(), alphabet)?;
    opts.gaps = gaps;
    opts.ref_gaps = args.ref_gaps;
    opts.tree = args.tree.into();
    opts.builders = args.builder.builders();
    opts.refine_rounds = args.refine_rounds;
    opts.refine_iters = args.refine_iters;
    opts.seed = args.seed;
    opts.tile = args.run.tile.map_or(MSA_DEFAULT_TILE, |t| t as usize);
    opts.kernel = args.run.kernel.into();
    opts.playback = !args.run.no_playback;

    let stores = Stores::new()?;
    let t_msa = Instant::now();
    let store_for = |id: &str| {
        if opts.playback {
            stores.store_for(id)
        } else {
            Ok(Box::new(alignwave_core::MemStore::new())
                as Box<dyn alignwave_core::CheckpointStore>)
        }
    };
    let r = run_msa(seqs, &opts, &store_for, rep.sink())?;
    let msa_ms = ms_since(t_msa);
    for w in &r.warnings {
        rep.warn(w.code, &w.message);
    }

    let outputs = Outputs::resolve(&args.run, &compact);
    let timings = BTreeMap::from([("read".to_string(), read_ms), ("msa".to_string(), msa_ms)]);
    let refs: Vec<&InputFile> = files.iter().collect();
    let bo = bundle_options(
        &args.run,
        &created,
        input_files(&refs),
        warnings,
        timings,
        outputs.bundle_name(),
    );
    let run_stores = stores.run_stores();
    let mut contents = rep.stage("cli.assemble", "plots and reports", 1, || {
        write_msa_bundle(&r, &opts, &run_stores, &bo)
    })?;
    // The manifest lists the input and driver warnings (printed above)
    // first, then the bundle's.
    rep.warn_all(&contents.manifest.warnings[bo.input_warnings.len() + r.warnings.len()..]);
    let written = outputs.write(&mut contents, &rep)?;

    let mut out = color::stdout(args.run.no_color);
    let io = |e: std::io::Error| CliError::Runtime(format!("cannot write to stdout: {e}"));
    if !args.run.quiet {
        color::write_msa(&mut out, &r.msa, args.run.width as usize).map_err(io)?;
    }
    let sp = r
        .builder_scores
        .iter()
        .map(|(b, s)| format!("{} {}", b.name(), from_units(*s)))
        .collect::<Vec<_>>()
        .join(", ");
    writeln!(
        out,
        "msa: {} sequences, {} columns; builder {} (SP: {sp}); gaps open {} extend {} ({}); refinement SP {:?}",
        r.msa.nseq(),
        r.msa.len(),
        r.chosen.name(),
        from_units(r.gaps.open as i64),
        from_units(r.gaps.extend as i64),
        if r.grid.is_some() { "grid search" } else { "given" },
        r.refine_trace.iter().map(|s| from_units(*s)).collect::<Vec<_>>()
    )
    .map_err(io)?;
    for line in written {
        writeln!(out, "{line}").map_err(io)?;
    }
    Ok(())
}
