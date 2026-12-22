//! Helpers shared by `align` and `msa`: errors and exit codes, the clock,
//! matrices, inputs, checkpoint stores and writing the outputs.

use std::collections::BTreeMap;
use std::fmt;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::{SystemTime, UNIX_EPOCH};

use alignwave_core::bundle::{
    write_outdir, BundleContents, BundleOptions, Environment, RunStore, RunStores,
};
use alignwave_core::{
    default_matrix, parse_fasta, Alphabet, AwError, CheckpointStore, DirStore, SeqRecord,
    SubstMatrix, Warning,
};

use crate::args::RunArgs;
use crate::progress::Reporter;

/// The page served at `/` and written as every bundle's `viewer.html`
/// (`web/dist/index.html`, or a stub; see `build.rs`).
pub const VIEWER_HTML: &[u8] = include_bytes!(concat!(env!("OUT_DIR"), "/index.html"));
/// `git rev-parse --short HEAD` at build time, or `unknown`.
pub const GIT_HASH: &str = env!("ALIGNWAVE_GIT_HASH");

/// A failed command: `Usage` exits 2, `Runtime` exits 1.
#[derive(Debug)]
pub enum CliError {
    Usage(String),
    Runtime(String),
}

impl CliError {
    pub fn code(&self) -> i32 {
        match self {
            CliError::Usage(_) => 2,
            CliError::Runtime(_) => 1,
        }
    }
}

impl fmt::Display for CliError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            CliError::Usage(m) | CliError::Runtime(m) => f.write_str(m),
        }
    }
}

/// Core errors met while running are runtime errors, printed verbatim.
impl From<AwError> for CliError {
    fn from(e: AwError) -> CliError {
        CliError::Runtime(e.to_string())
    }
}

pub type CliResult<T> = std::result::Result<T, CliError>;

/// The current UTC time as `(RFC 3339, compact)`, e.g.
/// `("2026-12-22T10:15:00Z", "20261222T101500Z")`.
pub fn utc_now() -> (String, String) {
    let secs = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0);
    utc_strings(secs)
}

/// [`utc_now`] for `secs` since the Unix epoch (proleptic Gregorian).
pub fn utc_strings(secs: i64) -> (String, String) {
    let (days, rem) = (secs.div_euclid(86_400), secs.rem_euclid(86_400));
    let (hh, mm, ss) = (rem / 3600, rem % 3600 / 60, rem % 60);
    // Howard Hinnant's civil_from_days.
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    (
        format!("{y:04}-{m:02}-{d:02}T{hh:02}:{mm:02}:{ss:02}Z"),
        format!("{y:04}{m:02}{d:02}T{hh:02}{mm:02}{ss:02}Z"),
    )
}

/// The command line as typed: argv joined by spaces, an argument with
/// whitespace or quotes (or an empty one) in single quotes.
pub fn command_line() -> String {
    std::env::args_os()
        .map(|a| {
            let s = a.to_string_lossy().into_owned();
            if s.is_empty()
                || s.chars()
                    .any(|c| c.is_whitespace() || c == '\'' || c == '"')
            {
                format!("'{}'", s.replace('\'', "'\\''"))
            } else {
                s
            }
        })
        .collect::<Vec<_>>()
        .join(" ")
}

/// `--matrix`: a built-in name (case-insensitive) first, else a matrix file
/// in NCBI format (named after the file); none given: the alphabet's
/// default. An unknown name that is not a file is a usage error with the
/// core's message (it names the value and lists the built-ins); a file that
/// cannot be read or parsed is a runtime error.
pub fn load_matrix(spec: Option<&str>, alpha: Alphabet) -> CliResult<SubstMatrix> {
    let Some(spec) = spec else {
        return Ok(SubstMatrix::builtin(default_matrix(alpha))?);
    };
    match SubstMatrix::builtin(spec) {
        Ok(m) => Ok(m),
        Err(e) => {
            let p = Path::new(spec);
            if !p.is_file() {
                return Err(CliError::Usage(format!(
                    "--matrix: {e} (and no file '{spec}')"
                )));
            }
            let text = std::fs::read_to_string(p)
                .map_err(|err| CliError::Runtime(format!("cannot read '{spec}': {err}")))?;
            let name = p
                .file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_else(|| spec.to_string());
            Ok(SubstMatrix::from_ncbi(&name, &text)?)
        }
    }
}

/// One input file: its records (ids made unique), warnings and raw bytes.
pub struct InputFile {
    pub name: String,
    pub records: Vec<SeqRecord>,
    pub warnings: Vec<Warning>,
    pub bytes: Vec<u8>,
}

/// Read a FASTA file (plain or gzip, by magic bytes) once: the records are
/// parsed from the same bytes that are hashed into the manifest. A file that
/// cannot be read or holds no record is a runtime error naming the path.
pub fn read_input(path: &Path) -> CliResult<InputFile> {
    let name = path.display().to_string();
    let fail = |e: &dyn fmt::Display| CliError::Runtime(format!("cannot read '{name}': {e}"));
    let bytes = std::fs::read(path).map_err(|e| fail(&e))?;
    let parsed = if bytes.starts_with(&[0x1f, 0x8b]) {
        let mut plain = Vec::new();
        flate2::read::MultiGzDecoder::new(&bytes[..])
            .read_to_end(&mut plain)
            .map_err(|e| fail(&e))?;
        parse_fasta(&plain, &name)
    } else {
        parse_fasta(&bytes, &name)
    };
    let (mut records, mut warnings) = parsed.map_err(|e| fail(&e))?;
    if records.is_empty() {
        return Err(CliError::Runtime(format!("'{name}' holds no FASTA record")));
    }
    alignwave_core::make_ids_unique(&mut records, &mut warnings);
    Ok(InputFile {
        name,
        records,
        warnings,
        bytes,
    })
}

/// `(name, bytes)` of each distinct input file for [`BundleOptions`]: a file
/// given twice (same canonical path) is listed once.
pub fn input_files(files: &[&InputFile]) -> Vec<(String, Vec<u8>)> {
    let mut seen: Vec<PathBuf> = Vec::new();
    let mut out = Vec::new();
    for f in files {
        let canon = std::fs::canonicalize(&f.name).unwrap_or_else(|_| PathBuf::from(&f.name));
        if seen.contains(&canon) {
            continue;
        }
        seen.push(canon);
        out.push((f.name.clone(), f.bytes.clone()));
    }
    out
}

/// Start the global rayon pool now, before any parallel work, so a pool
/// that cannot start (thread or address-space limits) is a runtime error
/// (exit 1) instead of a panic (exit 101) inside the first `par_iter`:
/// `--threads N` threads, else rayon's default. (rayon's global pool can be
/// set up once only, so there is no fallback to fewer threads here; the
/// message suggests `--threads`.)
pub fn install_threads(n: Option<u64>) -> CliResult<()> {
    let mut b = rayon::ThreadPoolBuilder::new();
    if let Some(n) = n {
        b = b.num_threads(n as usize);
    }
    b.build_global().map_err(|e| match n {
        Some(n) => CliError::Runtime(format!("cannot start {n} threads: {e}")),
        None => CliError::Runtime(format!(
            "cannot start the thread pool ({} threads): {e}; try a smaller --threads",
            std::thread::available_parallelism().map_or(1, |p| p.get())
        )),
    })
}

/// Checkpoint stores of one run: a [`DirStore`] per requested run id in a
/// scratch directory (deleted on drop), so tiles never sit in memory.
pub struct Stores {
    dir: tempfile::TempDir,
    runs: Mutex<Vec<(String, PathBuf)>>,
}

impl Stores {
    pub fn new() -> CliResult<Stores> {
        let dir = tempfile::Builder::new()
            .prefix("alignwave-dp-")
            .tempdir()
            .map_err(|e| CliError::Runtime(format!("cannot create a scratch directory: {e}")))?;
        Ok(Stores {
            dir,
            runs: Mutex::new(Vec::new()),
        })
    }

    /// The store of run `id`: `<scratch>/<k>` for the k-th request (run ids
    /// are never used as paths).
    pub fn store_for(&self, id: &str) -> alignwave_core::Result<Box<dyn CheckpointStore>> {
        let mut runs = self.runs.lock().unwrap_or_else(|p| p.into_inner());
        let path = self.dir.path().join(runs.len().to_string());
        let store = DirStore::new(path.clone())?;
        runs.push((id.to_string(), path));
        Ok(Box::new(store))
    }

    pub fn run_stores(&self) -> RunStores<'static> {
        let mut s = RunStores::new();
        for (id, path) in self.runs.lock().unwrap_or_else(|p| p.into_inner()).iter() {
            s.insert(id, RunStore::Dir(path.clone()));
        }
        s
    }
}

/// Where the results go: `--bundle` and/or `--outdir`, or by default
/// `./alignwave-<UTC timestamp>.awb`.
pub struct Outputs {
    pub bundle: Option<PathBuf>,
    pub outdir: Option<PathBuf>,
}

impl Outputs {
    pub fn resolve(run: &RunArgs, compact_utc: &str) -> Outputs {
        let bundle = match (&run.bundle, &run.outdir) {
            (None, None) => Some(PathBuf::from(format!("alignwave-{compact_utc}.awb"))),
            (b, _) => b.clone(),
        };
        Outputs {
            bundle,
            outdir: run.outdir.clone(),
        }
    }

    /// The bundle file name for the submission XML: the `--bundle` file
    /// name, or empty without one (the core then writes `result.awb` as the
    /// XML's `outputLocation` and `result` as its `jobId`).
    pub fn bundle_name(&self) -> String {
        self.bundle
            .as_ref()
            .and_then(|p| p.file_name())
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default()
    }

    /// Write every output; print where to stdout afterwards.
    pub fn write(&self, contents: &mut BundleContents, rep: &Reporter) -> CliResult<Vec<String>> {
        contents.manifest.git_hash = GIT_HASH.to_string();
        let n = u64::from(self.bundle.is_some()) + u64::from(self.outdir.is_some());
        rep.stage("cli.write", "bundle write", n, || {
            let mut done = Vec::new();
            if let Some(p) = &self.bundle {
                contents.write_bundle(p).map_err(|e| {
                    CliError::Runtime(format!("cannot write bundle '{}': {e}", p.display()))
                })?;
                done.push(format!("bundle: {}", p.display()));
            }
            if let Some(d) = &self.outdir {
                write_outdir(contents, d).map_err(|e| {
                    CliError::Runtime(format!("cannot write outdir '{}': {e}", d.display()))
                })?;
                done.push(format!("outdir: {}", d.display()));
            }
            Ok(done)
        })
    }
}

/// [`BundleOptions`] for a run.
pub fn bundle_options(
    run: &RunArgs,
    created_utc: &str,
    input_files: Vec<(String, Vec<u8>)>,
    input_warnings: Vec<Warning>,
    timings_ms: BTreeMap<String, u64>,
    bundle_name: String,
) -> BundleOptions {
    BundleOptions {
        png: run.png,
        no_inputs: run.no_inputs,
        created_utc: created_utc.to_string(),
        command: command_line(),
        input_files,
        input_warnings,
        timings_ms,
        viewer_html: VIEWER_HTML.to_vec(),
        bundle_name,
        // the rayon pool of --threads; `simd` comes from the results' kernels
        environment: Some(Environment::native()),
    }
}

/// Milliseconds since `t`.
pub fn ms_since(t: std::time::Instant) -> u64 {
    t.elapsed().as_millis() as u64
}

#[cfg(test)]
mod tests {
    use super::utc_strings;

    #[test]
    fn utc_formats() {
        assert_eq!(
            utc_strings(0),
            ("1970-01-01T00:00:00Z".into(), "19700101T000000Z".into())
        );
        // 2026-12-22T10:15:00Z
        assert_eq!(
            utc_strings(1_797_934_500),
            ("2026-12-22T10:15:00Z".into(), "20261222T101500Z".into())
        );
        // Leap day.
        assert_eq!(utc_strings(951_782_400).0, "2000-02-29T00:00:00Z");
    }
}
