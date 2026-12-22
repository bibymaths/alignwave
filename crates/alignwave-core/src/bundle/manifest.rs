//! `manifest.json`: what ran, on what, with which options.

use std::collections::BTreeMap;
use std::io::Read;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::io::parse_fasta;
use crate::{AwError, Result, Warning, SCALE};

/// The bundle format version this crate writes and reads.
pub const FORMAT_VERSION: u32 = 1;

/// `manifest.json` (see `docs/formats.md`, "Result bundle"). Field names
/// are the JSON keys, snake_case, and are stable within a format version;
/// a reader ignores keys it does not know.
///
/// Fields that need a clock or version control are supplied by the caller
/// (`created_utc`, `command`); core never reads the clock.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Manifest {
    /// [`FORMAT_VERSION`] (1).
    pub format_version: u32,
    /// The crate version that wrote the bundle.
    pub tool_version: String,
    /// `ALIGNWAVE_GIT_HASH` at build time, or `"unknown"`.
    pub git_hash: String,
    /// Creation time as given by the caller (ISO 8601 UTC by convention).
    pub created_utc: String,
    /// The command line (or the browser's equivalent), as given.
    pub command: String,
    /// The run options, as JSON (see `docs/formats.md`).
    pub options: serde_json::Value,
    /// Every seed a randomised step used (MSA refinement); empty for
    /// pairwise runs, which have no random step.
    pub seeds: Vec<u64>,
    /// Internal score units per reported unit: always [`SCALE`] (4).
    pub score_scale: i32,
    /// One entry per input file, in the order given.
    pub inputs: Vec<InputEntry>,
    /// Input warnings, then each result's, then the bundle's own.
    pub warnings: Vec<ManifestWarning>,
    /// Stage timings in milliseconds, as given by the caller.
    pub timings_ms: BTreeMap<String, u64>,
    /// The resolved kernel that ran (`scalar`, `avx2`, `neon`, `simd128`);
    /// several, comma-separated, if the results differ.
    pub kernel: String,
    /// Every DP run of the bundle, in result order.
    pub runs: Vec<RunEntry>,
    /// Where the run ran (see [`Environment`]); absent in bundles written
    /// before it was added, which still open.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub environment: Option<Environment>,
}

/// The `environment` object of `manifest.json`: what the machine that ran
/// the alignment offered. Every key is optional and a writer leaves out
/// what does not apply: native (CLI, Python) bundles have `workers` and
/// `simd`, browser bundles all four.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Environment {
    /// Browser only: the page was cross-origin isolated
    /// (`crossOriginIsolated`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cross_origin_isolated: Option<bool>,
    /// Browser only: tiles were kept in the origin private file system
    /// (otherwise in memory).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub opfs: Option<bool>,
    /// Tile workers (browser) or worker threads (native: the rayon pool).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub workers: Option<u32>,
    /// A SIMD kernel ran (`avx2`, `neon` or `simd128`, not `scalar`): see
    /// the manifest's `kernel`. Filled from the results' kernels when the
    /// writer's caller leaves it out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub simd: Option<bool>,
}

impl Environment {
    /// The environment of a native run: `workers` is the current rayon
    /// pool's thread count (1 without feature `native`); `simd` is left to
    /// the bundle writer, which takes it from the results' kernels.
    pub fn native() -> Environment {
        #[cfg(feature = "native")]
        let workers = rayon::current_num_threads();
        #[cfg(not(feature = "native"))]
        let workers = 1usize;
        Environment {
            workers: Some(u32::try_from(workers).unwrap_or(u32::MAX)),
            ..Environment::default()
        }
    }
}

/// One input file: its name as given, the sha256 of its bytes (lower-case
/// hex, over the bytes as read, gzip included) and its FASTA record count.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct InputEntry {
    pub file: String,
    pub sha256: String,
    pub records: usize,
}

/// A [`Warning`] as stored in the manifest. `run_id` names the result the
/// warning belongs to (omitted for input and whole-bundle warnings).
///
/// A separate type because [`Warning::code`] is `&'static str`, which a
/// manifest read back from JSON cannot provide.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ManifestWarning {
    pub code: String,
    pub message: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub run_id: Option<String>,
}

impl ManifestWarning {
    /// `w`, attributed to `run_id`.
    pub fn from_warning(w: &Warning, run_id: Option<&str>) -> ManifestWarning {
        ManifestWarning {
            code: w.code.to_string(),
            message: w.message.clone(),
            run_id: run_id.map(str::to_string),
        }
    }
}

/// One DP run: a pairwise run (`kind` `"pair"`), an anchored run's window
/// (`"window"`) or an MSA merge (`"merge"`). `m` x `n` is the DP's size,
/// `tile` its tile side and `mode` its mode name (`global`, `local`,
/// `semiglobal`, `lcs`). Its tiles, if the bundle has them, are under
/// [`super::run_path`]`(run_id)`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RunEntry {
    pub run_id: String,
    pub kind: String,
    pub m: usize,
    pub n: usize,
    pub tile: usize,
    pub mode: String,
}

impl Manifest {
    /// An empty manifest: version fields filled in, `options` `{}`,
    /// everything else empty.
    pub fn new(command: &str, created_utc: &str) -> Manifest {
        Manifest {
            format_version: FORMAT_VERSION,
            tool_version: env!("CARGO_PKG_VERSION").to_string(),
            git_hash: option_env!("ALIGNWAVE_GIT_HASH")
                .unwrap_or("unknown")
                .to_string(),
            created_utc: created_utc.to_string(),
            command: command.to_string(),
            options: serde_json::Value::Object(Default::default()),
            seeds: Vec::new(),
            score_scale: SCALE,
            inputs: Vec::new(),
            warnings: Vec::new(),
            timings_ms: BTreeMap::new(),
            kernel: String::new(),
            runs: Vec::new(),
            environment: None,
        }
    }

    /// Pretty-printed JSON with a final newline.
    pub fn to_json(&self) -> Result<Vec<u8>> {
        let mut v = serde_json::to_vec_pretty(self)
            .map_err(|e| AwError::InvalidInput(format!("manifest: {e}")))?;
        v.push(b'\n');
        Ok(v)
    }

    /// Parse `manifest.json`. Malformed JSON is [`AwError::InvalidInput`];
    /// a `format_version` other than [`FORMAT_VERSION`] is
    /// [`AwError::Unsupported`].
    pub fn from_json(bytes: &[u8]) -> Result<Manifest> {
        let v: serde_json::Value = serde_json::from_slice(bytes)
            .map_err(|e| AwError::InvalidInput(format!("manifest.json: {e}")))?;
        match v.get("format_version").and_then(|x| x.as_u64()) {
            Some(1) => {}
            Some(other) => {
                return Err(AwError::Unsupported(format!(
                    "bundle format version {other} (this reader knows {FORMAT_VERSION})"
                )))
            }
            None => {
                return Err(AwError::InvalidInput(
                    "manifest.json: no format_version".into(),
                ))
            }
        }
        serde_json::from_value(v).map_err(|e| AwError::InvalidInput(format!("manifest.json: {e}")))
    }
}

impl InputEntry {
    /// The entry of input file `name` with contents `bytes` (plain or
    /// gzip FASTA). Errors: a gzip stream that does not decode, or FASTA
    /// that does not parse.
    pub fn from_bytes(name: &str, bytes: &[u8]) -> Result<InputEntry> {
        let sha256 = Sha256::digest(bytes)
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        let records = if bytes.starts_with(&[0x1f, 0x8b]) {
            let mut out = Vec::new();
            flate2::read::MultiGzDecoder::new(bytes).read_to_end(&mut out)?;
            parse_fasta(&out, name)?.0.len()
        } else {
            parse_fasta(bytes, name)?.0.len()
        };
        Ok(InputEntry {
            file: name.to_string(),
            sha256,
            records,
        })
    }
}
