//! JS <-> Rust conversions shared by every export: errors, records,
//! options, matrices, warnings, progress and the JS callback slots.

use std::cell::RefCell;
use std::collections::HashMap;
use std::io::Read;

use alignwave_core::msa::{Builder, GapGrid, MsaOptions, TreeMethod};
use alignwave_core::{
    default_matrix, detect_alphabet, from_units, make_ids_unique, parse_fasta, Alphabet,
    AnchorPolicy, AwError, GapModel, KernelKind, Mode, Op, PairwiseOptions, Path, ProgressEvent,
    ProgressSink, Result, SeqRecord, SubstMatrix, Warning,
};
use js_sys::{Array, Function, Reflect, Uint8Array};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use wasm_bindgen::prelude::*;
use wasm_bindgen::JsCast;

/// An [`AwError`] as the JS `Error` every export throws.
pub(crate) fn err(e: AwError) -> JsError {
    JsError::new(&e.to_string())
}

pub(crate) fn invalid(msg: impl Into<String>) -> AwError {
    AwError::InvalidInput(msg.into())
}

/// `v` as a plain JS value: objects for structs and maps, numbers for
/// integers.
pub(crate) fn to_js<T: Serialize + ?Sized>(v: &T) -> Result<JsValue> {
    v.serialize(&serde_wasm_bindgen::Serializer::json_compatible())
        .map_err(|e| invalid(format!("cannot convert result to JS: {e}")))
}

pub(crate) fn from_js<T: for<'de> Deserialize<'de>>(v: JsValue, what: &str) -> Result<T> {
    serde_wasm_bindgen::from_value(v).map_err(|e| invalid(format!("{what}: {e}")))
}

/// Set `key` of the object `o`.
pub(crate) fn set(o: &JsValue, key: &str, v: &JsValue) {
    // Reflect.set on a plain object cannot fail.
    let _ = Reflect::set(o, &JsValue::from_str(key), v);
}

pub(crate) fn get(o: &JsValue, key: &str) -> JsValue {
    if !o.is_object() {
        return JsValue::UNDEFINED;
    }
    Reflect::get(o, &JsValue::from_str(key)).unwrap_or(JsValue::UNDEFINED)
}

/// Bytes of a `Uint8Array` or of an array of numbers.
pub(crate) fn bytes_of(v: &JsValue, what: &str) -> Result<Vec<u8>> {
    if let Some(u) = v.dyn_ref::<Uint8Array>() {
        return Ok(u.to_vec());
    }
    if Array::is_array(v) {
        return from_js::<Vec<u8>>(v.clone(), what);
    }
    Err(invalid(format!("{what} must be a Uint8Array")))
}

/// A JS-side sequence record (as `parse_inputs` returns it; only `id` and
/// `seq` are required).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub(crate) struct RecordIn {
    pub id: String,
    pub seq: String,
    #[serde(default)]
    pub description: String,
    #[serde(default)]
    pub original_header: String,
    #[serde(default)]
    pub source_file: String,
}

impl RecordIn {
    pub(crate) fn to_record(&self) -> SeqRecord {
        SeqRecord {
            id: self.id.clone(),
            description: self.description.clone(),
            original_header: if self.original_header.is_empty() {
                self.id.clone()
            } else {
                self.original_header.clone()
            },
            seq: self.seq.as_bytes().to_vec(),
            source_file: self.source_file.clone(),
        }
    }
}

pub(crate) fn parse_record(v: JsValue, what: &str) -> Result<RecordIn> {
    from_js(v, what)
}

pub(crate) fn parse_records(v: JsValue) -> Result<Vec<SeqRecord>> {
    let recs: Vec<RecordIn> = from_js(v, "records")?;
    Ok(recs.iter().map(RecordIn::to_record).collect())
}

pub(crate) fn alphabet_name(a: Alphabet) -> &'static str {
    match a {
        Alphabet::Dna => "dna",
        Alphabet::Rna => "rna",
        Alphabet::Protein => "protein",
    }
}

fn parse_alphabet(s: &str) -> Result<Alphabet> {
    match s.to_ascii_lowercase().as_str() {
        "dna" => Ok(Alphabet::Dna),
        "rna" => Ok(Alphabet::Rna),
        "protein" => Ok(Alphabet::Protein),
        _ => Err(invalid(format!(
            "unknown alphabet '{s}' (dna, rna or protein)"
        ))),
    }
}

/// The alphabet option, or the one detected over `seqs` (as the CLI does).
fn alphabet_for(opt: &Option<String>, seqs: &[&SeqRecord]) -> Result<Alphabet> {
    match opt {
        Some(s) => parse_alphabet(s),
        None => {
            let all: Vec<u8> = seqs.iter().flat_map(|r| r.seq.iter().copied()).collect();
            Ok(detect_alphabet(&all))
        }
    }
}

pub(crate) fn parse_mode(s: &str) -> Result<Mode> {
    match s.to_ascii_lowercase().as_str() {
        "global" => Ok(Mode::Global),
        "local" => Ok(Mode::Local),
        "semiglobal" => Ok(Mode::SemiGlobal),
        "lcs" => Ok(Mode::Lcs),
        _ => Err(invalid(format!(
            "unknown mode '{s}' (global, local, semiglobal or lcs)"
        ))),
    }
}

pub(crate) fn parse_kernel(s: &Option<String>) -> Result<KernelKind> {
    let k = match s.as_deref().map(str::to_ascii_lowercase).as_deref() {
        None | Some("auto") => KernelKind::Auto,
        Some("scalar") => KernelKind::Scalar,
        Some("simd128") => KernelKind::Simd128,
        Some("avx2") => KernelKind::Avx2,
        Some("neon") => KernelKind::Neon,
        Some(other) => return Err(invalid(format!("unknown kernel '{other}'"))),
    };
    // Unavailable kernels are refused here, before any work.
    k.resolve()?;
    Ok(k)
}

pub(crate) fn parse_builder(s: &str) -> Result<Builder> {
    match s.to_ascii_lowercase().as_str() {
        "progressive" => Ok(Builder::Progressive),
        "fft" | "fft_banded" | "fftbanded" => Ok(Builder::FftBanded),
        "library" => Ok(Builder::Library),
        _ => Err(invalid(format!(
            "unknown builder '{s}' (progressive, fft or library)"
        ))),
    }
}

/// A substitution matrix: a built-in name, or `{name, text}` with the text
/// of an NCBI matrix file.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(untagged)]
pub(crate) enum MatrixSpec {
    Builtin(String),
    Ncbi { name: String, text: String },
}

pub(crate) fn matrix_from_spec(s: &MatrixSpec) -> Result<SubstMatrix> {
    match s {
        MatrixSpec::Builtin(n) => SubstMatrix::builtin(n),
        MatrixSpec::Ncbi { name, text } => SubstMatrix::from_ncbi(name, text),
    }
}

/// `{open, extend}` in reported units, from JS.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub(crate) struct GapsIn {
    pub open: f64,
    pub extend: f64,
}

fn gaps_from(open: Option<f64>, extend: Option<f64>, what: &str) -> Result<Option<GapModel>> {
    match (open, extend) {
        (Some(o), Some(e)) => GapModel::new(o, e).map(Some),
        (None, None) => Ok(None),
        _ => Err(invalid(format!(
            "{what}: give both gap_open and gap_extend, or neither"
        ))),
    }
}

/// `{open, extend}` in reported units.
pub(crate) fn gaps_json(g: GapModel) -> Value {
    json!({ "open": from_units(g.open as i64), "extend": from_units(g.extend as i64) })
}

/// [`gaps_json`] plus the quarter units.
pub(crate) fn gaps_full_json(g: GapModel) -> Value {
    json!({
        "open": from_units(g.open as i64), "extend": from_units(g.extend as i64),
        "open_units": g.open, "extend_units": g.extend,
    })
}

/// Options of a pairwise run (`plan_pairwise`, `align_pairwise`). Defaults
/// as the CLI's `align`: the alphabet's default matrix, gaps −5/−1, tile
/// 256, kernel auto, anchoring auto, one local hit.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub(crate) struct PairOpts {
    pub mode: String,
    #[serde(default)]
    pub matrix: Option<MatrixSpec>,
    #[serde(default)]
    pub alphabet: Option<String>,
    #[serde(default)]
    pub gap_open: Option<f64>,
    #[serde(default)]
    pub gap_extend: Option<f64>,
    #[serde(default)]
    pub tile: Option<usize>,
    #[serde(default)]
    pub kernel: Option<String>,
    #[serde(default)]
    pub anchoring: Option<String>,
    #[serde(default)]
    pub local_hits: Option<usize>,
}

impl PairOpts {
    pub(crate) fn to_options(&self, a: &SeqRecord, b: &SeqRecord) -> Result<PairwiseOptions> {
        let mode = parse_mode(&self.mode)?;
        let alpha = alphabet_for(&self.alphabet, &[a, b])?;
        let mut o = PairwiseOptions::defaults(alpha, mode);
        if let Some(m) = &self.matrix {
            o.matrix = matrix_from_spec(m)?;
        }
        if let Some(g) = gaps_from(self.gap_open, self.gap_extend, "pairwise options")? {
            o.gaps = g;
        }
        if let Some(t) = self.tile {
            o.tile = t;
        }
        o.kernel = parse_kernel(&self.kernel)?;
        o.anchoring = match self
            .anchoring
            .as_deref()
            .map(str::to_ascii_lowercase)
            .as_deref()
        {
            None | Some("auto") => AnchorPolicy::Auto,
            Some("off") => AnchorPolicy::Off,
            Some("force") => AnchorPolicy::Force,
            Some(x) => {
                return Err(invalid(format!(
                    "unknown anchoring '{x}' (auto, off, force)"
                )))
            }
        };
        o.local_hits = self.local_hits.unwrap_or(1);
        Ok(o)
    }
}

/// Options of an MSA (`plan_msa`). Defaults as the CLI's `msa` and
/// [`MsaOptions::new`]: gap search under the matrix's reference gaps,
/// UPGMA, all three builders, 3 x 10 refinement, seed 42, tile 64.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub(crate) struct MsaOpts {
    #[serde(default)]
    pub alphabet: Option<String>,
    #[serde(default)]
    pub matrix: Option<MatrixSpec>,
    #[serde(default)]
    pub gap_open: Option<f64>,
    #[serde(default)]
    pub gap_extend: Option<f64>,
    #[serde(default)]
    pub ref_gaps: Option<GapsIn>,
    #[serde(default)]
    pub tree: Option<String>,
    #[serde(default)]
    pub builders: Option<Vec<String>>,
    #[serde(default)]
    pub refine_rounds: Option<usize>,
    #[serde(default)]
    pub refine_iters: Option<usize>,
    #[serde(default)]
    pub seed: Option<u64>,
    #[serde(default)]
    pub tile: Option<usize>,
    #[serde(default)]
    pub kernel: Option<String>,
    #[serde(default)]
    pub playback: Option<bool>,
}

impl MsaOpts {
    pub(crate) fn to_options(&self, seqs: &[SeqRecord]) -> Result<MsaOptions> {
        let refs: Vec<&SeqRecord> = seqs.iter().collect();
        let alpha = alphabet_for(&self.alphabet, &refs)?;
        let mut o = MsaOptions::new(alpha)?;
        o.matrix = match &self.matrix {
            Some(m) => matrix_from_spec(m)?,
            None => SubstMatrix::builtin(default_matrix(alpha))?,
        };
        o.gaps = gaps_from(self.gap_open, self.gap_extend, "msa options")?;
        o.ref_gaps = self
            .ref_gaps
            .map(|g| GapModel::new(g.open, g.extend))
            .transpose()?;
        o.tree = match self.tree.as_deref().map(str::to_ascii_lowercase).as_deref() {
            None | Some("upgma") => TreeMethod::Upgma,
            Some("nj") => TreeMethod::Nj,
            Some(x) => return Err(invalid(format!("unknown tree '{x}' (upgma or nj)"))),
        };
        if let Some(bs) = &self.builders {
            o.builders = bs.iter().map(|b| parse_builder(b)).collect::<Result<_>>()?;
        }
        if let Some(r) = self.refine_rounds {
            o.refine_rounds = r;
        }
        if let Some(i) = self.refine_iters {
            o.refine_iters = i;
        }
        if let Some(s) = self.seed {
            o.seed = s;
        }
        if let Some(t) = self.tile {
            o.tile = t;
        }
        o.kernel = parse_kernel(&self.kernel)?;
        o.playback = self.playback.unwrap_or(true);
        Ok(o)
    }
}

pub(crate) fn warning_json(w: &Warning) -> Value {
    json!({ "code": w.code, "message": w.message })
}

pub(crate) fn warnings_json(ws: &[Warning]) -> Value {
    Value::Array(ws.iter().map(warning_json).collect())
}

/// Warning codes core emits, so that JS-supplied warnings map back to the
/// same `&'static str` without allocating.
const KNOWN_CODES: &[&str] = &[
    "invalid_utf8_header",
    "lowercase",
    "gap_in_input",
    "unknown_residue",
    "duplicate_id",
    "ignored_records",
    "gap_search",
    "refine_no_improvement",
    "anchored_alignment",
    "anchoring_fallback",
    "anchoring_unsupported_mode",
    "seed_kmers_filtered",
];

thread_local! {
    static CODES: RefCell<HashMap<String, &'static str>> = RefCell::new(HashMap::new());
}

/// A warning code as `&'static str`: a known code, or (once per distinct
/// code, so the memory is bounded by the codes seen) a leaked copy.
pub(crate) fn intern(code: &str) -> &'static str {
    if let Some(k) = KNOWN_CODES.iter().find(|k| **k == code) {
        return k;
    }
    CODES.with(|c| {
        *c.borrow_mut()
            .entry(code.to_string())
            .or_insert_with(|| Box::leak(code.to_string().into_boxed_str()))
    })
}

#[derive(Deserialize)]
pub(crate) struct WarningIn {
    code: String,
    message: String,
}

impl WarningIn {
    pub(crate) fn to_warning(&self) -> Warning {
        Warning {
            code: intern(&self.code),
            message: self.message.clone(),
        }
    }
}

pub(crate) fn ops_string(p: &Path) -> String {
    p.ops
        .iter()
        .map(|o| match o {
            Op::Diag => 'D',
            Op::Up => 'U',
            Op::Left => 'L',
        })
        .collect()
}

/// `{start: [i, j], end: [i, j], ops: "DUL..."}` (`D` diagonal, `U` up: a
/// residue of `a` against a gap, `L` left: a gap against a residue of `b`).
pub(crate) fn path_json(p: &Path) -> Value {
    json!({
        "start": [p.start.0, p.start.1],
        "end": [p.end.0, p.end.1],
        "ops": ops_string(p),
    })
}

/// A [`GapGrid`]: axes and ref gaps in reported units, scores in reported
/// units with `null` for points the grid skips.
pub(crate) fn grid_json(g: &GapGrid) -> Value {
    let table = |t: &Vec<Vec<i64>>| -> Value {
        Value::Array(
            t.iter()
                .map(|row| {
                    Value::Array(
                        row.iter()
                            .map(|&v| {
                                if v == i64::MIN {
                                    Value::Null
                                } else {
                                    json!(from_units(v))
                                }
                            })
                            .collect(),
                    )
                })
                .collect(),
        )
    };
    json!({
        "open": g.open, "extend": g.extend,
        "sp_ref": table(&g.sp_ref), "sp_self": table(&g.sp_self),
        "ref_gaps": gaps_json(g.ref_gaps),
    })
}

// ---------- parse_inputs ----------

pub(crate) fn parse_inputs(files: JsValue) -> Result<JsValue> {
    if !Array::is_array(&files) {
        return Err(invalid("files must be an array of {name, bytes}"));
    }
    let mut records: Vec<SeqRecord> = Vec::new();
    let mut warnings = Vec::new();
    for f in Array::from(&files).iter() {
        let name = get(&f, "name")
            .as_string()
            .ok_or_else(|| invalid("every file needs a string 'name'"))?;
        let bytes = bytes_of(&get(&f, "bytes"), &format!("{name}: bytes"))?;
        let fail = |e: &dyn std::fmt::Display| invalid(format!("cannot read '{name}': {e}"));
        let parsed = if bytes.starts_with(&[0x1f, 0x8b]) {
            let mut plain = Vec::new();
            flate2::read::MultiGzDecoder::new(&bytes[..])
                .read_to_end(&mut plain)
                .map_err(|e| fail(&e))?;
            parse_fasta(&plain, &name)
        } else {
            parse_fasta(&bytes, &name)
        };
        let (mut recs, mut ws) = parsed.map_err(|e| fail(&e))?;
        make_ids_unique(&mut recs, &mut ws);
        records.extend(recs);
        warnings.extend(ws);
    }
    // Ids are unique per file; records of different files may still clash.
    make_ids_unique(&mut records, &mut warnings);
    let all: Vec<u8> = records.iter().flat_map(|r| r.seq.iter().copied()).collect();
    let recs: Vec<Value> = records
        .iter()
        .map(|r| {
            json!({
                "id": r.id, "description": r.description,
                "original_header": r.original_header,
                "seq": String::from_utf8_lossy(&r.seq), "source_file": r.source_file,
                "length": r.seq.len(), "alphabet": alphabet_name(detect_alphabet(&r.seq)),
            })
        })
        .collect();
    to_js(&json!({
        "records": recs,
        "warnings": warnings_json(&warnings),
        "alphabet": alphabet_name(detect_alphabet(&all)),
    }))
}

// ---------- JS callbacks ----------

thread_local! {
    static PROGRESS: RefCell<Option<Function>> = const { RefCell::new(None) };
    static FETCH: RefCell<Option<Function>> = const { RefCell::new(None) };
}

/// Restores a callback slot when the call that set it ends.
pub(crate) struct SlotGuard {
    slot: &'static std::thread::LocalKey<RefCell<Option<Function>>>,
    prev: Option<Function>,
}

impl Drop for SlotGuard {
    fn drop(&mut self) {
        let prev = self.prev.take();
        self.slot.with(|s| *s.borrow_mut() = prev);
    }
}

fn set_slot(
    slot: &'static std::thread::LocalKey<RefCell<Option<Function>>>,
    f: Option<Function>,
) -> SlotGuard {
    let prev = slot.with(|s| s.replace(f));
    SlotGuard { slot, prev }
}

/// Route [`JsProgress`] events to `f` until the guard drops.
pub(crate) fn with_progress(f: Option<Function>) -> SlotGuard {
    set_slot(&PROGRESS, f)
}

/// Route [`call_fetch`] to `f` until the guard drops.
pub(crate) fn with_fetch(f: Function) -> SlotGuard {
    set_slot(&FETCH, Some(f))
}

/// Call the current `fetch_tile(ti, tj)` callback.
pub(crate) fn call_fetch(ti: usize, tj: usize) -> Result<JsValue> {
    let f = FETCH
        .with(|s| s.borrow().clone())
        .ok_or_else(|| AwError::Store("no fetch_tile callback".into()))?;
    f.call2(
        &JsValue::NULL,
        &JsValue::from(ti as u32),
        &JsValue::from(tj as u32),
    )
    .map_err(|e| {
        let msg = e
            .dyn_ref::<js_sys::Error>()
            .map(|x| String::from(x.message()))
            .or_else(|| e.as_string())
            .unwrap_or_else(|| "an exception".into());
        AwError::Store(format!("fetch_tile({ti},{tj}) threw: {msg}"))
    })
}

/// A [`ProgressSink`] that forwards every event to the current
/// `on_progress` callback as `{type: "stage_start", id, label, total}`,
/// `{type: "advance", id, n}` or `{type: "stage_end", id}`. Exceptions the
/// callback throws are ignored (progress never fails a run).
pub(crate) struct JsProgress;

impl ProgressSink for JsProgress {
    fn event(&self, e: ProgressEvent) {
        let Some(f) = PROGRESS.with(|s| s.borrow().clone()) else {
            return;
        };
        let v = match e {
            ProgressEvent::StageStart { id, label, total } => {
                json!({"type": "stage_start", "id": id, "label": label, "total": total})
            }
            ProgressEvent::Advance { id, n } => json!({"type": "advance", "id": id, "n": n}),
            ProgressEvent::StageEnd { id } => json!({"type": "stage_end", "id": id}),
        };
        if let Ok(v) = to_js(&v) {
            let _ = f.call1(&JsValue::NULL, &v);
        }
    }
}
