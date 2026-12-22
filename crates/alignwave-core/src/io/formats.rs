//! Writers for alignments, trees, matrices and run descriptions. Every
//! format is documented line by line in `docs/formats.md`.
//!
//! All writers take `&mut dyn Write` and are available on wasm32.

use std::io::Write;

use crate::align::PairwiseResult;
use crate::alphabet::{detect_alphabet, Alphabet};
use crate::dp::{CharMatrix, FullMatrix, FULL_MATRIX_MAX_CELLS};
use crate::msa::{Msa, GAP};
use crate::scoring::{from_units, SCALE};
use crate::{AwError, Result};

use super::dpbin::mode_name;

fn lossy(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

/// Ids in column formats cannot hold whitespace; it becomes `_`.
fn clean_id(id: &str) -> String {
    id.chars()
        .map(|c| if c.is_whitespace() { '_' } else { c })
        .collect()
}

/// Clean all `ids` with `clean`; two ids that become equal are
/// [`AwError::InvalidInput`] naming both originals.
fn clean_ids(ids: &[String], clean: fn(&str) -> String) -> Result<Vec<String>> {
    let out: Vec<String> = ids.iter().map(|i| clean(i)).collect();
    for k in 1..out.len() {
        if let Some(j) = out[..k].iter().position(|x| *x == out[k]) {
            return Err(AwError::InvalidInput(format!(
                "ids '{}' and '{}' are the same after cleaning ('{}'); ids must be unique and whitespace-free",
                ids[j], ids[k], out[k]
            )));
        }
    }
    Ok(out)
}

fn wrap(w: &mut dyn Write, seq: &[u8], width: usize) -> Result<()> {
    if width == 0 || seq.is_empty() {
        w.write_all(seq)?;
        w.write_all(b"\n")?;
        return Ok(());
    }
    for chunk in seq.chunks(width) {
        w.write_all(chunk)?;
        w.write_all(b"\n")?;
    }
    Ok(())
}

/// Aligned FASTA: `>id` then the gapped row wrapped at `width` columns
/// (`0` = one line per row; the usual width is 60).
pub fn write_fasta_aln(msa: &Msa, w: &mut dyn Write, width: usize) -> Result<()> {
    msa.validate()?;
    for (id, row) in msa.ids.iter().zip(&msa.rows) {
        writeln!(w, ">{id}")?;
        wrap(w, row, width)?;
    }
    Ok(())
}

/// Clustal strong groups (all residues of a column inside one group gives
/// `:`): the Clustal X / Clustal Omega "strong" set, Larkin et al. 2007,
/// Bioinformatics 23:2947 (Gonnet PAM250 > 0.5).
pub const CLUSTAL_STRONG: [&str; 9] = [
    "STA", "NEQK", "NHQK", "NDEQ", "QHRK", "MILV", "MILF", "HY", "FYW",
];
/// Clustal weak groups (`.`): Gonnet PAM250 <= 0.5 and > 0.
pub const CLUSTAL_WEAK: [&str; 11] = [
    "CSA", "ATV", "SAG", "STNK", "STPA", "SGND", "SNDEQK", "NDEQHK", "NEQHRK", "FVLIM", "HFY",
];

/// The Clustal conservation symbol of column `col`: `*` identical residues
/// and no gap, `:` all residues in one strong group, `.` in one weak group,
/// otherwise a space. Any gap gives a space. Case-insensitive.
fn conservation_symbol(msa: &Msa, col: usize, nucleotide: bool) -> u8 {
    let mut seen: Vec<u8> = Vec::new();
    for row in &msa.rows {
        let c = row[col].to_ascii_uppercase();
        if c == GAP {
            return b' ';
        }
        if !seen.contains(&c) {
            seen.push(c);
        }
    }
    if seen.len() == 1 {
        return b'*';
    }
    if seen.len() < 2 || nucleotide {
        return b' ';
    }
    let inside = |g: &str| seen.iter().all(|c| g.as_bytes().contains(c));
    if CLUSTAL_STRONG.iter().any(|g| inside(g)) {
        b':'
    } else if CLUSTAL_WEAK.iter().any(|g| inside(g)) {
        b'.'
    } else {
        b' '
    }
}

/// Clustal: header line `CLUSTAL multiple sequence alignment by
/// alignwave`, a blank line, then blocks of `block` columns. Each block has
/// one line per sequence (`id`, padded to the longest id but at least 16
/// characters, one space, the slice), a conservation line (`*`, `:`, `.`;
/// see [`CLUSTAL_STRONG`]) aligned under the slices, and a blank line.
/// Nucleotide alignments (DNA or RNA by [`detect_alphabet`]) get only `*`,
/// as Clustal does for nucleotides. Ids are left-aligned and right-padded;
/// whitespace in ids becomes `_`, and ids that collide after that are
/// [`AwError::InvalidInput`] (ids must be unique and whitespace-free).
/// `block` must be at least 1.
pub fn write_clustal(msa: &Msa, w: &mut dyn Write, block: usize) -> Result<()> {
    msa.validate()?;
    if block == 0 {
        return Err(AwError::InvalidInput("clustal block must be >= 1".into()));
    }
    let ids = clean_ids(&msa.ids, clean_id)?;
    let pad = ids.iter().map(String::len).max().unwrap_or(0).max(16);
    let all: Vec<u8> = msa.rows.iter().flatten().copied().collect();
    let nucleotide = detect_alphabet(&all) != Alphabet::Protein;
    writeln!(w, "CLUSTAL multiple sequence alignment by alignwave\n")?;
    let len = msa.len();
    let mut start = 0;
    while start < len {
        let end = (start + block).min(len);
        for (id, row) in ids.iter().zip(&msa.rows) {
            writeln!(w, "{id:<pad$} {}", lossy(&row[start..end]))?;
        }
        let cons: Vec<u8> = (start..end)
            .map(|c| conservation_symbol(msa, c, nucleotide))
            .collect();
        writeln!(w, "{:<pad$} {}\n", "", lossy(&cons))?;
        start = end;
    }
    Ok(())
}

/// Stockholm 1.0: `# STOCKHOLM 1.0`, a blank line, one line per sequence
/// (`id`, padded, the whole gapped row), `#=GC seq_cons` with `consensus`
/// (which must have one symbol per column), and `//`. Whitespace in ids
/// becomes `_`.
pub fn write_stockholm(msa: &Msa, consensus: &[u8], w: &mut dyn Write) -> Result<()> {
    msa.validate()?;
    if consensus.len() != msa.len() {
        return Err(AwError::InvalidInput(format!(
            "consensus has {} symbols for {} columns",
            consensus.len(),
            msa.len()
        )));
    }
    let ids = clean_ids(&msa.ids, clean_id)?;
    let label = "#=GC seq_cons";
    let pad = ids
        .iter()
        .map(String::len)
        .max()
        .unwrap_or(0)
        .max(label.len());
    writeln!(w, "# STOCKHOLM 1.0\n")?;
    for (id, row) in ids.iter().zip(&msa.rows) {
        writeln!(w, "{id:<pad$} {}", lossy(row))?;
    }
    writeln!(w, "{label:<pad$} {}", lossy(consensus))?;
    writeln!(w, "//")?;
    Ok(())
}

/// Newick: `s` as given, plus a trailing newline when missing.
pub fn write_newick(s: &str, w: &mut dyn Write) -> Result<()> {
    w.write_all(s.as_bytes())?;
    if !s.ends_with('\n') {
        w.write_all(b"\n")?;
    }
    Ok(())
}

fn cell_id(id: &str) -> String {
    id.chars()
        .map(|c| {
            if matches!(c, '\t' | '\n' | '\r') {
                '_'
            } else {
                c
            }
        })
        .collect()
}

/// Square labelled matrix, tab separated: a header row (an empty first cell,
/// then the ids), then one row per id (the id, then the values). Values use
/// Rust's shortest round-trip `f64` Display (`0`, `0.25`, `12.5`), so they
/// parse back exactly. Tabs and line breaks inside ids become `_`; ids that
/// collide after that are [`AwError::InvalidInput`].
pub fn write_tsv_matrix(ids: &[String], m: &[Vec<f64>], w: &mut dyn Write) -> Result<()> {
    if m.len() != ids.len() || m.iter().any(|r| r.len() != ids.len()) {
        return Err(AwError::InvalidInput(format!(
            "matrix must be {0}x{0} for {0} ids",
            ids.len()
        )));
    }
    let cids = clean_ids(ids, cell_id)?;
    for id in &cids {
        write!(w, "\t{id}")?;
    }
    writeln!(w)?;
    for (id, row) in cids.iter().zip(m) {
        write!(w, "{id}")?;
        for v in row {
            write!(w, "\t{v}")?;
        }
        writeln!(w)?;
    }
    Ok(())
}

/// A pairwise alignment as two FASTA records (`>id` then the gapped row),
/// following upstream SequenceAligner `savePlainAlignment`
/// (`src/main.cpp` lines 319-329: `>header1`, aligned1, `>header2`,
/// aligned2, one record per line).
///
/// Deviation: `width > 0` wraps the rows at `width` columns (upstream never
/// wraps); `width == 0` reproduces upstream's single line per row.
pub fn write_pair_plain(
    r: &PairwiseResult,
    ids: (&str, &str),
    w: &mut dyn Write,
    width: usize,
) -> Result<()> {
    writeln!(w, ">{}", ids.0)?;
    wrap(w, &r.aligned_a, width)?;
    writeln!(w, ">{}", ids.1)?;
    wrap(w, &r.aligned_b, width)
}

/// Pairwise statistics as pretty-printed JSON with keys in a stable
/// (alphabetical) order: `gaps` (reported units), `kernel`, `mode`, `path`,
/// `run_id`, `score` (reported units), `score_scale`, `stats`, `warnings`.
pub fn write_pair_stats_json(r: &PairwiseResult, w: &mut dyn Write) -> Result<()> {
    use serde_json::{json, Value};
    let st = &r.stats;
    let v = json!({
        "mode": mode_name(r.mode),
        "score": r.score,
        "score_scale": SCALE,
        "run_id": r.run_id,
        "kernel": r.kernel.name(),
        "gaps": {
            "open": from_units(r.gaps.open as i64),
            "extend": from_units(r.gaps.extend as i64),
        },
        "path": {
            "start": [r.path.start.0, r.path.start.1],
            "end": [r.path.end.0, r.path.end.1],
            "columns": r.path.ops.len(),
        },
        "stats": {
            "length": st.length,
            "identities": st.identities,
            "similarities": st.similarities,
            "gaps": st.gaps,
            "gap_opens": st.gap_opens,
            "identity_pct": st.identity_pct,
            "similarity_pct": st.similarity_pct,
        },
        "warnings": r.warnings.iter()
            .map(|x| json!({"code": x.code, "message": x.message}))
            .collect::<Vec<Value>>(),
    });
    serde_json::to_writer_pretty(&mut *w, &v)
        .map_err(|e| AwError::Io(std::io::Error::other(e.to_string())))?;
    w.write_all(b"\n")?;
    Ok(())
}

/// The fields upstream's `write_submission_xml` writes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SubmissionInfo {
    /// `<commandLine>` (upstream `cmdline`).
    pub command_line: String,
    /// `<jobId>` (upstream `job_id`).
    pub job_id: String,
    /// The `sequence` entry (upstream `outputs["sequence"]`).
    pub sequence_file: String,
    /// `<outputLocation>` / `<errorLocation>` after `file:` (upstream
    /// `outputs["zip"]`).
    pub zip: String,
    /// The `stype` entry (upstream `sequence_type`).
    pub sequence_type: String,
    /// The `iterations` entry. Upstream hard-codes 3; the bundle passes the
    /// run's refinement rounds.
    pub iterations: usize,
}

fn xml_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            c => out.push(c),
        }
    }
    out
}

/// Submission XML, a line-for-line port of upstream SequenceMSAligner
/// `write_submission_xml` (`src/main.cpp` lines 2322-2397), including its
/// fixed `userParameters` entries and tool id `msalign-compatible-tool`,
/// with the same XML escaping (`& < > " '`).
///
/// Deviations: upstream's unused `names` argument and its `outpath` file
/// handling are dropped (the caller supplies the writer), and `iterations`
/// is [`SubmissionInfo::iterations`] instead of upstream's fixed 3.
pub fn write_submission_xml(info: &SubmissionInfo, w: &mut dyn Write) -> Result<()> {
    let x = xml_escape;
    let e = |k: &str, t: &str, v: &str| {
        format!("    <entry><string>{k}</string><{t}>{v}</{t}></entry>\n")
    };
    let mut o = String::new();
    o.push_str("<execution>\n");
    o.push_str(&format!(
        "  <commandLine>{}</commandLine>\n",
        x(&info.command_line)
    ));
    o.push_str("  <userParameters class=\"linked-hash-map\">\n");
    o.push_str(&e("program", "string", "msalign-compatible-tool"));
    o.push_str(&e("version", "string", "1.0"));
    o.push_str(&e("guidetreeout", "boolean", "true"));
    o.push_str(&e("dismatout", "boolean", "true"));
    o.push_str(&e("dealign", "boolean", "false"));
    o.push_str(&e("mbed", "boolean", "true"));
    o.push_str(&e("mbediteration", "boolean", "true"));
    o.push_str(&e("iterations", "int", &info.iterations.to_string()));
    o.push_str(&e("outfmt", "string", "clustal_num"));
    o.push_str(&e("order", "string", "aligned"));
    o.push_str(&e("stype", "string", &x(&info.sequence_type)));
    o.push_str(&e("sequence", "string", &x(&info.sequence_file)));
    o.push_str("  </userParameters>\n");
    o.push_str(&format!(
        "  <outputLocation>file:{}</outputLocation>\n",
        x(&info.zip)
    ));
    o.push_str(&format!(
        "  <errorLocation>file:{}</errorLocation>\n",
        x(&info.zip)
    ));
    o.push_str("  <toolId>msalign-compatible-tool</toolId>\n");
    o.push_str(&format!("  <jobId>{}</jobId>\n", x(&info.job_id)));
    o.push_str("  <jobTitle></jobTitle>\n");
    o.push_str("  <emailNotification>false</emailNotification>\n");
    o.push_str("  <executionContext>local</executionContext>\n");
    o.push_str("</execution>\n");
    w.write_all(o.as_bytes())?;
    Ok(())
}

/// The full H matrix as text, for problems with `(m + 1) * (n + 1) <=`
/// [`FULL_MATRIX_MAX_CELLS`] (4 000 000); larger ones are
/// [`AwError::InvalidInput`], as is an `h` whose length is not
/// `rows * cols`.
///
/// Follows upstream SequenceAligner `writeRawDPMatrix` (`src/main.cpp`
/// lines 422-439): one text line per matrix row, cells in column order,
/// no header. Deviations: cells are separated by one tab (upstream pads each
/// to `setw(5)` and joins with a space), and values are reported units
/// (internal / 4) in Rust's shortest round-trip `f64` Display (`-2.5`, `3`),
/// not the integer scores of upstream's `int` matrix. Upstream's binary
/// `writeDPMatrix` (lines 447-468) is not ported; dpbin is the binary format.
pub fn write_full_matrix_tsv(h: &FullMatrix, w: &mut dyn Write) -> Result<()> {
    let cells = h.rows.checked_mul(h.cols);
    match cells {
        Some(c) if c <= FULL_MATRIX_MAX_CELLS => {}
        _ => {
            return Err(AwError::InvalidInput(format!(
                "full matrix of {}x{} cells exceeds the {FULL_MATRIX_MAX_CELLS}-cell limit",
                h.rows, h.cols
            )))
        }
    }
    if cells != Some(h.h.len()) {
        return Err(AwError::InvalidInput(format!(
            "full matrix is {}x{} but holds {} cells",
            h.rows,
            h.cols,
            h.h.len()
        )));
    }
    let mut line = String::new();
    for row in h.h.chunks(h.cols.max(1)).take(h.rows) {
        line.clear();
        for (k, &v) in row.iter().enumerate() {
            if k > 0 {
                line.push('\t');
            }
            line.push_str(&(v as f64 / SCALE as f64).to_string());
        }
        line.push('\n');
        w.write_all(line.as_bytes())?;
    }
    Ok(())
}

/// A traceback pointer matrix ([`crate::dp::traceback_chars`]) as text, for
/// problems with at most [`FULL_MATRIX_MAX_CELLS`] cells (larger ones, and
/// a `cells` length other than `rows * cols`, are [`AwError::InvalidInput`]).
///
/// Follows upstream SequenceAligner `writeRawCharMatrix`, the text twin of
/// `writeCharMatrix` (`src/main.cpp`; the pointer matrices of its LCS path
/// use the same `D`/`U`/`L` letters): one line per matrix row
/// (`0..=m`), one character per cell (`0..=n`), no header. Deviation: cells
/// are separated by a tab (upstream: one space), as in
/// [`write_full_matrix_tsv`]. Upstream's binary `writeCharMatrix` (`i32`
/// rows, `i32` cols, then the bytes) is not ported.
pub fn write_traceback_tsv(c: &CharMatrix, w: &mut dyn Write) -> Result<()> {
    let cells = c.rows.checked_mul(c.cols);
    match cells {
        Some(n) if n <= FULL_MATRIX_MAX_CELLS => {}
        _ => {
            return Err(AwError::InvalidInput(format!(
                "traceback matrix of {}x{} cells exceeds the {FULL_MATRIX_MAX_CELLS}-cell limit",
                c.rows, c.cols
            )))
        }
    }
    if cells != Some(c.cells.len()) {
        return Err(AwError::InvalidInput(format!(
            "traceback matrix is {}x{} but holds {} cells",
            c.rows,
            c.cols,
            c.cells.len()
        )));
    }
    let mut line = Vec::with_capacity(2 * c.cols + 1);
    for row in c.cells.chunks(c.cols.max(1)).take(c.rows) {
        line.clear();
        for (k, &ch) in row.iter().enumerate() {
            if k > 0 {
                line.push(b'\t');
            }
            line.push(ch);
        }
        line.push(b'\n');
        w.write_all(&line)?;
    }
    Ok(())
}
