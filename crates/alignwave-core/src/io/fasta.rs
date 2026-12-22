//! FASTA reading with explicit warnings for every change made to the input.

use crate::alphabet::{detect_alphabet, Alphabet};
use crate::error::{AwError, Result, Warning};
use std::collections::HashSet;
use std::io::Read;
use std::path::Path;

/// One FASTA record after normalisation.
#[derive(Debug, Clone, PartialEq)]
pub struct SeqRecord {
    /// Header text up to the first whitespace.
    pub id: String,
    /// Rest of the header, trimmed.
    pub description: String,
    /// Full header line without `>`.
    pub original_header: String,
    pub seq: Vec<u8>,
    pub source_file: String,
}

/// Read a FASTA file (plain or gzip, detected by magic bytes).
pub fn read_fasta(path: &Path) -> Result<(Vec<SeqRecord>, Vec<Warning>)> {
    let raw = std::fs::read(path)?;
    let source = path.display().to_string();
    if raw.starts_with(&[0x1f, 0x8b]) {
        let mut out = Vec::new();
        flate2::read::MultiGzDecoder::new(&raw[..]).read_to_end(&mut out)?;
        parse_fasta(&out, &source)
    } else {
        parse_fasta(&raw, &source)
    }
}

/// Parse FASTA from memory (the browser path). `source` names the origin in
/// warnings and records.
///
/// A leading UTF-8 byte-order mark is removed (warning `utf8_bom`), and a
/// lone `\r` not followed by `\n` (old Mac line endings) ends a line like
/// `\n` (warning `cr_line_endings`); `\r\n` needs no change.
pub fn parse_fasta(bytes: &[u8], source: &str) -> Result<(Vec<SeqRecord>, Vec<Warning>)> {
    let mut records = Vec::new();
    let mut warnings = Vec::new();
    let bytes = match bytes.strip_prefix(b"\xEF\xBB\xBF") {
        Some(rest) => {
            warnings.push(Warning {
                code: "utf8_bom",
                message: format!("{source}: leading UTF-8 byte-order mark removed"),
            });
            rest
        }
        None => bytes,
    };
    let lone_cr = |i: usize| bytes[i] == b'\r' && bytes.get(i + 1) != Some(&b'\n');
    let normalised: Vec<u8>;
    let lone = (0..bytes.len()).filter(|&i| lone_cr(i)).count();
    let bytes = if lone > 0 {
        warnings.push(Warning {
            code: "cr_line_endings",
            message: format!(
                "{source}: {lone} carriage return(s) without a line feed read as line ends"
            ),
        });
        normalised = (0..bytes.len())
            .map(|i| if lone_cr(i) { b'\n' } else { bytes[i] })
            .collect();
        &normalised[..]
    } else {
        bytes
    };
    // (header, header line number, raw sequence bytes)
    let mut cur: Option<(String, usize, Vec<u8>, bool)> = None;

    for (i, line) in bytes.split(|&b| b == b'\n').enumerate() {
        let lineno = i + 1;
        if let Some(h) = line.strip_prefix(b">") {
            if let Some((hdr, hl, raw, bad)) = cur.take() {
                records.push(finish(&hdr, hl, raw, bad, source, &mut warnings)?);
            }
            let h = h.strip_suffix(b"\r").unwrap_or(h);
            let bad = std::str::from_utf8(h).is_err();
            cur = Some((
                String::from_utf8_lossy(h).into_owned(),
                lineno,
                Vec::new(),
                bad,
            ));
        } else {
            match cur.as_mut() {
                Some((_, _, raw, _)) => raw.extend_from_slice(line),
                None => {
                    if !line.iter().all(u8::is_ascii_whitespace) {
                        return Err(AwError::Parse {
                            file: source.to_string(),
                            line: lineno,
                            msg: "sequence data before the first '>' header".into(),
                        });
                    }
                }
            }
        }
    }
    if let Some((hdr, hl, raw, bad)) = cur.take() {
        records.push(finish(&hdr, hl, raw, bad, source, &mut warnings)?);
    }
    if records.is_empty() {
        return Err(AwError::InvalidInput(format!(
            "{source}: no FASTA records found"
        )));
    }
    Ok((records, warnings))
}

fn finish(
    header: &str,
    line: usize,
    raw: Vec<u8>,
    bad_utf8: bool,
    source: &str,
    warnings: &mut Vec<Warning>,
) -> Result<SeqRecord> {
    let (id, description) = match header.split_once(char::is_whitespace) {
        Some((id, rest)) => (id, rest.trim()),
        None => (header, ""),
    };
    if id.is_empty() {
        return Err(AwError::Parse {
            file: source.to_string(),
            line,
            msg: "empty record id in header".into(),
        });
    }
    if bad_utf8 {
        warnings.push(Warning {
            code: "invalid_utf8_header",
            message: format!(
                "record '{id}' in {source}: header contained invalid UTF-8; bytes replaced with U+FFFD"
            ),
        });
    }
    let mut had_lower = false;
    let mut gaps = 0usize;
    let mut seq: Vec<u8> = Vec::with_capacity(raw.len());
    for &c in &raw {
        if c.is_ascii_whitespace() || c.is_ascii_digit() {
            continue;
        }
        if c.is_ascii_lowercase() {
            had_lower = true;
        }
        let c = c.to_ascii_uppercase();
        if c == b'-' {
            gaps += 1;
            continue;
        }
        seq.push(c);
    }
    if had_lower {
        warnings.push(Warning {
            code: "lowercase",
            message: format!(
                "record '{id}' in {source}: lowercase residues converted to uppercase"
            ),
        });
    }
    if gaps > 0 {
        warnings.push(Warning {
            code: "gap_in_input",
            message: format!("record '{id}' in {source}: removed {gaps} gap character(s) '-'"),
        });
    }
    let fill = match detect_alphabet(&seq) {
        Alphabet::Protein => b'X',
        _ => b'N',
    };
    let mut unknown = 0usize;
    for c in seq.iter_mut() {
        if !c.is_ascii_uppercase() && *c != b'*' {
            *c = fill;
            unknown += 1;
        }
    }
    if unknown > 0 {
        warnings.push(Warning {
            code: "unknown_residue",
            message: format!(
                "record '{id}' in {source}: {unknown} unknown character(s) mapped to '{}'",
                fill as char
            ),
        });
    }
    if seq.is_empty() {
        return Err(AwError::InvalidInput(format!(
            "record '{id}' in {source} has no residues"
        )));
    }
    Ok(SeqRecord {
        id: id.to_string(),
        description: description.to_string(),
        original_header: header.to_string(),
        seq,
        source_file: source.to_string(),
    })
}

/// Make ids unique by suffixing duplicates with `_2`, `_3`, ... Renamed ids
/// never collide with any other id. Each rename produces a `duplicate_id` warning.
pub fn make_ids_unique(records: &mut [SeqRecord], warnings: &mut Vec<Warning>) {
    let mut taken: HashSet<String> = records.iter().map(|r| r.id.clone()).collect();
    let mut seen: HashSet<String> = HashSet::new();
    for r in records.iter_mut() {
        if seen.insert(r.id.clone()) {
            continue;
        }
        let mut n = 2;
        let new = loop {
            let cand = format!("{}_{n}", r.id);
            if !taken.contains(&cand) {
                break cand;
            }
            n += 1;
        };
        warnings.push(Warning {
            code: "duplicate_id",
            message: format!(
                "duplicate id '{}' in {} renamed to '{new}'",
                r.id, r.source_file
            ),
        });
        taken.insert(new.clone());
        seen.insert(new.clone());
        r.id = new;
    }
}
