//! Coloured alignment blocks for the terminal: green identity, cyan
//! mismatch, red gap (as in the C++ tools).
//!
//! Output goes through an [`anstream::AutoStream`], which strips the
//! escapes when stdout is not a terminal, when `NO_COLOR` is set, or with
//! `--no-color`.

use std::io::{self, Write};

use alignwave_core::msa::Msa;
use alignwave_core::PairwiseResult;
use anstream::{AutoStream, ColorChoice};
use owo_colors::OwoColorize;

const GAP: u8 = b'-';

/// Stdout, coloured unless `no_color` (or not a terminal).
pub fn stdout(no_color: bool) -> AutoStream<io::Stdout> {
    let choice = if no_color {
        ColorChoice::Never
    } else {
        AutoStream::choice(&io::stdout())
    };
    AutoStream::new(io::stdout(), choice)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Class {
    Identity,
    Mismatch,
    Gap,
}

fn put(w: &mut dyn Write, c: u8, class: Class) -> io::Result<()> {
    let ch = c as char;
    match class {
        Class::Identity => write!(w, "{}", ch.green()),
        Class::Mismatch => write!(w, "{}", ch.cyan()),
        Class::Gap => write!(w, "{}", ch.red()),
    }
}

/// One row of a block: `name start residues end`. `pos` is the 0-based
/// residue count before the block; it is advanced by the residues shown.
fn row(
    w: &mut dyn Write,
    name: &str,
    name_w: usize,
    cells: &[u8],
    classes: &[Class],
    pos: &mut usize,
) -> io::Result<()> {
    let residues = cells.iter().filter(|&&c| c != GAP).count();
    let start = if residues == 0 { *pos } else { *pos + 1 };
    *pos += residues;
    write!(w, "{name:<name_w$} {start:>7} ")?;
    for (&c, &k) in cells.iter().zip(classes) {
        put(w, c, k)?;
    }
    writeln!(w, " {}", *pos)
}

/// The aligned region of `r` in blocks of `width` columns; positions are
/// 1-based residue numbers of the full sequences.
pub fn write_pair(
    w: &mut dyn Write,
    r: &PairwiseResult,
    ids: (&str, &str),
    width: usize,
) -> io::Result<()> {
    let (a, b) = (&r.aligned_a, &r.aligned_b);
    let classes: Vec<Class> = a
        .iter()
        .zip(b)
        .map(|(&x, &y)| {
            if x == GAP || y == GAP {
                Class::Gap
            } else if x.eq_ignore_ascii_case(&y) {
                Class::Identity
            } else {
                Class::Mismatch
            }
        })
        .collect();
    let name_w = ids.0.len().max(ids.1.len());
    let (mut pa, mut pb) = (r.path.start.0, r.path.start.1);
    let width = width.max(1);
    for lo in (0..a.len()).step_by(width) {
        let hi = (lo + width).min(a.len());
        row(w, ids.0, name_w, &a[lo..hi], &classes[lo..hi], &mut pa)?;
        row(w, ids.1, name_w, &b[lo..hi], &classes[lo..hi], &mut pb)?;
        writeln!(w)?;
    }
    Ok(())
}

/// The MSA in blocks of `width` columns: a column whose residues are all
/// identical (no gaps) is green, other residues cyan, gaps red.
pub fn write_msa(w: &mut dyn Write, msa: &Msa, width: usize) -> io::Result<()> {
    let len = msa.len();
    let conserved: Vec<bool> = (0..len)
        .map(|c| {
            let first = msa.rows[0][c];
            first != GAP && msa.rows.iter().all(|r| r[c].eq_ignore_ascii_case(&first))
        })
        .collect();
    let name_w = msa.ids.iter().map(String::len).max().unwrap_or(0);
    let mut pos = vec![0usize; msa.nseq()];
    let width = width.max(1);
    for lo in (0..len).step_by(width) {
        let hi = (lo + width).min(len);
        for (k, (id, r)) in msa.ids.iter().zip(&msa.rows).enumerate() {
            let classes: Vec<Class> = (lo..hi)
                .map(|c| {
                    if r[c] == GAP {
                        Class::Gap
                    } else if conserved[c] {
                        Class::Identity
                    } else {
                        Class::Mismatch
                    }
                })
                .collect();
            row(w, id, name_w, &r[lo..hi], &classes, &mut pos[k])?;
        }
        writeln!(w)?;
    }
    Ok(())
}
