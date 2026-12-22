//! Sum-of-pairs score of an aligned FASTA file under one matrix and one gap
//! model: the common yardstick `bench/compare_cpp.sh` scores every tool's
//! MSA with, so the SP scores in `docs/benchmarks.md` are comparable.
//!
//! Run: `cargo run --release -p alignwave-core --example sp_score --
//! ALIGNED.fasta MATRIX OPEN EXTEND`
//!
//! Reads the records as they are (residues upper-cased, `-` and `.` as
//! gaps, every other byte kept), checks that all rows have one length, and
//! prints the score of [`alignwave_core::msa::sp_score`] in reported units
//! (internal / 4). Row order does not change the score.

use alignwave_core::msa::{sp_score, Msa, GAP};
use alignwave_core::{GapModel, SubstMatrix};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() != 4 {
        eprintln!("usage: sp_score ALIGNED.fasta MATRIX OPEN EXTEND");
        std::process::exit(2);
    }
    let text = std::fs::read_to_string(&args[0])
        .unwrap_or_else(|e| panic!("cannot read {}: {e}", args[0]));
    let mut msa = Msa {
        ids: Vec::new(),
        rows: Vec::new(),
    };
    for line in text.lines() {
        let line = line.trim_end();
        if let Some(h) = line.strip_prefix('>') {
            msa.ids.push(h.to_string());
            msa.rows.push(Vec::new());
        } else if let Some(row) = msa.rows.last_mut() {
            row.extend(line.bytes().filter(|b| !b.is_ascii_whitespace()).map(|b| {
                if b == b'.' {
                    GAP
                } else {
                    b.to_ascii_uppercase()
                }
            }));
        }
    }
    assert!(msa.rows.len() >= 2, "{}: fewer than two records", args[0]);
    let len = msa.rows[0].len();
    assert!(
        msa.rows.iter().all(|r| r.len() == len),
        "{}: rows of different lengths",
        args[0]
    );
    let m = SubstMatrix::builtin(&args[1]).expect("matrix");
    let open: f64 = args[2].parse().expect("OPEN");
    let extend: f64 = args[3].parse().expect("EXTEND");
    let g = GapModel::new(open, extend).expect("gaps");
    println!("{}", sp_score(&msa, &m, g) as f64 / 4.0);
}
