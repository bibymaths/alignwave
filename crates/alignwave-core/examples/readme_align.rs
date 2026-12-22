//! The example in crates/alignwave-core/README.md (kept compiling here).
//! Run: `cargo run --release -p alignwave-core --example readme_align`
use alignwave_core::{
    align, detect_alphabet, parse_fasta, CheckpointStore, MemStore, Mode, NoProgress,
    PairwiseOptions,
};

fn main() -> alignwave_core::Result<()> {
    let (recs, _warnings) = parse_fasta(b">a\nGATTACA\n>b\nGCATGCT\n", "inline")?;
    let alpha = detect_alphabet(&recs[0].seq);
    let opts = PairwiseOptions::defaults(alpha, Mode::Global);
    let stores = |_: &str| Ok(Box::new(MemStore::new()) as Box<dyn CheckpointStore>);
    let r = align(&recs[0], &recs[1], &opts, &stores, &NoProgress)?;
    println!("score {}", r.score);
    println!("{}", String::from_utf8_lossy(&r.aligned_a));
    println!("{}", String::from_utf8_lossy(&r.aligned_b));
    Ok(())
}
