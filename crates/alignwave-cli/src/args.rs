//! Command-line arguments (clap derive) and their value parsers.
//!
//! Value validation happens here, in clap `value_parser`s, so a bad value
//! is a usage error (exit 2) with clap's message naming the option.

use std::path::PathBuf;

use alignwave_core::msa::{Builder, MSA_TILE};
use alignwave_core::{to_units, Alphabet, AnchorPolicy, GapModel, KernelKind, Mode, TreeMethod};
use clap::{Args, Parser, Subcommand, ValueEnum};

#[derive(Debug, Parser)]
#[command(
    name = "alignwave",
    version,
    about = "Pairwise and multiple sequence alignment with DP playback",
    long_about = None,
    propagate_version = true
)]
pub struct Cli {
    #[command(subcommand)]
    pub cmd: Cmd,
}

#[derive(Debug, Subcommand)]
pub enum Cmd {
    /// Align two sequences (pairwise) in one mode or all four.
    Align(AlignArgs),
    /// Multiple sequence alignment of the records of one or more FASTA files.
    Msa(MsaArgs),
    /// Serve the web app (and optionally a bundle) on 127.0.0.1.
    Serve(ServeArgs),
    /// Open a bundle in the web app (`serve` with a bundle).
    View(ViewArgs),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ModeArg {
    Global,
    Local,
    Semiglobal,
    Lcs,
    /// Global, local, semiglobal and lcs, in that order.
    All,
}

impl ModeArg {
    pub fn modes(self) -> Vec<Mode> {
        match self {
            ModeArg::Global => vec![Mode::Global],
            ModeArg::Local => vec![Mode::Local],
            ModeArg::Semiglobal => vec![Mode::SemiGlobal],
            ModeArg::Lcs => vec![Mode::Lcs],
            ModeArg::All => vec![Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs],
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum AlphabetArg {
    Dna,
    Rna,
    Protein,
}

impl From<AlphabetArg> for Alphabet {
    fn from(a: AlphabetArg) -> Alphabet {
        match a {
            AlphabetArg::Dna => Alphabet::Dna,
            AlphabetArg::Rna => Alphabet::Rna,
            AlphabetArg::Protein => Alphabet::Protein,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum AnchorArg {
    Auto,
    Off,
    Force,
}

impl From<AnchorArg> for AnchorPolicy {
    fn from(a: AnchorArg) -> AnchorPolicy {
        match a {
            AnchorArg::Auto => AnchorPolicy::Auto,
            AnchorArg::Off => AnchorPolicy::Off,
            AnchorArg::Force => AnchorPolicy::Force,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum KernelArg {
    Auto,
    Scalar,
    Avx2,
    Neon,
}

impl From<KernelArg> for KernelKind {
    fn from(k: KernelArg) -> KernelKind {
        match k {
            KernelArg::Auto => KernelKind::Auto,
            KernelArg::Scalar => KernelKind::Scalar,
            KernelArg::Avx2 => KernelKind::Avx2,
            KernelArg::Neon => KernelKind::Neon,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum TreeArg {
    Upgma,
    Nj,
}

impl From<TreeArg> for TreeMethod {
    fn from(t: TreeArg) -> TreeMethod {
        match t {
            TreeArg::Upgma => TreeMethod::Upgma,
            TreeArg::Nj => TreeMethod::Nj,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum BuilderArg {
    Progressive,
    Fft,
    Library,
    /// All three; the best by sum-of-pairs score is kept.
    All,
}

impl BuilderArg {
    pub fn builders(self) -> Vec<Builder> {
        match self {
            BuilderArg::Progressive => vec![Builder::Progressive],
            BuilderArg::Fft => vec![Builder::FftBanded],
            BuilderArg::Library => vec![Builder::Library],
            BuilderArg::All => vec![Builder::Progressive, Builder::FftBanded, Builder::Library],
        }
    }
}

/// A gap penalty: a finite multiple of 0.25 (quarter units), `<= 0`.
pub fn parse_gap(s: &str) -> Result<f64, String> {
    let x: f64 = s
        .trim()
        .parse()
        .map_err(|_| format!("'{s}' is not a number"))?;
    to_units(x)
        .map_err(|_| format!("{s} is not a multiple of 0.25 (scores are kept in quarter units)"))?;
    if x > 0.0 {
        return Err(format!("{s} must be <= 0 (penalties are negative)"));
    }
    Ok(x)
}

/// `--ref-gaps OPEN,EXTEND`, e.g. `-11,-1`: a valid [`GapModel`].
pub fn parse_ref_gaps(s: &str) -> Result<GapModel, String> {
    let (o, e) = s
        .split_once(',')
        .ok_or_else(|| format!("'{s}' is not OPEN,EXTEND (e.g. -11,-1)"))?;
    let (o, e) = (parse_gap(o)?, parse_gap(e)?);
    GapModel::new(o, e).map_err(|err| err.to_string())
}

/// Output, progress and engine options shared by `align` and `msa`.
#[derive(Debug, Args)]
pub struct RunArgs {
    /// Tile side of the tiled DP engine [default: 256 for align, 64 for msa].
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u64).range(1..))]
    pub tile: Option<u64>,
    /// DP kernel; `auto` picks the best one this CPU supports.
    #[arg(long, value_enum, default_value_t = KernelArg::Auto)]
    pub kernel: KernelArg,
    /// Do not keep DP checkpoints (no dp/ tiles, no playback in the viewer).
    #[arg(long)]
    pub no_playback: bool,
    /// Write the result bundle (.awb) here.
    #[arg(long, value_name = "OUT.awb")]
    pub bundle: Option<PathBuf>,
    /// Write the bundle's files unzipped into this directory.
    #[arg(long, value_name = "DIR")]
    pub outdir: Option<PathBuf>,
    /// Also render every plot as PNG (PDF and SVG are always written).
    #[arg(long)]
    pub png: bool,
    /// Do not copy the input files into the bundle (their sha256 stays in
    /// the manifest).
    #[arg(long)]
    pub no_inputs: bool,
    /// Residues per line of the coloured terminal display.
    #[arg(long, value_name = "N", default_value_t = 60,
          value_parser = clap::value_parser!(u64).range(1..))]
    pub width: u64,
    /// No colours in the terminal display (also off when stdout is not a
    /// terminal).
    #[arg(long)]
    pub no_color: bool,
    /// No progress bars and no alignment display (the summary stays).
    #[arg(long, short)]
    pub quiet: bool,
    /// Progress events, warnings and errors as JSON lines on stderr (clap's
    /// own usage errors, exit 2, stay plain text).
    #[arg(long)]
    pub log_json: bool,
    /// Worker threads [default: all logical CPUs].
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u64).range(1..))]
    pub threads: Option<u64>,
}

#[derive(Debug, Args)]
pub struct AlignArgs {
    /// Alignment mode.
    #[arg(value_enum)]
    pub mode: ModeArg,
    /// Query FASTA (plain or gzip). Only its first record is used unless
    /// --pair-all.
    pub query: PathBuf,
    /// Target FASTA (plain or gzip). Only its first record is used unless
    /// --pair-all.
    pub target: PathBuf,
    /// Align every query record against every target record (one bundle).
    #[arg(long)]
    pub pair_all: bool,
    /// Alphabet [default: detected from the sequences].
    #[arg(long, value_enum)]
    pub alphabet: Option<AlphabetArg>,
    /// Built-in matrix name (EDNAFULL, BLOSUM62, ...) or an NCBI matrix file
    /// [default: EDNAFULL for DNA/RNA, BLOSUM62 for protein]. A built-in name
    /// wins over a file of the same name; write ./NAME for the file.
    #[arg(long, value_name = "NAME|PATH")]
    pub matrix: Option<String>,
    /// Gap open penalty: the first residue of a gap.
    #[arg(long, value_name = "F", default_value = "-5", allow_negative_numbers = true,
          value_parser = parse_gap)]
    pub gap_open: f64,
    /// Gap extend penalty: each further residue of a gap.
    #[arg(long, value_name = "F", default_value = "-1", allow_negative_numbers = true,
          value_parser = parse_gap)]
    pub gap_extend: f64,
    /// Number of local hits (local mode only).
    #[arg(long, value_name = "N", default_value_t = 1,
          value_parser = clap::value_parser!(u64).range(1..))]
    pub hits: u64,
    /// Anchor the DP on exact seed matches: auto (very large global/lcs
    /// inputs), off, force.
    #[arg(long, value_enum, default_value_t = AnchorArg::Auto)]
    pub anchor: AnchorArg,
    #[command(flatten)]
    pub run: RunArgs,
}

#[derive(Debug, Args)]
pub struct MsaArgs {
    /// FASTA files (plain or gzip); every record of every file is aligned.
    #[arg(required = true, value_name = "FASTA")]
    pub fasta: Vec<PathBuf>,
    /// Alphabet [default: detected from the sequences].
    #[arg(long, value_enum)]
    pub alphabet: Option<AlphabetArg>,
    /// Built-in matrix name or an NCBI matrix file [default: EDNAFULL for
    /// DNA/RNA, BLOSUM62 for protein]. A built-in name wins over a file of
    /// the same name; write ./NAME for the file.
    #[arg(long, value_name = "NAME|PATH")]
    pub matrix: Option<String>,
    /// Gap open penalty; with --gap-extend skips the gap-penalty grid search.
    #[arg(long, value_name = "F", requires = "gap_extend", allow_negative_numbers = true,
          value_parser = parse_gap)]
    pub gap_open: Option<f64>,
    /// Gap extend penalty; with --gap-open skips the grid search.
    #[arg(long, value_name = "F", requires = "gap_open", allow_negative_numbers = true,
          value_parser = parse_gap)]
    pub gap_extend: Option<f64>,
    /// Reference gap model the grid search scores every candidate under,
    /// e.g. -11,-1 [default: the matrix's documented default]. Not with
    /// --gap-open/--gap-extend (no grid search then).
    #[arg(long, value_name = "OPEN,EXTEND", allow_hyphen_values = true,
          conflicts_with = "gap_open", value_parser = parse_ref_gaps)]
    pub ref_gaps: Option<GapModel>,
    /// Guide tree method.
    #[arg(long, value_enum, default_value_t = TreeArg::Upgma)]
    pub tree: TreeArg,
    /// MSA builder.
    #[arg(long, value_enum, default_value_t = BuilderArg::All)]
    pub builder: BuilderArg,
    /// Refinement rounds.
    #[arg(long, value_name = "N", default_value_t = 3)]
    pub refine_rounds: usize,
    /// Refinement iterations per round.
    #[arg(long, value_name = "N", default_value_t = 10)]
    pub refine_iters: usize,
    /// Seed of the randomised refinement.
    #[arg(long, value_name = "N", default_value_t = 42)]
    pub seed: u64,
    #[command(flatten)]
    pub run: RunArgs,
}

#[derive(Debug, Args)]
pub struct ServeArgs {
    /// Bundle to serve at /bundle.awb.
    #[arg(value_name = "BUNDLE.awb")]
    pub bundle: Option<PathBuf>,
    #[command(flatten)]
    pub server: ServerArgs,
}

#[derive(Debug, Args)]
pub struct ViewArgs {
    /// Bundle to open.
    #[arg(value_name = "BUNDLE.awb")]
    pub bundle: PathBuf,
    #[command(flatten)]
    pub server: ServerArgs,
}

#[derive(Debug, Args)]
pub struct ServerArgs {
    /// Port on 127.0.0.1; 0 picks a free one.
    #[arg(long, default_value_t = 0)]
    pub port: u16,
    /// Do not open the browser.
    #[arg(long)]
    pub no_open: bool,
}

/// The default tile of `align` (the engine's) and `msa` ([`MSA_TILE`]).
pub const ALIGN_TILE: usize = 256;
pub const MSA_DEFAULT_TILE: usize = MSA_TILE;
