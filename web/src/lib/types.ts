// Shapes of the alignwave-wasm exports (docs/worker-protocol.md) and of the
// UI <-> orchestrator messages.

export interface Warning {
  code: string;
  message: string;
}

export interface SeqRecord {
  id: string;
  description: string;
  original_header: string;
  seq: string;
  source_file: string;
  length: number;
  alphabet: 'dna' | 'rna' | 'protein';
}

export interface Parsed {
  records: SeqRecord[];
  warnings: Warning[];
  alphabet: 'dna' | 'rna' | 'protein';
}

export interface Grid {
  m: number;
  n: number;
  tile: number;
  tiles_r: number;
  tiles_c: number;
}

export interface Gaps {
  open: number;
  extend: number;
  open_units?: number;
  extend_units?: number;
}

export interface PathJson {
  start: [number, number];
  end: [number, number];
  ops: string;
}

export interface TilePlan {
  job: number;
  run_id: string;
  mode: string;
  gaps: Gaps;
  grid: Grid;
  wavefronts: number;
  computed_tiles: number;
  kernel: string;
}

export interface MergePlan extends TilePlan {
  index: number;
  left: number;
  right: number;
  band: [number, number] | null;
}

export interface TileResult {
  bottom: Int32Array;
  right: Int32Array;
  best: [number, number, number];
  lod: Int32Array;
}

export interface TileCells {
  r0: number;
  r1: number;
  c0: number;
  c1: number;
  h: Int32Array;
  e: Int32Array;
  f: Int32Array;
}

export interface Mosaic {
  rows: number;
  cols: number;
  m: number;
  n: number;
  row_start: number[];
  col_start: number[];
  values: Float32Array;
}

export interface PairStats {
  length: number;
  identities: number;
  similarities: number;
  gaps: number;
  gap_opens: number;
  identity_pct: number;
  similarity_pct: number;
}

export interface PairResult {
  result: number;
  run_id: string;
  mode: string;
  score: number;
  path: PathJson;
  aligned_a: string;
  aligned_b: string;
  stats: PairStats;
  hits: PathJson[];
  gaps: Gaps;
  kernel: string;
  warnings: Warning[];
  windows: { run_id: string }[];
}

export interface GapGrid {
  open: number[];
  extend: number[];
  sp_ref: (number | null)[][];
  sp_self: (number | null)[][];
  ref_gaps: Gaps;
}

export interface MsaStep {
  index: number;
  left: number;
  right: number;
  left_len: number;
  right_len: number;
  score: number;
  run_id: string;
  band: [number, number] | null;
  ops: string;
}

export interface MsaResult {
  result: number;
  msa: { ids: string[]; rows: string[] };
  newick: string;
  distances: number[][];
  identity: number[][];
  gaps: Gaps;
  grid: GapGrid | null;
  builder_scores: [string, number][];
  chosen: string;
  refine_trace: number[];
  steps: MsaStep[];
  consensus: string;
  conservation: [number, number][];
  warnings: Warning[];
  kernel: string;
}

export interface ProgressEvent {
  type: 'stage_start' | 'advance' | 'stage_end';
  id: string;
  label?: string;
  total?: number | null;
  n?: number;
}

/** One DP run the playback can show: a pairwise run or one MSA merge. */
export interface PlaybackRun {
  run_id: string;
  label: string;
  grid: Grid;
  mode: string;
  /** `null` for a run without stored tiles (whole-job runs, imports without tiles). */
  mosaic: Mosaic | null;
  path: PathJson | null;
  /** Which tiles are computed (band mask), row-major; empty = all. */
  computed: Uint8Array;
  /** Wavefront of each computed tile is ti + tj; tiles per wavefront for the timeline. */
  wavefronts: number;
  /** Row / column labels at cell level (sequence residues, or `null` for profiles). */
  rowSeq: string | null;
  colSeq: string | null;
  interactive: boolean;
}

export type RunOutcome =
  | { kind: 'pairwise'; result: PairResult; runs: PlaybackRun[]; note: string | null; timings: Record<string, number>; tile_bytes: number }
  | { kind: 'msa'; result: MsaResult; runs: PlaybackRun[]; plan: { builders: { name: string; merges: number }[]; gaps: Gaps; warnings: Warning[] }; timings: Record<string, number>; tile_bytes: number };

export interface ImportedBundle {
  manifest: Record<string, unknown>;
  files: string[];
  kind: 'pairwise' | 'msa' | 'unknown';
  /** Aligned FASTA records of the bundle's alignment(s). */
  alignments: { name: string; ids: string[]; rows: string[] }[];
  newick: string | null;
  identity: { ids: string[]; values: number[][] } | null;
  summary: Record<string, unknown> | null;
  plots: string[];
  runs: PlaybackRun[];
  stats: string | null;
  /** A tile worker trapped while playback was set up (the pool was
   * replaced; the bundle opened without that playback): its message. */
  crash: string | null;
}

export interface Capabilities {
  crossOriginIsolated: boolean;
  opfs: boolean;
  workers: boolean;
  simd: boolean;
  fileProtocol: boolean;
  limited: boolean;
  reasons: string[];
}

/** Where the app runs (the about panel's Environment line), recorded as
 * the bundle manifest's `environment` (docs/formats.md). */
export interface Environment {
  cross_origin_isolated: boolean;
  /** Tiles kept in the origin private file system (otherwise in memory). */
  opfs: boolean;
  /** Tile workers (1: the orchestrator's in-process pool). */
  workers: number;
  /** The simd128 kernel is the one in use (the module's `auto`). */
  simd: boolean;
}

export interface BootInfo {
  version: string;
  kernel: string;
  poolSize: number;
  storage: 'opfs' | 'memory';
  libraryMaxBytes: number;
  environment: Environment;
}

export interface DroppedFile {
  name: string;
  bytes: Uint8Array;
}

export type MatrixChoice = string | { name: string; text: string };

export interface PairOptionsUI {
  mode: 'global' | 'local' | 'semiglobal' | 'lcs';
  matrix: MatrixChoice | null;
  gapOpen: number;
  gapExtend: number;
  tile: number;
  kernel: 'auto' | 'scalar';
  anchoring: 'auto' | 'off' | 'force';
  hits: number;
}

export interface MsaOptionsUI {
  matrix: MatrixChoice | null;
  gapsAuto: boolean;
  gapOpen: number;
  gapExtend: number;
  refAuto: boolean;
  refOpen: number;
  refExtend: number;
  tree: 'upgma' | 'nj';
  builders: { progressive: boolean; fft: boolean; library: boolean };
  refineRounds: number;
  refineIters: number;
  /** Decimal u64, kept as text so no digit is lost (JS numbers stop at 2^53). */
  seed: string;
  tile: number;
  kernel: 'auto' | 'scalar';
}

export interface LibraryInfo {
  recommended: boolean;
  estimate: number;
  maxBytes: number;
}

export interface Stage {
  id: string;
  label: string;
  total: number | null;
  done: number;
  ended: boolean;
}
