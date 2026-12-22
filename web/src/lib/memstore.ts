// Tile stores: where a job's dpbin tiles live between the forward pass,
// the traceback, playback and export (docs/worker-protocol.md, "OPFS
// layout"). The memstore keeps them in a Map (limited mode); opfs.ts keeps
// them in the origin private file system.

export interface TileStore {
  readonly kind: 'opfs' | 'memory';
  /** Bytes of all stored tiles (what an export copies into the bundle). */
  readonly totalBytes: number;
  put(runId: string, ti: number, tj: number, bytes: Uint8Array): Promise<void>;
  get(runId: string, ti: number, tj: number): Promise<Uint8Array | null>;
  /** Synchronous read; only the memstore has one (the memstore path's `traceback(job, fetch_tile)`). */
  getSync?(runId: string, ti: number, tj: number): Uint8Array | null;
  /** Tiles stored for `runId`, as `[ti, tj]`. */
  tiles(runId: string): [number, number][];
  runs(): string[];
  /** Forget one run's tiles. */
  dropRun(runId: string): Promise<void>;
  /** Delete everything of this job. */
  destroy(): Promise<void>;
}

const key = (ti: number, tj: number) => `${ti}_${tj}`;

export class MemStore implements TileStore {
  readonly kind = 'memory' as const;
  private data = new Map<string, Map<string, Uint8Array>>();
  private size = 0;

  get totalBytes() {
    return this.size;
  }

  private run(runId: string) {
    let m = this.data.get(runId);
    if (!m) {
      m = new Map();
      this.data.set(runId, m);
    }
    return m;
  }

  async put(runId: string, ti: number, tj: number, bytes: Uint8Array) {
    const m = this.run(runId);
    this.size += bytes.length - (m.get(key(ti, tj))?.length ?? 0);
    m.set(key(ti, tj), bytes);
  }

  async get(runId: string, ti: number, tj: number) {
    return this.getSync(runId, ti, tj);
  }

  getSync(runId: string, ti: number, tj: number) {
    return this.data.get(runId)?.get(key(ti, tj)) ?? null;
  }

  tiles(runId: string): [number, number][] {
    const m = this.data.get(runId);
    if (!m) return [];
    return [...m.keys()].map((k) => k.split('_').map(Number) as [number, number]);
  }

  runs() {
    return [...this.data.keys()];
  }

  async dropRun(runId: string) {
    for (const b of this.data.get(runId)?.values() ?? []) this.size -= b.length;
    this.data.delete(runId);
  }

  async destroy() {
    this.data.clear();
    this.size = 0;
  }
}
