// The OPFS tile store: `/aw-<job_id>/<run_id>/t_<ti>_<tj>.bin`, each file the
// dpbin bytes of `encode_tile` (docs/worker-protocol.md). Used by the
// orchestrator worker. Writes use a sync access handle where the browser
// has one (dedicated workers), otherwise a writable stream; reads are
// promises, which is why the orchestrator traces with traceback_begin /
// traceback_step.
import type { TileStore } from './memstore';

type Dir = FileSystemDirectoryHandle;

const PREFIX = 'aw-';
const LOCK = 'alignwave-opfs-';

/** Runs `f` while holding the Web Lock that marks directory `name` as in
 * use (so `sweepStale` in another tab leaves it alone); without Web Locks,
 * just runs it. The lock is taken before the directory is created. */
function withLock<T>(name: string, f: () => Promise<T>): Promise<T> {
  const locks = (navigator as any).locks;
  return locks?.request ? locks.request(LOCK + name, f) : f();
}

/** Whether OPFS works here (a directory can be created and removed). The
 * probe directory is an `aw-` one too, so it is locked while it exists. */
export async function opfsUsable(): Promise<boolean> {
  try {
    if (!navigator.storage?.getDirectory) return false;
    const root = await navigator.storage.getDirectory();
    const probe = `${PREFIX}probe-${Math.random().toString(36).slice(2)}`;
    return await withLock(probe, async () => {
      const d = await root.getDirectoryHandle(probe, { create: true });
      const f = await d.getFileHandle('p.bin', { create: true });
      await writeFile(f, new Uint8Array([1, 2, 3]));
      const back = new Uint8Array(await (await f.getFile()).arrayBuffer());
      await root.removeEntry(probe, { recursive: true });
      return back.length === 3 && back[2] === 3;
    });
  } catch {
    return false;
  }
}

async function writeFile(f: FileSystemFileHandle, bytes: Uint8Array) {
  const anyF = f as FileSystemFileHandle & { createSyncAccessHandle?: () => Promise<any> };
  if (typeof anyF.createSyncAccessHandle === 'function') {
    const h = await anyF.createSyncAccessHandle();
    try {
      h.truncate(0);
      h.write(bytes, { at: 0 });
      h.flush();
    } finally {
      h.close();
    }
    return;
  }
  const w = await (f as any).createWritable();
  await w.write(bytes);
  await w.close();
}

/** Removes job directories left behind by tabs that are gone (no lock held). */
export async function sweepStale(): Promise<void> {
  try {
    const root = await navigator.storage.getDirectory();
    const held = new Set<string>();
    const locks = (navigator as any).locks;
    if (locks?.query) {
      const q = await locks.query();
      for (const l of [...(q.held ?? []), ...(q.pending ?? [])]) if (l.name) held.add(l.name);
    } else {
      return; // cannot tell which directories are in use
    }
    for await (const [name] of (root as any).entries() as AsyncIterable<[string, unknown]>) {
      if (name.startsWith(PREFIX) && !held.has(LOCK + name)) {
        await root.removeEntry(name, { recursive: true }).catch(() => {});
      }
    }
  } catch {
    /* best effort */
  }
}

export class OpfsStore implements TileStore {
  readonly kind = 'opfs' as const;
  private dirs = new Map<string, Dir>();
  private index = new Map<string, Map<string, number>>();
  private size = 0;
  private releaseLock: (() => void) | null = null;

  private constructor(
    private root: Dir,
    readonly jobId: string,
    private job: Dir,
  ) {}

  /** Opens the store of job `jobId` in the directory `aw-<jobId>`. The
   * directory's lock is taken first and held until `destroy`. */
  static async open(jobId: string): Promise<OpfsStore> {
    const name = PREFIX + jobId;
    const root = await navigator.storage.getDirectory();
    let release: (() => void) | null = null;
    const locks = (navigator as any).locks;
    if (locks?.request) {
      await new Promise<void>((acquired) => {
        locks.request(LOCK + name, () => {
          acquired();
          return new Promise<void>((r) => (release = r));
        });
      });
    }
    try {
      const job = await root.getDirectoryHandle(name, { create: true });
      const s = new OpfsStore(root, name, job);
      s.releaseLock = release;
      return s;
    } catch (e) {
      (release as (() => void) | null)?.();
      throw e;
    }
  }

  get totalBytes() {
    return this.size;
  }

  private async dir(runId: string): Promise<Dir> {
    let d = this.dirs.get(runId);
    if (!d) {
      d = await this.job.getDirectoryHandle(runId, { create: true });
      this.dirs.set(runId, d);
    }
    return d;
  }

  async put(runId: string, ti: number, tj: number, bytes: Uint8Array) {
    const d = await this.dir(runId);
    const f = await d.getFileHandle(`t_${ti}_${tj}.bin`, { create: true });
    await writeFile(f, bytes);
    let s = this.index.get(runId);
    if (!s) this.index.set(runId, (s = new Map()));
    const k = `${ti}_${tj}`;
    this.size += bytes.length - (s.get(k) ?? 0);
    s.set(k, bytes.length);
  }

  async get(runId: string, ti: number, tj: number): Promise<Uint8Array | null> {
    if (!this.index.get(runId)?.has(`${ti}_${tj}`)) return null;
    const d = await this.dir(runId);
    const f = await d.getFileHandle(`t_${ti}_${tj}.bin`);
    return new Uint8Array(await (await f.getFile()).arrayBuffer());
  }

  tiles(runId: string): [number, number][] {
    return [...(this.index.get(runId)?.keys() ?? [])].map((k) => k.split('_').map(Number) as [number, number]);
  }

  runs() {
    return [...this.index.keys()];
  }

  async dropRun(runId: string) {
    for (const n of this.index.get(runId)?.values() ?? []) this.size -= n;
    this.index.delete(runId);
    this.dirs.delete(runId);
    await this.job.removeEntry(runId, { recursive: true }).catch(() => {});
  }

  async destroy() {
    this.index.clear();
    this.size = 0;
    this.dirs.clear();
    await this.root.removeEntry(this.jobId, { recursive: true }).catch(() => {});
    this.releaseLock?.();
    this.releaseLock = null;
  }
}
