// A pool of tile workers (docs/worker-protocol.md, "Pool workers"). Each
// worker has its own module instance; `run` sends one message to a free
// worker (queueing when all are busy), `broadcast` sends it to every worker
// (job `init` / free). `terminate` stops every worker and fails whatever is
// still pending, so a cancelled run leaves no worker behind.
import { TileWorkerState, errorMessage, isFatal, type TileMsg } from './tilework';

type Pending = { resolve: (v: any) => void; reject: (e: Error) => void };

/** A pool worker trapped or died: the pool is unusable and is replaced. */
export class PoolBrokenError extends Error {
  constructor(message: string) {
    super(message);
    this.name = 'PoolBrokenError';
  }
}

interface Slot {
  worker: Worker;
  inflight: number;
}

interface Queued {
  msg: any;
  transfer: Transferable[];
  pending: Pending;
}

export interface Pool {
  readonly size: number;
  run<T = any>(msg: any, transfer?: Transferable[]): Promise<T>;
  broadcast(msg: any): Promise<unknown[]>;
  terminate(): void;
}

/** Live pool workers of this instance, for the status line and tests. */
export let liveWorkers = 0;

export class WorkerPool implements Pool {
  readonly size: number;
  private slots: Slot[] = [];
  private queue: Queued[] = [];
  private pending = new Map<number, Pending>();
  private nextId = 1;
  private dead = false;
  /** A worker trapped or died; the orchestrator replaces the pool. */
  broken = false;

  constructor(size = navigator.hardwareConcurrency - 1 || 1, factory: () => Worker) {
    this.size = Math.max(1, Math.min(size, 16));
    for (let k = 0; k < this.size; k++) {
      const worker = factory();
      liveWorkers++;
      const slot: Slot = { worker, inflight: 0 };
      worker.onmessage = (ev: MessageEvent) => this.onMessage(slot, ev.data);
      worker.onerror = (ev: ErrorEvent) => {
        ev.preventDefault();
        this.broken = true;
        this.failAll(new PoolBrokenError(`a tile worker failed: ${ev.message || 'unknown error'}`));
      };
      this.slots.push(slot);
    }
  }

  private onMessage(slot: Slot, data: { type: string; id: number; value?: unknown; message?: string; fatal?: boolean }) {
    slot.inflight = Math.max(0, slot.inflight - 1);
    if (data.type === 'error' && data.fatal) {
      this.broken = true;
      this.failAll(new PoolBrokenError(data.message ?? 'a tile worker trapped'));
      return;
    }
    const p = this.pending.get(data.id);
    if (p) {
      this.pending.delete(data.id);
      if (data.type === 'error') p.reject(new Error(data.message ?? 'tile worker error'));
      else p.resolve(data.value);
    }
    this.pump();
  }

  private post(slot: Slot, msg: any, transfer: Transferable[], pending: Pending) {
    const id = this.nextId++;
    this.pending.set(id, pending);
    slot.inflight++;
    slot.worker.postMessage({ ...msg, id }, transfer);
  }

  private pump() {
    while (this.queue.length) {
      const slot = this.slots.find((s) => s.inflight === 0);
      if (!slot) return;
      const q = this.queue.shift()!;
      this.post(slot, q.msg, q.transfer, q.pending);
    }
  }

  run<T = any>(msg: any, transfer: Transferable[] = []): Promise<T> {
    if (this.dead) return Promise.reject(new Error('pool terminated'));
    return new Promise<T>((resolve, reject) => {
      this.queue.push({ msg, transfer, pending: { resolve, reject } });
      this.pump();
    });
  }

  broadcast(msg: any): Promise<unknown[]> {
    if (this.dead) return Promise.reject(new Error('pool terminated'));
    return Promise.all(
      this.slots.map(
        (slot) => new Promise((resolve, reject) => this.post(slot, msg, [], { resolve, reject })),
      ),
    );
  }

  private failAll(e: Error) {
    for (const p of this.pending.values()) p.reject(e);
    this.pending.clear();
    for (const q of this.queue) q.pending.reject(e);
    this.queue = [];
  }

  terminate() {
    if (this.dead) return;
    this.dead = true;
    for (const s of this.slots) {
      s.worker.terminate();
      liveWorkers--;
    }
    this.slots = [];
    this.failAll(new Error('pool terminated'));
  }
}

/** Limited mode's pool: the same calls, in this worker, one at a time. */
export class InlinePool implements Pool {
  readonly size = 1;
  private state = new TileWorkerState();
  private dead = false;

  async run<T = any>(msg: TileMsg): Promise<T> {
    if (this.dead) throw new Error('pool terminated');
    try {
      return this.state.handle(msg).value as T;
    } catch (e) {
      if (isFatal(e)) throw e; // this worker's own module trapped: the page restarts it
      throw new Error(errorMessage(e));
    }
  }

  async broadcast(msg: TileMsg): Promise<unknown[]> {
    return [await this.run(msg)];
  }

  terminate() {
    this.dead = true;
    this.state.freeAll();
  }
}
