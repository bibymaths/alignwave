// The UI thread's handle on the orchestrator worker: request/response by
// id, progress and status events. Cancel asks the orchestrator to stop; if
// it does not answer quickly (it is inside a whole-job call such as the gap
// search), the worker is terminated, which also ends its pool, and a fresh
// one is booted, so no worker is left running.
import OrchestratorWorker from '../workers/orchestrator.worker.ts?worker&inline';
import type { BootInfo, ProgressEvent } from './types';

type Pending = { resolve: (v: any) => void; reject: (e: Error) => void; type: string };

export class CancelledError extends Error {
  constructor() {
    super('cancelled');
    this.name = 'CancelledError';
  }
}

export interface StatusEvent {
  workers: number;
  active: boolean;
}

export class Orchestrator {
  private worker!: Worker;
  private pending = new Map<number, Pending>();
  private nextId = 1;
  private bootInfo: BootInfo | null = null;
  onProgress: (jobId: string, e: ProgressEvent) => void = () => {};
  onStatus: (s: StatusEvent) => void = () => {};
  onCrash: (message: string) => void = () => {};

  constructor(
    private module: WebAssembly.Module,
    private limited: boolean,
  ) {
    this.spawn();
  }

  private spawn() {
    this.worker = new OrchestratorWorker();
    this.worker.onmessage = (ev) => this.onMessage(ev.data);
    this.worker.onerror = (ev) => {
      ev.preventDefault();
      const msg = `the orchestrator worker failed: ${ev.message || 'unknown error'}`;
      for (const p of this.pending.values()) p.reject(new Error(msg));
      this.pending.clear();
      this.onCrash(msg);
    };
  }

  private onMessage(d: any) {
    if (d.type === 'progress') return this.onProgress(d.job_id, d.event);
    if (d.type === 'status') return this.onStatus({ workers: d.workers, active: d.active });
    const p = this.pending.get(d.id);
    if (!p) return;
    this.pending.delete(d.id);
    if (d.type === 'error') p.reject(d.cancelled ? new CancelledError() : new Error(d.message));
    else p.resolve(d.value);
  }

  call<T = any>(type: string, payload: Record<string, unknown> = {}, transfer: Transferable[] = []): Promise<T> {
    const id = this.nextId++;
    return new Promise<T>((resolve, reject) => {
      this.pending.set(id, { resolve, reject, type });
      try {
        this.worker.postMessage({ type, id, ...payload }, transfer);
      } catch (e) {
        this.pending.delete(id);
        reject(e instanceof Error ? e : new Error(String(e)));
      }
    });
  }

  async boot(): Promise<BootInfo> {
    try {
      this.bootInfo = await this.call<BootInfo>('boot', { module: this.module, limited: this.limited });
    } catch (e) {
      if (e instanceof DOMException && e.name === 'DataCloneError') {
        throw new Error('this browser cannot hand the compiled module to a worker');
      }
      throw e;
    }
    return this.bootInfo;
  }

  get info(): BootInfo | null {
    return this.bootInfo;
  }

  /** Stops the running job. Resolves once nothing runs any more. */
  async cancel(graceMs = 600): Promise<void> {
    const running = [...this.pending.entries()].filter(([, p]) => p.type === 'run_pairwise' || p.type === 'run_msa');
    const ack = this.call('cancel').catch(() => {});
    const settled = Promise.all(running.map(([, p]) => new Promise<void>((r) => {
      const { resolve, reject } = p;
      p.resolve = (v) => { resolve(v); r(); };
      p.reject = (e) => { reject(e); r(); };
    })));
    const done = await Promise.race([
      Promise.all([ack, settled]).then(() => true),
      new Promise<boolean>((r) => setTimeout(() => r(false), graceMs)),
    ]);
    if (done) return;
    // Busy in a whole-job call: end the worker (and with it its pool).
    this.worker.terminate();
    for (const p of this.pending.values()) p.reject(new CancelledError());
    this.pending.clear();
    this.onStatus({ workers: 0, active: false });
    this.spawn();
    await this.boot();
    await this.call('cleanup').catch(() => {});
  }

  terminate() {
    this.worker.terminate();
  }
}
