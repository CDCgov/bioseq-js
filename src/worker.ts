// Web Worker pool for parallel alignments. Solves CDCgov/bioseq-js#12.

import type { Alignment, AlignmentScore, AlignOptions } from "./align";

/** A sequence as given: a string, or already-encoded symbol codes. */
export type Seq = string | ArrayLike<number>;

/** One alignment task sent to a worker. */
export interface WorkerTask {
  id: number;
  reference: Seq;
  query: Seq;
  options?: AlignOptions;
}

/** One alignment result returned from a worker. */
export interface WorkerResult {
  id: number;
  result: Alignment | AlignmentScore | null;
}

/**
 * A pool of Web Workers that can run alignments in parallel.
 *
 * Each worker is a separate thread; the pool distributes tasks across them
 * and collects results. The pool is created from a worker factory function
 * so the caller controls how workers are spawned (useful for bundlers,
 * SSR, and testing).
 */
export interface WorkerPool {
  /** Submit a task and get back a promise for its result. */
  submit(task: WorkerTask): Promise<WorkerResult>;
  /** Submit many tasks and get back promises for all results. */
  submitAll(tasks: readonly WorkerTask[]): Promise<WorkerResult[]>;
  /** Shut down all workers and free resources. */
  terminate(): void;
  /** Number of workers in the pool. */
  readonly size: number;
}

/** Options for {@link createWorkerPool}. */
export interface WorkerPoolOptions {
  /** Number of workers. Default 4. */
  size?: number;
  /**
   * Factory that returns a worker-like object with `postMessage` and
   * `onmessage`. The default factory uses `new Worker(...)` in a browser
   * or `new WebWorkerWorker(...)` in Node with `worker_threads`.
   */
  factory?: () => WorkerLike;
}

/** A minimal worker-like interface. */
export interface WorkerLike {
  postMessage(msg: unknown): void;
  onmessage: ((ev: { data: WorkerResult }) => void) | null;
  terminate(): void;
}

/**
 * Create a pool of Web Workers for parallel alignments.
 *
 * ```js
 * const pool = createWorkerPool({ size: 4 });
 * const results = await pool.submitAll(tasks);
 * pool.terminate();
 * ```
 */
export function createWorkerPool(options?: WorkerPoolOptions): WorkerPool {
  const size = options?.size ?? 4;
  const factory = options?.factory ?? defaultFactory;
  const workers: WorkerLike[] = [];
  let nextId = 0;

  for (let i = 0; i < size; i++) {
    const w = factory();
    workers.push(w);
  }

  function submit(task: WorkerTask): Promise<WorkerResult> {
    const id = task.id ?? nextId++;
    const worker = workers[id % size];
    return new Promise((resolve) => {
      worker.onmessage = (ev) => {
        resolve(ev.data);
      };
      worker.postMessage({ ...task, id });
    });
  }

  function submitAll(tasks: readonly WorkerTask[]): Promise<WorkerResult[]> {
    return Promise.all(tasks.map((t) => submit(t)));
  }

  function terminate(): void {
    for (const w of workers) w.terminate();
  }

  return {
    submit,
    submitAll,
    terminate,
    get size() {
      return size;
    },
  };
}

/** Default factory: uses `new Worker(...)` in a browser or `worker_threads` in Node. */
function defaultFactory(): WorkerLike {
  // In a browser, use the native Worker constructor.
  const g = globalThis as Record<string, unknown>;
  if (typeof g.Worker !== "undefined") {
    const W = g.Worker as new (url: string) => WorkerLike;
    return new W("./worker.js");
  }
  // In Node, use worker_threads. `require` is not on globalThis in ESM, so
  // fall back to createRequire when available.
  const createRe = g.createRequire as ((p: string) => (m: string) => unknown) | undefined;
  const req =
    (g.require as ((m: string) => unknown) | undefined) ?? (createRe ? createRe("file:///index.js") : undefined);
  if (!req) throw new Error("worker_threads is not available in this environment");
  const { Worker: NodeWorker } = req("worker_threads") as { Worker: new (path: string) => WorkerLike };
  return new NodeWorker("./worker.js");
}

/**
 * Run a batch of alignments in parallel using a worker pool.
 *
 * Convenience wrapper around `createWorkerPool` + `submitAll`.
 */
export async function alignParallel(
  tasks: readonly WorkerTask[],
  options?: WorkerPoolOptions,
): Promise<WorkerResult[]> {
  const pool = createWorkerPool(options);
  try {
    return await pool.submitAll(tasks);
  } finally {
    pool.terminate();
  }
}
