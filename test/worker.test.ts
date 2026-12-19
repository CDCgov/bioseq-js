import { describe, expect, it } from "vitest";
import { createWorkerPool, type WorkerLike, type WorkerResult } from "../src/index";

describe("Web Worker pool (#12)", () => {
  it("creates a pool with the right size", () => {
    const pool = createWorkerPool({ size: 2, factory: () => fakeWorker() });
    expect(pool.size).toBe(2);
    pool.terminate();
  });

  it("submits a task and gets a result", async () => {
    const pool = createWorkerPool({ size: 1, factory: () => fakeWorker() });
    const result = await pool.submit({ id: 0, reference: "ACGT", query: "ACGT" });
    expect(result.id).toBe(0);
    pool.terminate();
  });

  it("submits many tasks", async () => {
    const pool = createWorkerPool({ size: 2, factory: () => fakeWorker() });
    const results = await pool.submitAll([
      { id: 0, reference: "ACGT", query: "ACGT" },
      { id: 1, reference: "ACGT", query: "CG" },
    ]);
    expect(results).toHaveLength(2);
    pool.terminate();
  });

  it("terminates all workers", () => {
    const workers: ReturnType<typeof fakeWorker>[] = [];
    const pool = createWorkerPool({
      size: 3,
      factory: () => {
        const w = fakeWorker();
        workers.push(w);
        return w;
      },
    });
    expect(workers).toHaveLength(3);
    pool.terminate();
    expect(workers.every((w) => w.terminated)).toBe(true);
  });
});

function fakeWorker(): WorkerLike & { terminated: boolean } {
  let terminated = false;
  return {
    postMessage(msg: unknown) {
      const id = (msg as { id: number }).id;
      setTimeout(() => {
        if (this.onmessage) this.onmessage({ data: { id, result: null } as WorkerResult });
      }, 0);
    },
    onmessage: null,
    terminate() {
      terminated = true;
    },
    get terminated() {
      return terminated;
    },
  };
}
