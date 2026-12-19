import { describe, expect, it } from "vitest";
import { matrixStore, packedStore } from "../src/traceback";

describe("packedStore", () => {
  it("round-trips direction bits", () => {
    const store = packedStore(4, 8, () => 0);
    store.set(1, 2, 7);
    expect(store.get(1, 2)).toBe(7);
    store.set(3, 5, 255);
    expect(store.get(3, 5)).toBe(255);
  });

  it("returns 0 for unset cells", () => {
    const store = packedStore(4, 8, () => 0);
    expect(store.get(0, 0)).toBe(0);
  });

  it("respects the band offset", () => {
    const store = packedStore(4, 8, (i) => i);
    store.set(2, 5, 3);
    expect(store.get(2, 5)).toBe(3);
    expect(store.get(2, 4)).toBe(0);
  });
});

describe("matrixStore", () => {
  it("exposes H, E, F matrices", () => {
    const store = matrixStore(3, 4);
    expect(store.H).toBeInstanceOf(Int32Array);
    expect(store.E).toBeInstanceOf(Int32Array);
    expect(store.F).toBeInstanceOf(Int32Array);
    expect(store.H.length).toBe((3 + 1) * (4 + 1));
  });

  it("set and get are no-ops", () => {
    const store = matrixStore(3, 4);
    store.set(1, 1, 5);
    expect(store.get(1, 1)).toBe(0);
  });
});
