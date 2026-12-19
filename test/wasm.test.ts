import { describe, expect, it } from "vitest";
import { align, alignWasm, createWasmBackend } from "../src/index";

describe("WASM SIMD kernel stub (#10)", () => {
  it("createWasmBackend returns a stub with isWasm false", () => {
    const backend = createWasmBackend();
    expect(backend.isWasm).toBe(false);
  });

  it("stub align matches the JS kernel", () => {
    const backend = createWasmBackend();
    const r = backend.align("ACGT", "CG");
    expect(r).toEqual(align("ACGT", "CG"));
  });

  it("alignWasm matches the JS kernel", () => {
    const r = alignWasm("ACGT", "CG");
    expect(r).toEqual(align("ACGT", "CG"));
  });

  it("alignWasm scoreOnly works", () => {
    const r = alignWasm("ACGT", "CG", { scoreOnly: true });
    expect(r).not.toBeNull();
    expect(typeof r!.score).toBe("number");
  });
});
