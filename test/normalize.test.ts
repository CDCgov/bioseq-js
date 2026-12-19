import { describe, expect, it } from "vitest";
import { aa24, nac, nt5 } from "../src/alphabet";
import { absPair, checkCodes, isPair, normalizeAlign, resolveBand, resolveMatrix } from "../src/normalize";

describe("normalizeAlign options", () => {
  it("absPair resolves gaps", () => {
    expect(absPair(undefined)).toEqual([1, 1]);
    expect(absPair(3)).toEqual([0, 3]);
    expect(absPair([-4, -2])).toEqual([4, 2]);
  });

  it("isPair distinguishes pairs from matrices", () => {
    expect(isPair([1, -1])).toBe(true);
    expect(isPair([[1]])).toBe(false);
    expect(isPair(undefined)).toBe(false);
  });

  it("resolveMatrix expands pairs and keeps full matrices", () => {
    expect(resolveMatrix([2, -3], nt5)[0][0]).toBe(2);
    const m = [
      [1, 0],
      [0, 1],
    ];
    expect(resolveMatrix(m, nt5)).toBe(m);
  });

  it("resolveBand widens to the length difference", () => {
    expect(resolveBand(undefined, 10, 4)).toBe(10);
    expect(resolveBand(2, 10, 4)).toBe(6);
    expect(resolveBand(8, 10, 4)).toBe(8);
  });

  it("checkCodes throws for out-of-range symbols", () => {
    expect(() => checkCodes([0, 1, 5], 4, "X")).toThrow(RangeError);
    expect(() => checkCodes([0, 1], 4, "X")).not.toThrow();
  });

  it("normalizeAlign encodes strings and validates mode", () => {
    const r = normalizeAlign("ACGT", "ACG", {});
    expect(r.tlen).toBe(4);
    expect(r.qlen).toBe(3);
    expect(() => normalizeAlign("ACGT", "ACG", { mode: "bogus" as never })).toThrow(TypeError);
  });

  it("normalizeAlign resolves the nac ambiguity matrix neutrally", () => {
    const r = normalizeAlign("ACGT", "ACG", { table: nac });
    // Ambiguity codes score 0 against a different base but keep exact matches.
    expect(r.matrix[15][0]).toBe(0); // N vs A
    expect(r.matrix[0][0]).toBe(1); // A vs A
  });

  it("normalizeAlign keeps aa24 + BLOSUM62 usable", () => {
    const r = normalizeAlign("ARN", "ARN", { table: aa24 });
    expect(r.nsym).toBe(24);
  });

  it("preset protein sets aa24 + BLOSUM62 + gap [11,1]", () => {
    const r = normalizeAlign("ARN", "ARN", { preset: "protein" });
    expect(r.nsym).toBe(24);
    expect(r.gapOpen).toBe(11);
    expect(r.gapExtend).toBe(1);
  });
});
