import { describe, expect, it } from "vitest";
import { alignSeeded, seed } from "../src/index";

describe("k-mer seeding (#19)", () => {
  it("finds exact k-mer matches", () => {
    const seeds = seed("ACGTACGT", "ACGT", { k: 4 });
    expect(seeds.length).toBeGreaterThan(0);
    expect(seeds[0]).toEqual({ refStart: 0, queryStart: 0, length: 4 });
  });

  it("respects k", () => {
    expect(seed("ACGT", "ACG", { k: 5 })).toEqual([]);
    expect(seed("ACGT", "ACGT", { k: 4 })).toHaveLength(1);
  });

  it("respects maxSeeds", () => {
    const seeds = seed("AAAA", "AAAA", { k: 2, maxSeeds: 2 });
    expect(seeds).toHaveLength(2);
  });

  it("respects diagonalBand", () => {
    const seeds = seed("ACGTACGT", "ACGT", { k: 4, diagonalBand: 1 });
    expect(seeds.every((s) => Math.abs(s.refStart - s.queryStart) <= 1)).toBe(true);
  });

  it("alignSeeded returns null when no seeds", () => {
    expect(alignSeeded("AAAA", "CCCC", { k: 4 })).toBeNull();
  });

  it("alignSeeded aligns when seeds exist", () => {
    const r = alignSeeded("ACGTACGT", "ACGT", { k: 4 });
    expect(r).not.toBeNull();
    expect(r!.score).toBeGreaterThan(0);
  });

  it("alignSeeded scoreOnly works", () => {
    const r = alignSeeded("ACGTACGT", "ACGT", { k: 4, scoreOnly: true });
    expect(r).not.toBeNull();
    expect(typeof r!.score).toBe("number");
  });
});
