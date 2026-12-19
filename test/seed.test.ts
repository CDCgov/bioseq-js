import { describe, expect, it } from "vitest";
import { align, alignSeeded, seed } from "../src/index";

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

  it("maxSeeds 0 returns no seeds", () => {
    expect(seed("ACGT", "ACGT", { k: 4, maxSeeds: 0 })).toEqual([]);
  });

  it("minSeeds gates alignSeeded", () => {
    // Two seeds exist; minSeeds 3 rejects them.
    expect(alignSeeded("ACGTACGT", "ACGT", { k: 4, minSeeds: 3 })).toBeNull();
    // minSeeds 2 (the actual count) keeps them.
    expect(alignSeeded("ACGTACGT", "ACGT", { k: 4, minSeeds: 2 })).not.toBeNull();
    // minSeeds 0 with no seeds still aligns (0 seeds >= 0).
    expect(alignSeeded("AAAA", "CCCC", { k: 4, minSeeds: 0, mode: "global" })).not.toBeNull();
  });

  it("alignSeeded band covers the full sequences", () => {
    // A seed span narrower than the sequences must not cut the alignment.
    const ref = "AAAAAAAAAAGATTACAAAA";
    const q = "GATTACAXXXX";
    const seeded = alignSeeded(ref, q, { k: 4, mode: "global" })!;
    const unbanded = align(ref, q, { mode: "global" })!;
    expect(seeded.score).toBe(unbanded.score);
  });

  it("alignSeeded honours an explicit band", () => {
    const ref = "AAAAAAAAAAGATTACAAAA";
    const q = "GATTACAXXXX";
    expect(alignSeeded(ref, q, { k: 4, mode: "global", band: 20 })!.score).toBe(
      align(ref, q, { mode: "global", band: 20 })!.score,
    );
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
