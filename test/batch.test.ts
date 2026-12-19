import { describe, expect, it } from "vitest";
import { align, alignMany, createAligner } from "../src/index";

describe("batch alignment (#11)", () => {
  const ref = "ATAGCTAGCTAGCATAAGC";
  const queries = ["AGCTAcCGCAT", "ACGT", "TTTT", "GGGG"];

  it("alignMany matches individual align calls", () => {
    const batch = alignMany(ref, queries);
    for (let i = 0; i < queries.length; i++) {
      expect(batch[i]).toEqual(align(ref, queries[i]));
    }
  });

  it("createAligner.alignMany matches individual align calls", () => {
    const aligner = createAligner(ref);
    const batch = aligner.alignMany(queries);
    for (let i = 0; i < queries.length; i++) {
      expect(batch[i]).toEqual(align(ref, queries[i]));
    }
  });

  it("createAligner.align matches individual align calls", () => {
    const aligner = createAligner(ref);
    for (const q of queries) {
      expect(aligner.align(q)).toEqual(align(ref, q));
    }
  });

  it("reports the fixed sequence length", () => {
    expect(createAligner(ref).length).toBe(ref.length);
    expect(createAligner("ACGT").length).toBe(4);
  });

  it("passes options through", () => {
    const opts = { mode: "global" as const, gap: [2, 1] as const };
    const batch = alignMany(ref, queries, opts);
    for (let i = 0; i < queries.length; i++) {
      expect(batch[i]).toEqual(align(ref, queries[i], opts));
    }
  });

  it("handles empty query lists", () => {
    expect(alignMany(ref, [])).toEqual([]);
    expect(createAligner(ref).alignMany([])).toEqual([]);
  });

  it("supports fixed:'query' to align queries as the reference", () => {
    const fixed = "ACGT";
    const aligner = createAligner(fixed, { fixed: "query" });
    // With fixed:"query", the fixed sequence is the query side.
    expect(aligner.align("ACGT")).toEqual(align("ACGT", fixed));
    expect(aligner.length).toBe(fixed.length);
  });

  it("applies stored options to align and alignMany", () => {
    const opts = { mode: "global" as const, gap: [2, 1] as const };
    const aligner = createAligner(ref, opts);
    expect(aligner.align("ACGT")).toEqual(align(ref, "ACGT", opts));
    expect(aligner.alignMany(["ACGT"])).toEqual(alignMany(ref, ["ACGT"], opts));
  });

  it("per-call options override stored options", () => {
    const aligner = createAligner(ref, { mode: "global" });
    expect(aligner.align("ACGT", { mode: "local" })).toEqual(align(ref, "ACGT", { mode: "local" }));
  });
});
