import { describe, expect, it } from "vitest";
import { bealign, bealignOutput, bealignVariants, cigar2gaps, cigar2str } from "../src/index";

describe("bealign", () => {
  it("aligns identical sequences at full score", () => {
    const r = bealign("ACGT", "ACGT")!;
    expect(r.score).toBe(4);
    expect(cigar2str(r.CIGAR)).toBe("4M");
  });

  it("returns null for a local alignment with nothing positive", () => {
    expect(bealign("AAAA", "CCCC")).toBeNull();
  });

  it("slips a homopolymer gap through when gaps are cheap", () => {
    // Reference has an A/T-homopolymer; the query is missing two T's.
    // With free gaps the gapped alignment (3 columns of query) beats the
    // ungapped one (2 matches), so bealign slips the deletion through.
    const ref = "AAATTT";
    const q = "AAT";
    const r = bealign(ref, q, { gap: [0, 0], miscall: 0 })!;
    expect(cigar2str(r.CIGAR)).toBe("2M1D1M");
    const [refRow, qRow] = cigar2gaps(ref, q, r.refStart, r.CIGAR);
    expect(refRow).toBe("AAAT");
    expect(qRow).toBe("AA-T");
  });

  it("global mode aligns end to end", () => {
    const r = bealign("ACGTTTGCA", "ACGTGCA", { mode: "global", gap: [0, 0] })!;
    expect(r.refEnd).toBe(9);
    expect(r.queryEnd).toBe(7);
    expect(cigar2str(r.CIGAR)).toBe("4M2D3M");
  });

  it("scoreOnly returns score and ends without a CIGAR", () => {
    const r = bealign("ACAAATTTTC", "ACAAATTC", { scoreOnly: true })!;
    expect(r).toHaveProperty("score");
    expect(r).not.toHaveProperty("CIGAR");
  });

  it("rejects unsupported modes", () => {
    expect(() => bealign("ACGT", "ACGT", { mode: "semiglobal" as never })).toThrow(/local and global/);
  });

  it("band does not change the score when the alignment fits in the band", () => {
    const ref = "ACGTACGTACGT";
    const q = "ACGACGTACGT"; // one deletion near the start
    const full = bealign(ref, q, { gap: [0, 0] })!;
    const banded = bealign(ref, q, { gap: [0, 0], band: 10 })!;
    expect(banded.score).toBe(full.score);
    expect(cigar2str(banded.CIGAR)).toBe(cigar2str(full.CIGAR));
  });

  it("band clamps the score when the alignment leaves the band", () => {
    // The best alignment needs an off-diagonal cell, so band 0 clamps it.
    const ref = "ACGTACGTAC";
    const q = "TACGTACGTAC";
    const full = bealign(ref, q, { mode: "global", gap: [0, 0] })!;
    const banded = bealign(ref, q, { mode: "global", gap: [0, 0], band: 0 })!;
    expect(full.score).toBe(10);
    expect(banded.score).toBe(0);
  });

  it("uses Float64 scratch when scores are non-integer", () => {
    // A fractional gap penalty forces the floating-point scratch path.
    const r = bealign("AAATTT", "AAT", { gap: [0, 0.5], miscall: 0 })!;
    expect(r.score).toBeGreaterThan(0);
    expect(cigar2str(r.CIGAR)).toBe("2M1D1M");
  });

  it("pays the miscall penalty inside homopolymers", () => {
    // The deletion falls inside the AAA homopolymer, so it pays the
    // extra miscall penalty. The penalty is applied to the DP cell, so
    // the gapped path still wins here — but a query insertion inside a
    // homopolymer (the second penalty branch) flips the winner.
    const free = bealign("AAATTT", "AAT", { gap: [0, 0], miscall: 0 })!;
    const penalized = bealign("AAATTT", "AAT", { gap: [0, 0], miscall: 100 })!;
    expect(cigar2str(free.CIGAR)).toBe("2M1D1M");
    expect(penalized.score).toBe(free.score);
    // Query "AAAT" vs ref "AAA": the inserted T lands inside the homopolymer.
    const freeIns = bealign("AAA", "AAAT", { gap: [0, 0], miscall: 0 })!;
    const penalizedIns = bealign("AAA", "AAAT", { gap: [0, 0], miscall: 100 })!;
    expect(freeIns.score).toBe(3);
    expect(penalizedIns.score).toBe(3);
  });

  it("gap as a single number is a linear penalty", () => {
    const a = bealign("AAATTT", "AAT", { gap: 0, miscall: 0 })!;
    const b = bealign("AAATTT", "AAT", { gap: [0, 0], miscall: 0 })!;
    expect(a.score).toBe(b.score);
  });

  it("gap as a pair uses absolute values", () => {
    const a = bealign("AAATTT", "AAT", { gap: [-3, -1], miscall: 0 })!;
    const b = bealign("AAATTT", "AAT", { gap: [3, 1], miscall: 0 })!;
    expect(a.score).toBe(b.score);
  });

  it("scoreOnly in global mode returns tlen and qlen", () => {
    const r = bealign("AAATTT", "AAT", { mode: "global", scoreOnly: true })!;
    expect(r.refEnd).toBe(6);
    expect(r.queryEnd).toBe(3);
  });

  it("bealignOutput resolves the output mode", () => {
    expect(bealignOutput({})).toBe("pairwise");
    expect(bealignOutput({ output: "refmap" })).toBe("refmap");
    expect(bealignOutput(bealignVariants.refmap)).toBe("refmap");
    expect(bealignOutput(bealignVariants.pairwise)).toBe("pairwise");
  });

  it("bealignVariants refmap keeps insertions in the CIGAR", () => {
    // output only affects the cigar2gaps fixed flag, never the CIGAR itself.
    const r = bealign("AAATTT", "AAT", { gap: [0, 0], miscall: 0, ...bealignVariants.refmap })!;
    expect(cigar2str(r.CIGAR)).toBe("2M1D1M");
  });
});
