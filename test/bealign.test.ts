import { describe, expect, it } from "vitest";
import { bealign, cigar2gaps, cigar2str } from "../src/index";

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
});
