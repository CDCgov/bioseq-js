import * as fc from "fast-check";
import { describe, expect, it } from "vitest";
import { aa24, align, alignWith, BLOSUM62, cigar2str, nac } from "../src/index";
import { legacy, rescore, scoring, seqPair, subFn } from "./helpers";
import { referenceScore } from "./reference";

describe("README quick start", () => {
  it("aligns the documented example", () => {
    const r = align("ATAGCTAGCTAGCATAAGC", "AGCTAcCGCAT")!;
    expect(r.score).toBe(6);
    expect(r.position).toBe(6);
    expect(cigar2str(r.CIGAR)).toBe("5M2I4M");
  });
  it("legacy positional signature equals the options form", () => {
    const a = align("ATAGCTAGCTAGCATAAGC", "AGCTAcCGCAT", true, [2, -3], [4, 2]);
    const b = align("ATAGCTAGCTAGCATAAGC", "AGCTAcCGCAT", { mode: "local", matrix: [2, -3], gap: [4, 2] });
    expect(a).toEqual(b);
    const g1 = align("ACGTTGCA", "ACGTGCA", false, [1, -1], [1, 1], 3, null);
    const g2 = align("ACGTTGCA", "ACGTGCA", { mode: "global", band: 3 });
    expect(g1).toEqual(g2);
    expect(align("ACGT", "ACGT")).toEqual(align("ACGT", "ACGT", { mode: "local" }));
  });
  it("alignWith is the same function as the options form", () => {
    expect(alignWith("ACGT", "CG")).toEqual(align("ACGT", "CG"));
  });
});

describe("local", () => {
  it("returns null when everything mismatches", () => {
    expect(align("AAAA", "CCCC")).toBeNull();
    expect(align("AAAA", "CCCC", { scoreOnly: true })).toBeNull();
  });
  it("soft-clips unaligned query ends", () => {
    const r = align("GGGGACGTACGTGGGG", "TTTACGTACGTTTT")!;
    expect(cigar2str(r.CIGAR)).toBe("3S8M3S");
    expect(r.queryStart).toBe(3);
    expect(r.queryEnd).toBe(11);
    expect(r.refStart).toBe(4);
    expect(r.refEnd).toBe(12);
  });
  it("empty inputs give null", () => {
    expect(align("", "")).toBeNull();
    expect(align("", "ACGT")).toBeNull();
    expect(align("ACGT", "")).toBeNull();
  });
});

describe("global", () => {
  it("linear traceback has the same score and rescoring CIGAR", () => {
    for (const [ref, query] of [
      ["ACGTACGTACGT", "ACGT"],
      ["ACGT", "ACGT"],
      ["ACGTTGCA", "ACGTGCA"],
      ["", "AA"],
    ]) {
      const quadratic = align(ref, query, { mode: "global", gap: [1, 1] })!;
      const linear = align(ref, query, { mode: "global", gap: [1, 1], traceback: "linear" })!;
      expect(linear.score).toBe(quadratic.score);
      expect(rescore(ref, query, linear, subFn(1, -1), 1, 1)).toBe(linear.score);
    }
  });
  it("linear traceback works for semiglobal mode", () => {
    const ref = "TTTTGATTACATTTT";
    const query = "GATTACA";
    const linear = align(ref, query, { mode: "semiglobal", gap: [1, 1], traceback: "linear" })!;
    const quadratic = align(ref, query, { mode: "semiglobal", gap: [1, 1] })!;
    expect(linear.score).toBe(quadratic.score);
    // The linear traceback for semiglobal may produce a different CIGAR but same score.
    expect(linear.score).toBe(7);
  });
  it("empty vs empty", () => {
    const r = align("", "", { mode: "global" })!;
    expect(r.score).toBe(0);
    expect(r.CIGAR).toEqual([]);
  });
  it("empty query is one deletion", () => {
    const r = align("ACG", "", { mode: "global" })!;
    expect(r.score).toBe(-4);
    expect(cigar2str(r.CIGAR)).toBe("3D");
  });
  it("aligns end to end", () => {
    const r = align("ACGT", "ACGT", { mode: "global" })!;
    expect(r).toMatchObject({ score: 4, refStart: 0, refEnd: 4, queryStart: 0, queryEnd: 4 });
    expect(cigar2str(r.CIGAR)).toBe("4M");
  });
  it("regression: insertion directly followed by deletion pays two full gap costs (E[0] fix)", () => {
    // mismatch costs 5, so the best alignment of C vs A is an insertion plus a deletion: -(1) + -(1).
    // bioseq 0.1.5 reported -1 because its initial E[0] omitted one extension penalty.
    const opts = { mode: "global", matrix: [1, -5], gap: [0, 1] } as const;
    const r = align("C", "A", opts)!;
    expect(r.score).toBe(-2);
    expect(referenceScore("C", "A", subFn(1, -5), 0, 1, "global")).toBe(-2);
    expect(rescore("C", "A", r, subFn(1, -5), 0, 1)).toBe(-2);
    expect(legacy.align("C", "A", false, [1, -5], [0, 1]).score).toBe(-1); // the legacy bug
  });
  it("the E[0] fix is found by search too (new always equals oracle)", () => {
    fc.assert(
      fc.property(
        seqPair.filter(([r, q]) => r.length > 0 && q.length > 0),
        scoring,
        ([r, q], s) => {
          const res = align(r, q, { mode: "global", matrix: [s.match, s.mismatch], gap: [s.open, s.extend] })!;
          expect(res.score).toBe(referenceScore(r, q, subFn(s.match, s.mismatch), s.open, s.extend, "global"));
        },
      ),
      { numRuns: 200 },
    );
  });
});

describe("semiglobal", () => {
  it("finds an exact substring at the right offset", () => {
    const r = align("TTTTGATTACATTTT", "GATTACA", { mode: "semiglobal" })!;
    expect(r).toMatchObject({ score: 7, refStart: 4, refEnd: 11, queryStart: 0, queryEnd: 7, position: 4 });
    expect(cigar2str(r.CIGAR)).toBe("7M");
  });
  it("empty query scores 0", () => {
    const r = align("ACGT", "", { mode: "semiglobal" })!;
    expect(r.score).toBe(0);
    expect(r.CIGAR).toEqual([]);
  });
  it("whole query is aligned even when it is poor", () => {
    const r = align("AAAA", "CCCC", { mode: "semiglobal" })!;
    expect(r.score).toBe(-4);
    expect(r.queryEnd - r.queryStart).toBe(4);
  });
  it("ignores band", () => {
    expect(align("TTTTTTTTGATTACA", "GATTACA", { mode: "semiglobal", band: 1 })).toEqual(
      align("TTTTTTTTGATTACA", "GATTACA", { mode: "semiglobal" }),
    );
  });
});

describe("band initialisation regressions (j >= w off-by-one inherited from ksw)", () => {
  it("global with empty reference and non-empty query scores one insertion", () => {
    const r = align("", "ACG", { mode: "global" })!;
    expect(r.score).toBe(-4);
    expect(cigar2str(r.CIGAR)).toBe("3I");
  });
  it("semiglobal with empty reference and non-empty query scores one insertion", () => {
    const r = align("", "ACG", { mode: "semiglobal" })!;
    expect(r.score).toBe(-4);
    expect(cigar2str(r.CIGAR)).toBe("3I");
  });
  it("a path may not leave the band through the first row (found by fast-check)", () => {
    // band 0 widens to 1; "2I3D" passes through cell (-1, 1), which is outside the band
    const r = align("AAA", "TC", { mode: "global", matrix: [1, -3], gap: [1, 1], band: 0 })!;
    expect(r.score).toBe(-8);
    expect(cigar2str(r.CIGAR)).not.toBe("2I3D"); // the only -7 path, which is out of band
  });
  it("a path running along the very edge of the band is allowed (band init off by one)", () => {
    // best path: 1 leading insertion, 9 matches on diagonal offset +1, 1 trailing deletion; all within |i-j| <= 1
    const ref = "CGTACGTTGA";
    const query = "ACGTACGTTG";
    expect(align(ref, query, { mode: "global", band: 1 })!.score).toBe(
      align(ref, query, { mode: "global", band: 2 })!.score,
    );
  });
});

describe("banding", () => {
  it("band restricts the search (legacy ignored it)", () => {
    const core = "GATTACAGATTACAGGT";
    const ref = `CCCCCCCC${core}`;
    const query = `${core}CCCCCCCC`;
    const unbanded = align(ref, query, { mode: "global" })!;
    const narrow = align(ref, query, { mode: "global", band: 2 })!;
    const wide = align(ref, query, { mode: "global", band: 20 })!;
    expect(narrow.score).toBeLessThan(unbanded.score);
    expect(wide).toEqual(unbanded);
    expect(narrow.CIGAR).not.toEqual(unbanded.CIGAR);
    // legacy 0.1.5 silently ignored the band
    const old = legacy.align(ref, query, false, [1, -1], [1, 1], 2);
    expect(old.score).toBe(unbanded.score);
  });
  it("is widened to the length difference", () => {
    const r = align("ACGTACGTACGT", "ACGT", { mode: "global", band: 0 })!;
    expect(r.score).toBe(align("ACGTACGTACGT", "ACGT", { mode: "global" })!.score);
  });
  it("negative or null band means unbanded", () => {
    expect(align("ACGTTGCA", "ACGTGCA", { band: -1 })).toEqual(align("ACGTTGCA", "ACGTGCA"));
  });
});

describe("scoreOnly", () => {
  it("returns only score and ends", () => {
    const r = align("ATAGCTAGCTAGCATAAGC", "AGCTAcCGCAT", { scoreOnly: true })!;
    expect(r).toEqual({ score: 6, refEnd: 15, queryEnd: 11 });
  });
  it("throws RangeError when the traceback matrix would overflow", () => {
    // 2^31 cells: e.g. 100000 x 21475. The check runs before the DP, so
    // this throws immediately without computing the matrix.
    const ref = "A".repeat(100000);
    const qry = "C".repeat(21475);
    expect(() => align(ref, qry)).toThrow(RangeError);
  });
});

describe("protein alignment", () => {
  const ref = "MKTAYIAKQRQISFVKSHFSRQ";
  const query = "MKTAYIAKQRQISFVKSHFSRQ".replace("ISF", "IF").replace("TAY", "TWY");
  const sub = (a: string, b: string) => BLOSUM62[aa24[a.charCodeAt(0)]][aa24[b.charCodeAt(0)]];
  for (const mode of ["local", "global", "semiglobal"] as const) {
    it(`${mode} matches oracle with aa24 + BLOSUM62`, () => {
      const r = align(ref, query, { mode, matrix: BLOSUM62, table: aa24, gap: [11, 1] })!;
      expect(r.score).toBe(referenceScore(ref, query, sub, 11, 1, mode));
      expect(rescore(ref, query, r, sub, 11, 1)).toBe(r.score);
    });
  }
  it("default matrix works with aa24 (24 symbols)", () => {
    expect(align("ARND", "ARND", { table: aa24 })!.score).toBe(4);
  });
  it("lower-case protein works", () => {
    expect(align("arndceq", "ARNDCEQ", { table: aa24, matrix: BLOSUM62 })).toEqual(
      align("ARNDCEQ", "ARNDCEQ", { table: aa24, matrix: BLOSUM62 }),
    );
  });
});

describe("matrix / table mismatches", () => {
  it("throws RangeError when a symbol code exceeds the matrix", () => {
    const m4 = [
      [1, -1, -1, -1],
      [-1, 1, -1, -1],
      [-1, -1, 1, -1],
      [-1, -1, -1, 1],
    ];
    expect(() => align("ACGN", "ACGT", { matrix: m4 })).toThrow(RangeError);
    expect(() => align("ACGT", "ACGN", { matrix: m4 })).toThrow(RangeError);
    expect(align("ACGT", "ACGT", { matrix: m4 })!.score).toBe(4);
  });
  it("table codes only need to fit inside the matrix", () => {
    expect(() => align("ACGT", "ACGT", { table: nac, matrix: BLOSUM62 })).not.toThrow();
    // nac maps unknown characters to 16, still < 24
    expect(() => align("ACGT-", "ACGT", { table: nac, matrix: BLOSUM62 })).not.toThrow();
    // '*' encodes to 23 with aa24, outside a 1x1 matrix
    expect(() => align("ACGT*", "ACGT", { table: aa24, matrix: [[1]] })).toThrow(RangeError);
  });
  it("scores nac ambiguity codes as neutral, not mismatches (#5)", () => {
    // Ambiguity codes (R, Y, ..., N) are neutral (0) against any base with nac.
    expect(align("ACGTA", "ACGTA", { mode: "global", table: nac })!.score).toBe(5);
    expect(align("ACGTN", "ACGTA", { mode: "global", table: nac })!.score).toBe(4);
    expect(align("ACGTR", "ACGTA", { mode: "global", table: nac })!.score).toBe(4);
    // nt5 keeps its neutral unknown too.
    expect(align("ACGTN", "ACGTA", { mode: "global" })!.score).toBe(4);
  });
});

describe("input handling", () => {
  it("unknown mode throws TypeError", () => {
    // biome-ignore lint/suspicious/noExplicitAny: deliberately invalid
    expect(() => align("ACGT", "ACGT", { mode: "bogus" as any })).toThrow(TypeError);
  });
  it("applies XDrop/ZDrop cutoffs to local alignment", () => {
    // A long local alignment whose score dips below the running maximum.
    const ref = "ACGTACGTACGTACGT";
    const q = " ACGT ACGT ACGT".replace(/ /g, "");
    const noCut = align(ref, q, { mode: "local" })!;
    const cut = align(ref, q, { mode: "local", xDrop: 2 })!;
    expect(cut.score).toBeLessThanOrEqual(noCut.score);
    // zDrop 0 keeps everything; a large zDrop discards the alignment.
    expect(align(ref, q, { mode: "local", zDrop: 0 })!.score).toBe(noCut.score);
    expect(align(ref, q, { mode: "local", zDrop: 1000 })).toBeNull();
  });
  it("treats GT-AG intron boundaries as low-cost gaps in splice mode", () => {
    // Exons AAACGT / TTTTCGT separated by a GT...AG intron.
    const ref = "AAACGTGTTTTCAGTTTTCGT";
    const q = "AAACGTTTTCGT";
    const splice = align(ref, q, { mode: "splice", gap: [5, 1] })!;
    const local = align(ref, q, { mode: "local", gap: [5, 1] })!;
    // Splice bridges the intron with a cheaper gap, so it scores at least as well.
    expect(splice.score).toBeGreaterThanOrEqual(local.score);
    // The splice result spans the intron (starts at the donor), unlike local.
    expect(splice.refStart).toBe(0);
  });
  it("aligns the reverse complement with strand", () => {
    const ref = "ACGTTTACG";
    const q = "CGTAA"; // reverse complement of TTACG, a reference substring
    expect(align(ref, q, { strand: "+" })!.score).toBe(3);
    expect(align(ref, q, { strand: "-" })!.score).toBe(5);
    expect(align(ref, q, { strand: "-" })!.strand).toBe("-");
    expect(align(ref, q, { strand: "both" })!.score).toBe(5);
    // strand is invalid with a protein table.
    expect(() => align("ARN", "ARN", { strand: "-", table: aa24 })).toThrow(TypeError);
  });
  it("accepts pre-encoded sequences", () => {
    expect(align([0, 1, 2, 3], [1, 2])).toEqual(align("ACGT", "CG"));
  });
  it("unknown characters (N) score zero", () => {
    expect(align("ACNGT", "ACNGT")!.score).toBe(4);
  });
  it("gap given as a single number is a linear penalty", () => {
    const a = align("ACGTTGCA", "ACGTGCA", { mode: "global", gap: 2 })!;
    const b = align("ACGTTGCA", "ACGTGCA", { mode: "global", gap: [0, 2] })!;
    expect(a).toEqual(b);
  });
  it("gap signs are ignored", () => {
    expect(align("ACGTTGCA", "ACGTGCA", { gap: [-3, -1] })).toEqual(align("ACGTTGCA", "ACGTGCA", { gap: [3, 1] }));
  });
  it("splice mode treats GT-AG boundaries as low-cost gaps", () => {
    const ref = "AAACGTGTTTTCAGTTTTCGT";
    const q = "AAACGTTTTCGT";
    const splice = align(ref, q, { mode: "splice", gap: [5, 1] })!;
    const local = align(ref, q, { mode: "local", gap: [5, 1] })!;
    expect(splice.score).toBeGreaterThanOrEqual(local.score);
    expect(splice.refStart).toBe(0);
  });
  it("strand both picks the better strand", () => {
    const ref = "ACGTTTACG";
    const q = "CGTAA";
    const both = align(ref, q, { strand: "both" })!;
    const plus = align(ref, q, { strand: "+" })!;
    const minus = align(ref, q, { strand: "-" })!;
    expect(both.score).toBe(Math.max(plus.score, minus.score));
  });
  it("strand - returns null when nothing positive", () => {
    expect(align("AAAA", "CCCC", { strand: "-" })).toBeNull();
  });
  it("strand - reverse-complements pre-encoded queries too", () => {
    // A pre-encoded query is reverse-complemented in place, not passed through as-is.
    const ref = "ACGTTTACG";
    const q = [1, 2, 3, 0, 0]; // CGTAA in nt5 (C=1,G=2,T=3,A=0)
    expect(align(ref, q, { strand: "-" })!.score).toBe(5);
    expect(align(ref, q, { strand: "+" })!.score).toBe(3);
  });
});
