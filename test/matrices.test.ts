import { describe, expect, it } from "vitest";
import { aa24, align, BLOSUM45, BLOSUM62, BLOSUM80, matrices, PAM250 } from "../src/index";

const ORDER = "ARNDCQEGHILKMFPSTWYVBZX*";

describe("substitution matrices", () => {
  const all = [BLOSUM62, BLOSUM80, BLOSUM45, PAM250];
  const names = ["BLOSUM62", "BLOSUM80", "BLOSUM45", "PAM250"];

  it("are 24x24 and symmetric", () => {
    for (const m of all) {
      expect(m.length).toBe(24);
      for (let i = 0; i < 24; i++) {
        expect(m[i].length).toBe(24);
        for (let j = 0; j < 24; j++) expect(m[i][j]).toBe(m[j][i]);
      }
    }
  });

  it("spot-checks against the NCBI source values", () => {
    // BLOSUM62: A/A = 4, A/R = -1, C/C = 9, */* = 1
    expect(BLOSUM62[0][0]).toBe(4);
    expect(BLOSUM62[0][1]).toBe(-1);
    expect(BLOSUM62[4][4]).toBe(9);
    // BLOSUM80: A/A = 7, W/W = 16
    expect(BLOSUM80[0][0]).toBe(7);
    expect(BLOSUM80[17][17]).toBe(16);
    // BLOSUM45: A/A = 5, W/W = 15
    expect(BLOSUM45[0][0]).toBe(5);
    expect(BLOSUM45[17][17]).toBe(15);
    // PAM250: A/A = 2, W/W = 17
    expect(PAM250[0][0]).toBe(2);
    expect(PAM250[17][17]).toBe(17);
  });

  it("exposes every matrix by name in the matrices record", () => {
    for (let i = 0; i < names.length; i++) {
      expect(matrices[names[i]]).toBe(all[i]);
    }
    expect(Object.keys(matrices).length).toBe(4);
  });

  it("aligns proteins with each matrix", () => {
    // Identical sequences align along the diagonal; the score is the sum of
    // each residue's diagonal score.
    const s = "ARNDCQEG";
    for (const m of all) {
      const a = align(s, s, { mode: "global", table: aa24, matrix: m });
      const expected = s.split("").reduce((acc, ch) => acc + m[ORDER.indexOf(ch)][ORDER.indexOf(ch)], 0);
      expect(a!.score).toBe(expected);
    }
  });
});
