import { execFileSync } from "node:child_process";
import { existsSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { describe, expect, it } from "vitest";
import { bealign, cigar2gaps } from "../src/index";

// Cross-check bealign against the real cawlign (veg/cawlign), the C++ mapper that
// consumes BioExt's bealign. cawlign is not a dependency; the test is skipped unless
// a built binary is found at $CAWLIGN or in one of the default locations.
const CANDIDATES = [process.env.CAWLIGN, "/tmp/bealign-work/cawlign/build/cawlign", "cawlign"].filter(
  Boolean,
) as string[];
const CAWLIGN = CANDIDATES.find((p) => (p.includes("/") ? existsSync(p) : true)) ?? CANDIDATES[0];

function cawlignAvailable(): boolean {
  if (!CAWLIGN) return false;
  if (CAWLIGN.includes("/")) return existsSync(CAWLIGN);
  try {
    execFileSync("which", [CAWLIGN], { encoding: "utf8" });
    return true;
  } catch {
    return false;
  }
}

// Scoring shared with bench/bench.js: match +2, mismatch -3, affine gap open 5 / extend 2.
const MATRIX = [2, -3];
const GAP = [5, 2];

/** Score an aligned pair (rows may contain gaps) with the bench scoring. */
function scoreAligned(refRow: string, qryRow: string): number {
  let score = 0;
  let inGap = false;
  for (let i = 0; i < refRow.length; i++) {
    const a = refRow[i];
    const b = qryRow[i];
    if (a === "-" || b === "-") {
      score += inGap ? -GAP[1] : -GAP[0];
      inGap = true;
      continue;
    }
    inGap = false;
    score += a === b ? MATRIX[0] : MATRIX[1];
  }
  return score;
}

function makeDna(n: number, seed: number): string {
  let s = seed;
  const rnd = () => {
    s = (s * 1664525 + 1013904223) % 4294967296;
    return s / 4294967296;
  };
  let out = "";
  for (let i = 0; i < n; i++) out += "ACGT"[Math.floor(rnd() * 4)];
  return out;
}

function mutate(ref: string, seed: number): string {
  let s = seed;
  const rnd = () => {
    s = (s * 1664525 + 1013904223) % 4294967296;
    return s / 4294967296;
  };
  let out = "";
  for (const ch of ref) out += rnd() < 0.05 ? "ACGT"[Math.floor(rnd() * 4)] : ch;
  return out;
}

// cawlign reads scoring from a file; write one matching the bench scoring.
const SCORE_FILE = join(tmpdir(), `cawlign-bench-${process.pid}.scoring`);
writeFileSync(
  SCORE_FILE,
  `[ALPHABET]\nalphabet = ACGT\n\n[MATRIX]\ncost = 2,-3,-3,-3,0,-3,2,-3,-3,0,-3,-3,2,-3,0,-3,-3,-3,2,0,0,0,0,0,1\n\n[PARAMETERS]\nopen_deletion = 5.\nextend_deletion = 2.\nopen_insertion = 5.\nextend_insertion = 2.\n`,
);

const skip = cawlignAvailable() ? false : "cawlign binary not found (set CAWLIGN or build veg/cawlign)";

describe("bealign vs cawlign", { skip }, () => {
  for (const n of [1000, 5000, 10000]) {
    it(`agrees with cawlign on score at ${n}bp`, () => {
      const ref = makeDna(n, 1);
      const qry = mutate(ref, 7);
      const refFile = join(tmpdir(), `cawlign-ref-${n}-${process.pid}.fa`);
      const qryFile = join(tmpdir(), `cawlign-qry-${n}-${process.pid}.fa`);
      writeFileSync(refFile, `>ref\n${ref}\n`);
      writeFileSync(qryFile, `>qry\n${qry}\n`);
      const out = execFileSync(CAWLIGN, ["-r", refFile, "-s", SCORE_FILE, "-l", "local", "-f", "pairwise", qryFile], {
        encoding: "utf8",
      });
      const lines = out.trim().split("\n");
      const cawlignScore = scoreAligned(lines[1], lines[3]);
      const r = bealign(ref, qry, { matrix: MATRIX, gap: GAP })!;
      const [ourRef, ourQry] = cigar2gaps(ref, qry, r.refStart, r.CIGAR);
      expect(scoreAligned(ourRef, ourQry)).toBe(cawlignScore);
    });
  }
});
