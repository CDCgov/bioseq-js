// Benchmarks for bioseq: new implementation (dist/index.js) vs the legacy 0.1.5 build.
// Run with: npm run bench   (requires `npm run build` first so dist/ is current)

import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { existsSync, writeFileSync } from "node:fs";
import { createRequire } from "node:module";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { Bench } from "tinybench";
import * as bioseq from "../dist/index.js";

const require = createRequire(import.meta.url);
const legacy = require("../test/legacy/bioseq-0.1.5.cjs");

// cawlign (veg/cawlign) cross-benchmark. Not a dependency; skipped unless a built
// binary is found at $CAWLIGN or in a default location. Writes the bench scoring to
// a temp file so cawlign and bioseq use identical parameters.
const CAWLIGN_CANDIDATES = [process.env.CAWLIGN, "/tmp/bealign-work/cawlign/build/cawlign", "cawlign"].filter(Boolean);
const CAWLIGN = CAWLIGN_CANDIDATES.find((p) => (p.includes("/") ? existsSync(p) : true));
const SCORE_FILE = join(tmpdir(), `bioseq-bench-${process.pid}.scoring`);
writeFileSync(
  SCORE_FILE,
  `[ALPHABET]\nalphabet = ACGT\n\n[MATRIX]\ncost = 2,-3,-3,-3,0,-3,2,-3,-3,0,-3,-3,2,-3,0,-3,-3,-3,2,0,0,0,0,0,1\n\n[PARAMETERS]\nopen_deletion = 5.\nextend_deletion = 2.\nopen_insertion = 5.\nextend_insertion = 2.\n`,
);
const refFile = (n) => join(tmpdir(), `bioseq-bench-ref-${n}.fa`);
const qryFile = (n) => join(tmpdir(), `bioseq-bench-qry-${n}.fa`);

const SEED = 20260519;
const DNA = "ACGT";
const AMINO = "ARNDCQEGHILKMFPSTWYV";

/** Small seeded PRNG (mulberry32) so every run benchmarks identical inputs. */
function mulberry32(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** Random sequence over `alphabet`. */
function randomSeq(rand, length, alphabet) {
  let out = "";
  for (let i = 0; i < length; i++) out += alphabet[Math.floor(rand() * alphabet.length)];
  return out;
}

/** Copy of `seq` with ~`rate` of positions substituted by a different symbol. */
function mutate(rand, seq, rate, alphabet) {
  let out = "";
  for (let i = 0; i < seq.length; i++) {
    if (rand() < rate) {
      let c;
      do {
        c = alphabet[Math.floor(rand() * alphabet.length)];
      } while (c === seq[i]);
      out += c;
    } else {
      out += seq[i];
    }
  }
  return out;
}

// Reference/query pairs, generated once so all benchmarks share inputs.
const rand = mulberry32(SEED);
const dna = {};
for (const len of [1000, 5000, 10000]) {
  const ref = randomSeq(rand, len, DNA);
  dna[len] = { ref, qry: mutate(rand, ref, 0.05, DNA) };
}
const protRef = randomSeq(rand, 500, AMINO);
const prot = { ref: protRef, qry: mutate(rand, protRef, 0.05, AMINO) };

// Write cawlign input files once, so the cawlign benchmarks reuse them.
if (CAWLIGN) {
  for (const len of [1000, 5000, 10000]) {
    writeFileSync(refFile(len), `>ref\n${dna[len].ref}\n`);
    writeFileSync(qryFile(len), `>qry\n${dna[len].qry}\n`);
  }
}

// Scoring shared across DNA cases: match +2, mismatch -3, affine gap open 5 / extend 2.
const DNA_MATRIX = [2, -3];
const DNA_GAP = [5, 2];
const LEGACY_GAP = [-5, -2]; // legacy 0.1.x expects negative gap penalties

const DNA_SUB = (a, b) => (a === b ? 2 : -3);

function rescoreCigar(ref, query, alignment, refStart = alignment.refStart ?? alignment.position ?? 0, gap = DNA_GAP) {
  let r = refStart;
  let q = alignment.queryStart ?? 0;
  let score = 0;
  let refConsumed = 0;
  let queryConsumed = 0;

  for (const packed of alignment.CIGAR) {
    const op = "MIDNSHP=XB"[packed & 0xf];
    const len = packed >>> 4;
    if (op === "M") {
      for (let i = 0; i < len; i++) score += DNA_SUB(ref[r + i], query[q + i]);
      r += len;
      q += len;
      refConsumed += len;
      queryConsumed += len;
    } else if (op === "I") {
      score -= gap[0] + gap[1] * len;
      q += len;
      queryConsumed += len;
    } else if (op === "D") {
      score -= gap[0] + gap[1] * len;
      r += len;
      refConsumed += len;
    } else if (op === "S") {
      q += len;
      queryConsumed += len;
    } else {
      throw new Error(`unexpected benchmark CIGAR operation ${op}`);
    }
  }
  return { score, refConsumed, queryConsumed, refEnd: r };
}

function validateCigarResult(ref, query, alignment, gap = DNA_GAP) {
  const rescored = rescoreCigar(ref, query, alignment, alignment.refStart ?? alignment.position ?? 0, gap);
  assert.equal(rescored.score, alignment.score, "alignment CIGAR does not rescore to its reported score");
  if (alignment.refEnd !== undefined)
    assert.equal(rescored.refEnd, alignment.refEnd, "alignment CIGAR ends at wrong reference coordinate");
  if (alignment.queryEnd !== undefined)
    assert.equal(
      rescored.queryConsumed + (alignment.queryStart ?? 0),
      alignment.queryEnd,
      "alignment CIGAR ends at wrong query coordinate",
    );
  assert(rescored.refConsumed <= ref.length);
  assert(rescored.queryConsumed <= query.length);
}

function cawlignScore(refRow, qryRow) {
  assert.equal(refRow.length, qryRow.length, "cawlign aligned rows have different lengths");
  let score = 0;
  let inGap = false;
  for (let i = 0; i < refRow.length; i++) {
    const refCh = refRow[i];
    const qryCh = qryRow[i];
    if (refCh === "-" || qryCh === "-") {
      // Match cawlign/BioExt's affine gap convention used in cawlign.test.ts.
      score -= inGap ? DNA_GAP[1] : DNA_GAP[0];
      inGap = true;
    } else {
      score += DNA_SUB(refCh, qryCh);
      inGap = false;
    }
  }
  return score;
}

function runCawlign(length) {
  if (!CAWLIGN) return null;
  return execFileSync(
    CAWLIGN,
    ["-r", refFile(length), "-s", SCORE_FILE, "-l", "local", "-f", "pairwise", qryFile(length)],
    {
      encoding: "utf8",
    },
  );
}

function validateOutputs() {
  for (const length of [1000, 5000]) {
    const ref = dna[length].ref;
    const query = dna[length].qry;
    const newResult = bioseq.align(ref, query, { mode: "local", matrix: DNA_MATRIX, gap: DNA_GAP });
    const legacyResult = legacy.align(ref, query, true, DNA_MATRIX, LEGACY_GAP);
    assert(newResult && legacyResult, `missing local alignment at ${length}bp`);
    validateCigarResult(ref, query, newResult);
    validateCigarResult(ref, query, legacyResult);
    assert.equal(newResult.score, legacyResult.score, `new/legacy local scores differ at ${length}bp`);

    const bealignResult = bioseq.bealign(ref, query, { matrix: DNA_MATRIX, gap: DNA_GAP });
    assert(bealignResult, `missing bealign local alignment at ${length}bp`);
    validateCigarResult(ref, query, bealignResult);

    if (CAWLIGN) {
      const lines = runCawlign(length).trim().split(/\r?\n/);
      assert(lines.length >= 4, `unexpected cawlign pairwise output at ${length}bp`);
      const cawlignResult = cawlignScore(lines[1], lines[3]);
      const [bealignRef, bealignQuery] = bioseq.cigar2gaps(ref, query, bealignResult.refStart, bealignResult.CIGAR);
      assert.equal(
        cawlignResult,
        cawlignScore(bealignRef, bealignQuery),
        `bealign/cawlign scores differ at ${length}bp`,
      );
    }
  }
  console.log("benchmark output validation passed");
}

const bench = new Bench({ warmup: true });

// Quick-running cases: a generous time budget for stable numbers.
const FAST = { time: 1000 };
// Expensive cases: a fixed, small number of iterations to keep total runtime bounded.
const SLOW = { time: 1, iterations: 5 };

bench
  .add("legacy 0.1.5 local, 1kb", () => legacy.align(dna[1000].ref, dna[1000].qry, true, DNA_MATRIX, LEGACY_GAP), FAST)
  .add(
    "new local, 1kb",
    () => bioseq.align(dna[1000].ref, dna[1000].qry, { mode: "local", matrix: DNA_MATRIX, gap: DNA_GAP }),
    FAST,
  )
  .add("legacy 0.1.5 local, 5kb", () => legacy.align(dna[5000].ref, dna[5000].qry, true, DNA_MATRIX, LEGACY_GAP), SLOW)
  .add(
    "new local, 5kb",
    () => bioseq.align(dna[5000].ref, dna[5000].qry, { mode: "local", matrix: DNA_MATRIX, gap: DNA_GAP }),
    SLOW,
  )
  .add(
    "new global, band 50, 10kb",
    () =>
      bioseq.align(dna[10000].ref, dna[10000].qry, {
        mode: "global",
        matrix: DNA_MATRIX,
        gap: DNA_GAP,
        band: 50,
      }),
    SLOW,
  )
  .add(
    "new global linear traceback, 10kb",
    () =>
      bioseq.align(dna[10000].ref, dna[10000].qry, {
        mode: "global",
        matrix: DNA_MATRIX,
        gap: DNA_GAP,
        traceback: "linear",
      }),
    SLOW,
  )
  .add(
    "new local scoreOnly, 5kb",
    () =>
      bioseq.align(dna[5000].ref, dna[5000].qry, {
        mode: "local",
        matrix: DNA_MATRIX,
        gap: DNA_GAP,
        scoreOnly: true,
      }),
    SLOW,
  )
  .add(
    "new protein local (aa24 + BLOSUM62, gap 10/1), 500aa",
    () =>
      bioseq.align(prot.ref, prot.qry, {
        mode: "local",
        table: bioseq.aa24,
        matrix: bioseq.BLOSUM62,
        gap: [10, 1],
      }),
    FAST,
  )
  .add(
    "bealign local, 1kb",
    () => bioseq.bealign(dna[1000].ref, dna[1000].qry, { matrix: DNA_MATRIX, gap: DNA_GAP }),
    FAST,
  )
  .add(
    "bealign local, 5kb",
    () => bioseq.bealign(dna[5000].ref, dna[5000].qry, { matrix: DNA_MATRIX, gap: DNA_GAP }),
    SLOW,
  )
  .add(
    "bealign local scoreOnly, 5kb",
    () => bioseq.bealign(dna[5000].ref, dna[5000].qry, { matrix: DNA_MATRIX, gap: DNA_GAP, scoreOnly: true }),
    SLOW,
  )
  .add(
    "bealign global, 10kb",
    () => bioseq.bealign(dna[10000].ref, dna[10000].qry, { mode: "global", matrix: DNA_MATRIX, gap: DNA_GAP }),
    SLOW,
  )
  .add(
    "cawlign local, 1kb",
    () =>
      execFileSync(CAWLIGN, ["-r", refFile(1000), "-s", SCORE_FILE, "-l", "local", "-f", "pairwise", qryFile(1000)], {
        encoding: "utf8",
      }),
    SLOW,
  )
  .add(
    "cawlign local, 5kb",
    () =>
      execFileSync(CAWLIGN, ["-r", refFile(5000), "-s", SCORE_FILE, "-l", "local", "-f", "pairwise", qryFile(5000)], {
        encoding: "utf8",
      }),
    SLOW,
  )
  .add(
    "cawlign local, 10kb",
    () =>
      execFileSync(CAWLIGN, ["-r", refFile(10000), "-s", SCORE_FILE, "-l", "local", "-f", "pairwise", qryFile(10000)], {
        encoding: "utf8",
      }),
    SLOW,
  );

console.log(`bioseq benchmarks (seed ${SEED}, Node ${process.version})`);
validateOutputs();
await bench.run();
console.table(bench.table());
