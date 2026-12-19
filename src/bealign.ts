// bealign: the alignment algorithm of BioExt's `bealign` (veg/BioExt), reimplemented
// from its published algorithm rather than ported code (BioExt is GPL-3.0; bioseq-js is
// Apache-2.0). It is the aligner behind veg/cawlign and HIV-TRACE's alignment stage.
//
// Algorithm summary (see README "bealign mode"):
// - No seeding: a full dynamic-programming pass over the whole reference x query grid.
// - Extension: affine gaps, but the gap matrices are carried per cell, so a gap run
//   pays `open` once and `extend` per additional residue, exactly like `align`.
// - Homopolymer-error model: a *miscall* penalty. A substitution scores via the matrix;
//   a gap costs open + extend; and on top of that, every residue that is inserted or
//   deleted inside a run of three or more identical residues (a homopolymer) pays an
//   extra `miscall` penalty. This is what lets 454-style homopolymer slippage align
//   through a single gap instead of forcing mismatches.
// - Scoring matrix: any square matrix indexed by symbol code, e.g. `HIV_BETWEEN_F`.
// - Local by default (best-scoring region of both sequences), like bealign's
//   `do_local = True` default; `mode: "global"` aligns end to end.
// - Output is in reference coordinates with insertions retained (cawlign's `pairwise`
//   semantics); pass `fixed: true` to drop insertions (`refmap` semantics).

import type { Alignment, AlignOptions } from "./align";
import { cigarPush } from "./cigar";
import { normalizeAlign } from "./normalize";

// Sentinel for out-of-band predecessors, so a path cannot teleport into the band.
const NEG_INF = -(1 << 29);

// Module-level scratch buffers for the DP matrices, reused across calls and
// grown on demand, mirroring bealign's cached buffers. `scratchInt` tracks
// whether the buffer is the integer (Int32Array) or floating (Float64Array) variant.
let scratch: Int32Array | Float64Array | null = null;
let scratchInt = false;

/** bealign-specific options, merged into the shared options object. */
export interface BeAlignOptions extends AlignOptions {
  /**
   * Band width: only cells within this distance of the main diagonal are computed.
   * Automatically widened to at least |reference.length - query.length|. Default: unbanded.
   */
  band?: number;
  /**
   * Extra penalty paid by each residue inserted into or deleted from a homopolymer
   * (a run of three or more identical residues). Default `3 * max(|min|, |max|)` of
   * the matrix, matching bealign's default `miscall_cost`.
   */
  miscall?: number;
  /**
   * `"pairwise"` (default) retains insertions relative to the reference, as in
   * cawlign's `pairwise` output; `"refmap"` drops them, as in cawlign's `refmap`.
   * This only affects the `fixed` flag handed to `cigar2gaps`; the CIGAR always
   * contains the insertions.
   */
  output?: "pairwise" | "refmap";
}

/**
 * Named bealign variants that set `output` and/or penalty defaults in one step.
 * - `pairwise`: cawlign `pairwise` semantics (default), insertions retained.
 * - `refmap`: cawlign `refmap` semantics, insertions dropped from the output.
 *
 * `output` only affects the `fixed` flag handed to `cigar2gaps`; the CIGAR
 * always contains the insertions. Use `bealignOutput(options)` to resolve it.
 */
export const bealignVariants = {
  pairwise: { output: "pairwise" } as const,
  refmap: { output: "refmap" } as const,
};

/** Resolve the `output` mode of bealign options, defaulting to `"pairwise"`. */
export function bealignOutput(options: BeAlignOptions): "pairwise" | "refmap" {
  return options.output ?? "pairwise";
}

/**
 * Align `query` to `reference` with bealign's algorithm: affine gaps plus a
 * homopolymer (miscall) penalty, local by default.
 *
 * Returns the same shape as `align`, or `null` for a local alignment with no
 * positive-scoring alignment.
 */
export function bealign(
  reference: string | ArrayLike<number>,
  query: string | ArrayLike<number>,
  options?: BeAlignOptions,
): Alignment | null;
export function bealign(
  reference: string | ArrayLike<number>,
  query: string | ArrayLike<number>,
  options: BeAlignOptions & { scoreOnly: true },
): { score: number; refEnd: number; queryEnd: number } | null;
export function bealign(
  reference: string | ArrayLike<number>,
  query: string | ArrayLike<number>,
  options: BeAlignOptions = {},
): Alignment | { score: number; refEnd: number; queryEnd: number } | null {
  const mode = options.mode ?? "local";
  if (mode !== "local" && mode !== "global")
    throw new TypeError(`bealign supports modes local and global, got ${mode}`);
  const isLocal = mode === "local";
  const scoreOnly = options.scoreOnly === true;

  const { t, q, tlen, qlen, matrix, nsym, band: w } = normalizeAlign(reference, query, options);

  // bealign's default penalties, derived from the matrix range (Aligner.__init__).
  let minScore = 0;
  let maxScore = 0;
  for (let a = 0; a < nsym; a++)
    for (let b = 0; b < nsym; b++) {
      if (matrix[a][b] < minScore) minScore = matrix[a][b];
      if (matrix[a][b] > maxScore) maxScore = matrix[a][b];
    }
  const scoreWeight = Math.max(-minScore, maxScore);
  const openGap =
    options.gap === undefined
      ? 2 * scoreWeight
      : typeof options.gap === "number"
        ? Math.abs(options.gap)
        : Math.abs(options.gap[0]);
  const extendGap =
    options.gap === undefined
      ? (maxScore + minScore) / (40 / 3)
      : typeof options.gap === "number"
        ? 0
        : Math.abs(options.gap[1]);
  const miscall = options.miscall ?? 3 * scoreWeight;

  // DP with affine gap matrices, plus homopolymer detection for the miscall penalty.
  // H[i][j] score, D[i][j] best score ending in a deletion run, I[i][j] insertion run.
  // The three matrices are reused across calls (grown on demand) to avoid
  // reallocating on every alignment, mirroring bealign's cached buffers.
  // Int32 when every score is an integer (the common case) to halve memory
  // bandwidth; Float64 otherwise.
  const W = qlen + 1;
  const size = (tlen + 1) * W;
  const integerScores =
    Number.isInteger(openGap) &&
    Number.isInteger(extendGap) &&
    Number.isInteger(miscall) &&
    matrix.every((row) => row.every((v) => Number.isInteger(v)));
  if (scratch === null || scratch.length < 3 * size || scratchInt !== integerScores) {
    scratch = integerScores ? new Int32Array(3 * size) : new Float64Array(3 * size);
    scratchInt = integerScores;
  }
  const H = (integerScores ? scratch : (scratch as Float64Array)).subarray(0, size);
  const D = (integerScores ? scratch : (scratch as Float64Array)).subarray(size, 2 * size);
  const I = (integerScores ? scratch : (scratch as Float64Array)).subarray(2 * size, 3 * size);
  // The scratch buffers are reused across calls and may be larger than this
  // call's grid (a previous, bigger alignment grew them). Stale cells from the
  // previous layout would be read by the DP's up/up-left predecessors, so zero
  // the used H/D/I region each pass rather than only row 0.
  H.fill(0, 0, size);
  D.fill(0, 0, size);
  I.fill(0, 0, size);

  // Precompute homopolymer membership (a residue inside a run of three or more
  // identical residues) once per sequence, instead of calling a function per cell.
  const tHom = new Uint8Array(tlen);
  for (let k = 2; k < tlen; k++) tHom[k] = t[k] === t[k - 1] && t[k] === t[k - 2] ? 1 : 0;
  const qHom = new Uint8Array(qlen);
  for (let k = 2; k < qlen; k++) qHom[k] = q[k] === q[k - 1] && q[k] === q[k - 2] ? 1 : 0;

  let best = 0;
  let bestI = 0;
  let bestJ = 0;

  for (let i = 0; i < tlen; i++) {
    const ti = t[i];
    // Cells with j - i in [-w, w]: j from i - w to i + w inclusive.
    const beg = i > w ? i - w : 0;
    const end = i + w < qlen ? i + w + 1 : qlen;
    for (let j = beg; j < end; j++) {
      const cur = (i + 1) * W + j + 1;
      const up = i * W + j + 1; // cell (i, j+1)
      const left = (i + 1) * W + j; // cell (i+1, j)
      const upLeft = i * W + j; // cell (i, j)
      // Out-of-band predecessors are -inf, so a path cannot teleport into the
      // band from a cell that was never computed. (i, j+1) is in-band iff
      // j + 1 <= i + w; (i+1, j) and (i, j) are in-band iff j >= i - w.
      const upIn = j + 1 <= i + w;
      const leftIn = j >= i - w;
      // deletion: consume reference residue i, not query
      let d = upIn ? H[up] - openGap : NEG_INF;
      const dRun = upIn ? D[up] - extendGap : NEG_INF;
      if (dRun > d) d = dRun;
      // insertion: consume query residue j, not reference
      let ins = leftIn ? H[left] - openGap : NEG_INF;
      const iRun = leftIn ? I[left] - extendGap : NEG_INF;
      if (iRun > ins) ins = iRun;
      // match / mismatch
      const m = upIn && leftIn ? H[upLeft] + matrix[ti][q[j]] : NEG_INF;

      let score = m;
      if (d > score) score = d;
      if (ins > score) score = ins;
      // homopolymer miscall: a gap that wins the cell and falls inside a
      // homopolymer run pays the extra penalty
      if (score === d && d > m && tHom[i]) score -= miscall;
      if (score === ins && ins > m && ins >= d && qHom[j]) score -= miscall;
      H[cur] = score;
      D[cur] = d;
      I[cur] = ins;
      if (isLocal && score > best) {
        best = score;
        bestI = i;
        bestJ = j;
      }
    }
  }

  const score = isLocal ? best : H[tlen * W + qlen];
  if (scoreOnly) return { score, refEnd: isLocal ? bestI + 1 : tlen, queryEnd: isLocal ? bestJ + 1 : qlen };
  if (isLocal && best <= 0) return null;

  // Traceback from the end cell (global) or best cell (local).
  const cigar: number[] = [];
  const push = (op: number, len: number): void => cigarPush(cigar, op, len);
  let i = isLocal ? bestI : tlen - 1;
  let j = isLocal ? bestJ : qlen - 1;
  while (i >= 0 && j >= 0) {
    const cur = (i + 1) * W + j + 1;
    const d = D[cur];
    const ins = I[cur];
    const m = H[i * W + j] + matrix[t[i]][q[j]];
    if (d >= ins && d >= m) {
      push(2, 1);
      i--;
    } else if (ins >= m) {
      push(1, 1);
      j--;
    } else {
      push(0, 1);
      i--;
      j--;
    }
  }
  cigar.reverse();
  const refStart = isLocal ? i + 1 : 0;
  const queryStart = isLocal ? j + 1 : 0;
  return {
    score,
    position: refStart,
    CIGAR: cigar,
    refStart,
    refEnd: isLocal ? bestI + 1 : tlen,
    queryStart,
    queryEnd: isLocal ? bestJ + 1 : qlen,
  };
}
