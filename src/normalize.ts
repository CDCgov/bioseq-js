// Shared option normalization for the aligners. Pure and side-effect free so it
// can be unit-tested in isolation and so every algorithm has a single place to
// resolve and validate its options before the DP loop runs.

import { type AlignMode, type AlignOptions, genScoreMatrix, type ScoreMatrix } from "./align";
import { type AlphabetTable, aa24, alphabetSize, encode, nac, nt5 } from "./alphabet";
import { BLOSUM62 } from "./matrices";

/** A sequence as given: a string, or already-encoded symbol codes. */
export type Seq = string | ArrayLike<number>;

/** Everything the DP loops need, already resolved and validated. */
export interface ResolvedAlign {
  /** Encoded reference symbol codes. */
  t: ArrayLike<number>;
  /** Encoded query symbol codes. */
  q: ArrayLike<number>;
  tlen: number;
  qlen: number;
  /** Square substitution matrix indexed by symbol code. */
  matrix: ScoreMatrix;
  /** Number of symbol codes the matrix covers. */
  nsym: number;
  /** Absolute affine gap penalties `[open, extend]`. */
  gapOpen: number;
  gapExtend: number;
  /** Band width, already widened to at least |tlen - qlen|. */
  band: number;
  mode: AlignMode;
  isLocal: boolean;
  isSemi: boolean;
  isSplice: boolean;
  scoreOnly: boolean;
}

/** Absolute-value a gap option: `undefined` -> `[1, 1]`, a number -> linear, a pair -> absolute. */
export function absPair(gap: AlignOptions["gap"]): [number, number] {
  if (gap === undefined) return [1, 1];
  if (typeof gap === "number") return [0, Math.abs(gap)];
  return [Math.abs(gap[0]), Math.abs(gap[1])];
}

/** True when `m` is a `[match, mismatch]` pair rather than a full matrix. */
export function isPair(m: AlignOptions["matrix"]): m is readonly [number, number] {
  return m !== undefined && m.length === 2 && typeof m[0] === "number" && typeof m[1] === "number";
}

/**
 * Resolve the substitution matrix: a pair expands to match/mismatch, else the
 * given matrix or the default. With the `nac` table the ambiguity codes
 * (R, Y, ..., N) score 0 against everything instead of full mismatches, so
 * switching from `nt5` to `nac` never makes ambiguous bases score worse
 * (CDCgov/bioseq-js#5). Partial-credit scoring is a separate concern (#6).
 */
export function resolveMatrix(matrix: AlignOptions["matrix"], table: AlphabetTable): ScoreMatrix {
  if (isPair(matrix)) return genScoreMatrix(alphabetSize(table), matrix[0], matrix[1]);
  if (matrix !== undefined) return matrix;
  const n = alphabetSize(table);
  const m = genScoreMatrix(n, 1, -1);
  // nac ambiguity codes: neutral (0) against a different base, exact match still scores.
  if (table === nac) for (let a = 0; a < 16; a++) for (let b = 0; b < n; b++) if (a !== b) m[a][b] = 0;
  return m;
}

/** Widen a requested band to at least the length difference of the two sequences. */
export function resolveBand(band: number | undefined, tlen: number, qlen: number): number {
  const lenDiff = tlen > qlen ? tlen - qlen : qlen - tlen;
  if (band == null || band < 0) return Math.max(tlen, qlen);
  return Math.max(Math.floor(band), lenDiff);
}

/**
 * Return `current` when it already holds at least `min` elements, otherwise
 * allocate a fresh buffer via `factory`. The shared grow-on-demand convention
 * for the aligners' scratch buffers.
 */
export function grow<T extends { length: number }>(current: T | null, min: number, factory: (n: number) => T): T {
  return current !== null && current.length >= min ? current : factory(min);
}

/** Throw if a sequence contains a symbol outside the `nsym`-wide score matrix. */
export function checkCodes(s: ArrayLike<number>, n: number, what: string): void {
  for (let i = 0; i < s.length; i++) {
    if (!(s[i] >= 0 && s[i] < n)) {
      throw new RangeError(
        `${what} position ${i} encodes to symbol ${s[i]}, outside the ${n}x${n} score matrix. ` +
          "Check that the encoding table matches the matrix (e.g. use aa24 with BLOSUM62).",
      );
    }
  }
}

/**
 * Resolve and validate alignment options into everything the DP loops need.
 * Encodes string inputs, resolves the matrix and band, and validates symbol codes.
 */
export function normalizeAlign(reference: Seq, query: Seq, options: AlignOptions = {}): ResolvedAlign {
  const mode = options.mode ?? "local";
  if (mode !== "local" && mode !== "global" && mode !== "semiglobal" && mode !== "splice")
    throw new TypeError(`Unknown mode: ${mode}`);
  // A preset sets table/matrix/gap together; explicit options win.
  const preset = options.preset === "protein" ? { table: aa24, matrix: BLOSUM62, gap: [11, 1] as const } : {};
  const table = options.table ?? preset.table ?? nt5;
  const matrixOpt = options.matrix ?? preset.matrix;
  const gapOpt = options.gap ?? preset.gap;

  const t = typeof reference === "string" ? encode(reference, table) : reference;
  const q = typeof query === "string" ? encode(query, table) : query;
  const tlen = t.length;
  const qlen = q.length;

  const matrix = resolveMatrix(matrixOpt, table);
  const nsym = matrix.length;
  checkCodes(t, nsym, "Reference");
  checkCodes(q, nsym, "Query");

  const [gapOpen, gapExtend] = absPair(gapOpt);

  return {
    t,
    q,
    tlen,
    qlen,
    matrix,
    nsym,
    gapOpen,
    gapExtend,
    band: resolveBand(options.band, tlen, qlen),
    mode,
    isLocal: mode === "local" || mode === "splice",
    isSemi: mode === "semiglobal",
    isSplice: mode === "splice",
    scoreOnly: options.scoreOnly === true,
  };
}
