import { type AlphabetTable, nac, nt5, reverseComplement } from "./alphabet";
import { CIGAR_DEL, CIGAR_INS, CIGAR_MATCH, CIGAR_SOFT_CLIP, cigarPush } from "./cigar";
import { linearTraceback } from "./linear";
import { grow, normalizeAlign } from "./normalize";

/**
 * - `local`: Smith-Waterman. Best-scoring substrings of both sequences; unaligned query ends are soft-clipped.
 * - `global`: Needleman-Wunsch. Both sequences aligned end to end.
 * - `semiglobal`: the whole query is aligned to its best-matching region of the reference
 *   (free end gaps on the reference only). Typical for mapping a read, gene or primer onto a genome.
 * - `splice`: like `local`, but canonical GT-AG intron boundaries in the reference are
 *   treated as special low-cost gaps, for aligning transcripts/reads across splice sites.
 */
export type AlignMode = "local" | "global" | "semiglobal" | "splice";

/** A square substitution matrix indexed by symbol code. */
export type ScoreMatrix = readonly (readonly number[])[];

export interface AlignOptions {
  /** Default `"local"`. */
  mode?: AlignMode;
  /** `[match, mismatch]` scores or a full substitution matrix. Default `[1, -1]`. */
  matrix?: readonly [number, number] | ScoreMatrix;
  /**
   * Affine gap penalties `[open, extend]`; a gap of length k costs open + k * extend.
   * A single number means a linear gap penalty. Signs are ignored. Default `[1, 1]`.
   */
  gap?: readonly [number, number] | number;
  /**
   * Band width: only cells within this distance of the main diagonal are computed.
   * Greatly reduces time and memory for similar-length sequences. Automatically widened to at
   * least |reference.length - query.length|. Ignored for `semiglobal`. Default: unbanded.
   */
  band?: number;
  /** Character encoding table. Default `nt5`. Use `aa24` with `BLOSUM62`. */
  table?: AlphabetTable;
  /** Skip the traceback: returns only score and end coordinates, in O(query) memory. */
  scoreOnly?: boolean;
  /**
   * XDrop: stop extending a local alignment once its score falls this far
   * below the running maximum. Standard BLAST-style cutoff; only applies to
   * `mode: "local"`. Default: no cutoff.
   */
  xDrop?: number;
  /**
   * ZDrop: like `xDrop`, but measured from the alignment's start score rather
   * than the running maximum. Only applies to `mode: "local"`. Default: no cutoff.
   */
  zDrop?: number;
  /**
   * Align the query against both strands: `"+"` (default) aligns the query as
   * given, `"-"` aligns its reverse complement, and `"both"` aligns both and
   * returns the better result with a `strand` field. Only valid with a
   * nucleotide table (`nt5`/`nac`); errors with a protein table.
   */
  strand?: "+" | "-" | "both";
  /**
   * A named preset that sets `table`, `matrix` and `gap` together. Explicit
   * options override the preset. `"protein"` is BLASTP defaults: `aa24` +
   * `BLOSUM62` + gap `[11, 1]`.
   */
  preset?: "protein";
  /**
   * Traceback strategy. `"quadratic"` (default) stores one byte per cell.
   * `"linear"` uses Hirschberg divide-and-conquer for O(n + m) memory at
   * roughly 2x the compute, for genome-length alignments. Only applies to
   * `global` and `semiglobal`.
   */
  traceback?: "quadratic" | "linear";
}

/** Coordinates are 0-based, end-exclusive. */
export interface AlignmentScore {
  score: number;
  refEnd: number;
  queryEnd: number;
}

export interface Alignment extends AlignmentScore {
  /** Start of the alignment on the reference (alias of `refStart`, kept for compatibility). */
  position: number;
  /** Packed BAM-style CIGAR; see `cigar2str`. */
  CIGAR: number[];
  refStart: number;
  queryStart: number;
  /** Strand the query was aligned on; `"+"` by default, `"-"` for reverse complement. */
  strand?: "+" | "-";
}

type Seq = string | ArrayLike<number>;

// Large enough to never win a max(), small enough that subtracting gap penalties can't overflow int32.
const NEG_INF = -(1 << 29);
const MAX_TRACEBACK_CELLS = 2 ** 31;
const AUTO_LINEAR_TRACEBACK_CELLS = 16 * 1024 * 1024;

// Numeric reverse-complement for pre-encoded nucleotide codes: A=0,C=1,G=2,T=3.
// Reverses the sequence and complements each code; unknown codes (4, 16, ...)
// are left as-is.
function complementCodes(q: ArrayLike<number>): Uint8Array {
  const out = new Uint8Array(q.length);
  for (let i = 0; i < q.length; i++) {
    const c = q[q.length - 1 - i];
    out[i] = c === 0 ? 3 : c === 1 ? 2 : c === 2 ? 1 : c === 3 ? 0 : c;
  }
  return out;
}

// Scratch buffers reused across calls (grown on demand) to avoid re-allocating per alignment.
let scratchH: Int32Array | null = null;
let scratchE: Int32Array | null = null;
let scratchZ: Uint8Array | null = null;
let scratchQP: Int32Array | null = null;

/**
 * Build a square match/mismatch matrix. The last symbol code (the table's
 * ambiguous/unknown symbol, e.g. `N` in `nac`) scores 0 against everything,
 * including itself, so ambiguity codes are neutral rather than mismatches.
 */
export function genScoreMatrix(n: number, match: number, mismatch: number): number[][] {
  const b = mismatch > 0 ? -mismatch : mismatch;
  const m: number[][] = [];
  for (let i = 0; i < n; i++) {
    m[i] = [];
    for (let j = 0; j < n; j++) m[i][j] = i === n - 1 || j === n - 1 ? 0 : i === j ? match : b;
  }
  return m;
}

/**
 * Identity (exact-match) scoring: a match scores `match` (default 1) and any
 * mismatch scores `mismatch` (default 0), so only symbol identity counts and
 * substitutions are free. Useful for diagonal/exact-match alignment and for
 * comparing encoded streams without hand-building a matrix.
 */
export function genIdentityMatrix(match = 1, mismatch = 0): (n: number) => number[][] {
  return (n: number) => genScoreMatrix(n, match, mismatch);
}

/**
 * Pairwise alignment with affine gap penalties.
 *
 * Returns `null` for a local alignment when no positive-scoring alignment exists.
 */
export function alignWith(
  reference: Seq,
  query: Seq,
  options: AlignOptions & { scoreOnly: true },
): AlignmentScore | null;
export function alignWith(reference: Seq, query: Seq, options?: AlignOptions): Alignment | null;
export function alignWith(reference: Seq, query: Seq, options: AlignOptions = {}): Alignment | AlignmentScore | null {
  const strand = options.strand ?? "+";
  if (strand === "both" || strand === "-") {
    if (options.table === undefined || options.table === nt5 || options.table === nac) {
      // Nucleotide table: "-" aligns the reverse complement, "both" picks the better.
      // Pre-encoded (array) queries are complemented in place; only A/C/G/T codes
      // exist, so a numeric complement is exact.
      const rc = typeof query === "string" ? reverseComplement(query) : complementCodes(query);
      if (strand === "-") {
        const minus = alignWith(reference, rc, { ...options, strand: "+" });
        return minus === null ? null : { ...minus, strand: "-" };
      }
      const plus = alignWith(reference, query, { ...options, strand: "+" });
      const minus = alignWith(reference, rc, { ...options, strand: "+" });
      if (plus === null) return minus;
      if (minus === null) return plus;
      return minus.score > plus.score ? minus : plus;
    }
    throw new TypeError("strand is only valid with a nucleotide table (nt5/nac)");
  }
  const {
    t,
    q,
    tlen,
    qlen,
    matrix,
    nsym,
    band,
    isLocal,
    isSemi,
    scoreOnly,
    gapOpen: gapo,
    gapExtend: gape,
  } = normalizeAlign(reference, query, options);

  // Substitution matrix -> query profile qp[a * qlen + j] = S(a, q[j])
  const qp = grow(scratchQP, nsym * qlen, (n) => new Int32Array(n));
  scratchQP = qp;
  for (let a = 0; a < nsym; a++) {
    const row = matrix[a];
    for (let j = 0; j < qlen; j++) qp[a * qlen + j] = row[q[j]];
  }

  // Band width (semiglobal ignores the band).
  const w = isSemi ? Math.max(tlen, qlen) : band;

  const gapoe = gapo + gape;

  // H[j] / E[j] hold the previous row's H and the current row's E; see README "Theory".
  scratchH = grow(scratchH, qlen + 1, (n) => new Int32Array(n));
  scratchE = grow(scratchE, qlen + 1, (n) => new Int32Array(n));
  const H = scratchH;
  const E = scratchE;
  if (isLocal) {
    // Row -1 of a local alignment is all zeros; reused scratch may hold stale values.
    H.fill(0, 0, qlen + 1);
    E.fill(0, 0, qlen + 1);
  }
  if (!isLocal) {
    H[0] = 0;
    E[0] = w >= 1 ? -(gapoe + gapoe) : NEG_INF; // opens from H(-1, 0)
    // Row -1 cell (-1, j) is inside the band iff j + 1 <= w. H[j] holds H(-1, j-1);
    // E[j] = E(0, j) opens from H(-1, j). Out-of-band predecessors are -inf.
    for (let j = 1; j <= qlen; j++) {
      H[j] = j > w ? NEG_INF : -(gapoe + gape * (j - 1));
      E[j] = j >= w ? NEG_INF : -(gapoe + gapoe + gape * j);
    }
  }

  // Traceback: one byte per in-band cell.
  const bw = qlen < 2 * w + 1 ? qlen : 2 * w + 1;
  const linear =
    !isLocal &&
    (options.traceback === "linear" || (options.traceback === undefined && tlen * bw > AUTO_LINEAR_TRACEBACK_CELLS));
  if (!scoreOnly && !linear && tlen * bw > MAX_TRACEBACK_CELLS) {
    throw new RangeError(
      `Traceback matrix would need ${tlen * bw} cells; use the band option, scoreOnly, or shorter sequences.`,
    );
  }
  if (!scoreOnly && !linear) scratchZ = grow(scratchZ, tlen * bw, (n) => new Uint8Array(n));
  const z: Uint8Array = scoreOnly || linear ? new Uint8Array(0) : (scratchZ as Uint8Array);

  let max = 0;
  let endI = -1;
  let endJ = -1;
  let semiBest = NEG_INF;
  let dropped = false;
  const xDrop = options.xDrop !== undefined ? Math.max(0, options.xDrop) : Infinity;
  const zDrop = options.zDrop !== undefined ? Math.max(0, options.zDrop) : Infinity;

  const isSplice = options.mode === "splice";
  // Canonical splice dinucleotides in the reference: GT (donor) and AG (acceptor).
  // A gap that opens at one of these boundaries is treated as low-cost. Computed
  // once per row rather than re-evaluated per cell.
  const spliceOpen = isSplice ? new Uint8Array(tlen) : null;
  if (spliceOpen) {
    for (let i = 0; i < tlen; i++) {
      spliceOpen[i] = (t[i] === 2 && t[i + 1] === 3) || (t[i] === 0 && t[i + 1] === 3) ? 1 : 0;
    }
  }

  for (let i = 0; i < tlen; i++) {
    let h1 = 0;
    let f = 0;
    let m = 0;
    let mj = -1;
    const qoff = t[i] * qlen;
    const beg = i > w ? i - w : 0;
    const end = i + w + 1 < qlen ? i + w + 1 : qlen;
    const zoff = i * bw - beg;
    if (isSemi) {
      h1 = 0; // leading reference residues are free
      f = -gapoe;
    } else if (!isLocal) {
      // H(i, -1) is inside the band iff i + 1 <= w; F(i, 0) opens from it.
      h1 = i >= w ? NEG_INF : -(gapoe + gape * i);
      f = i >= w ? NEG_INF : -(gapoe + gapoe + gape * i);
    }
    for (let j = beg; j < end; j++) {
      // h = H(i-1,j-1), e = E(i,j), f = F(i,j), h1 = H(i,j-1)
      let e = E[j];
      let h = H[j];
      let d: number;
      H[j] = h1;
      h += qp[qoff + j];
      d = h > e ? 0 : 1;
      h = h > e ? h : e;
      d = h > f ? d : 2;
      h = h > f ? h : f; // h = H(i,j)
      if (isLocal && !(h > 0)) d = 64;
      h1 = h;
      mj = m > h ? mj : j;
      m = m > h ? m : h;
      // A gap opening at a splice boundary (GT/AG) pays a reduced open cost.
      const open = spliceOpen !== null && spliceOpen[i] ? Math.min(gapoe, gape) : gapoe;
      h -= open;
      if (isLocal && h < 0) h = 0;
      e -= gape;
      d |= e > h ? 4 : 0;
      e = e > h ? e : h; // E(i+1,j)
      E[j] = e;
      f -= gape;
      d |= f > h ? 32 : 0;
      f = f > h ? f : h; // F(i,j+1)
      if (!scoreOnly) z[zoff + j] = d;
    }
    H[end] = h1;
    E[end] = isLocal ? 0 : NEG_INF;
    if (isLocal) {
      if (m > max) {
        max = m;
        endI = i;
        endJ = mj;
      }
      // XDrop/ZDrop: remember the first row where the running score fell this
      // far below the running maximum (xDrop) or below the alignment's start
      // (zDrop). The alignment is discarded only if that happens before the
      // final maximum is reached, so a late dip does not throw away a good end.
      if (max > 0 && endI >= 0 && max - m > xDrop) dropped = true;
      if (zDrop !== Infinity && max > 0 && endI >= 0 && m < zDrop) dropped = true;
    } else if (isSemi && h1 > semiBest) {
      semiBest = h1;
      endI = i;
    }
  }

  let score: number;
  let refEnd: number;
  let queryEnd: number;
  if (isLocal) {
    if (max <= 0 || dropped) return null;
    score = max;
    refEnd = endI + 1;
    queryEnd = endJ + 1;
  } else if (isSemi) {
    if (qlen === 0) {
      score = 0;
      endI = -1;
    } else if (tlen === 0) {
      score = H[qlen];
    } else {
      score = semiBest;
    }
    refEnd = endI + 1;
    queryEnd = qlen;
  } else {
    score = H[qlen];
    refEnd = tlen;
    queryEnd = qlen;
  }
  if (scoreOnly) return { score, refEnd, queryEnd };

  // Linear-space traceback (Hirschberg divide-and-conquer) for global/semiglobal.
  if (linear) {
    const cigar = linearTraceback(t, q, {
      matrix,
      gapOpen: gapo,
      gapExtend: gape,
      tlen,
      qlen,
      semiglobal: isSemi,
    });
    let refStart = 0;
    if (isSemi) {
      let consumedReference = 0;
      for (const packed of cigar) {
        const op = packed & 15;
        const len = packed >> 4;
        if (op === CIGAR_MATCH || op === CIGAR_DEL) consumedReference += len;
      }
      refStart = refEnd - consumedReference;
    }
    return { score, position: refStart, CIGAR: cigar, refStart, refEnd, queryStart: 0, queryEnd };
  }

  // Traceback
  const cigar: number[] = [];
  const push = (op: number, len: number): void => cigarPush(cigar, op, len);
  let i: number;
  let k: number;
  if (isLocal) {
    i = endI;
    k = endJ;
    if (endJ !== qlen - 1) push(CIGAR_SOFT_CLIP, qlen - 1 - endJ);
  } else if (isSemi) {
    i = endI;
    k = qlen - 1;
  } else {
    i = tlen - 1;
    k = (i + w + 1 < qlen ? i + w + 1 : qlen) - 1;
  }
  let which = 0;
  while (i >= 0 && k >= 0) {
    const tmp = z[i * bw + k - (i > w ? i - w : 0)];
    which = (tmp >> (which << 1)) & 3;
    if (which === 0 && tmp >> 6) break;
    if (which === 0) which = tmp & 3;
    if (which === 0) {
      push(CIGAR_MATCH, 1);
      i--;
      k--;
    } else if (which === 1) {
      push(CIGAR_DEL, 1);
      i--;
    } else {
      push(CIGAR_INS, 1);
      k--;
    }
  }
  if (isLocal) {
    if (k >= 0) push(CIGAR_SOFT_CLIP, k + 1);
  } else {
    if (i >= 0 && !isSemi) push(CIGAR_DEL, i + 1);
    if (k >= 0) push(CIGAR_INS, k + 1);
  }
  cigar.reverse();
  const refStart = isSemi || isLocal ? i + 1 : 0;
  const queryStart = isLocal ? k + 1 : 0;
  return { score, position: refStart, CIGAR: cigar, refStart, refEnd, queryStart, queryEnd };
}
