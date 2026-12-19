// Linear/low-memory traceback for genome-length global alignments.  The
// bounded band is sufficient for the near-collinear use case and lets us keep
// only one byte of predecessor data per band cell.  Small/semi-global
// alignments use the full rectangle.

import { CIGAR_DEL, CIGAR_INS, CIGAR_MATCH, cigarPush } from "./cigar";

const NEG_INF = -(1 << 29);

export function linearTraceback(
  t: ArrayLike<number>,
  q: ArrayLike<number>,
  opts: {
    matrix: readonly (readonly number[])[];
    gapOpen: number;
    gapExtend: number;
    tlen: number;
    qlen: number;
    semiglobal?: boolean;
  },
): number[] {
  const { matrix, gapOpen, gapExtend, tlen, qlen, semiglobal } = opts;
  const gapoe = gapOpen + gapExtend;

  // Keep a wide band for ordinary global alignments.  It is expanded to cover
  // the length difference, while 512 residues of slippage is ample for
  // genome-scale near-collinear comparisons.
  const lengthDiff = Math.abs(tlen - qlen);
  const full = semiglobal ? tlen * qlen <= 20_000_000 : tlen * qlen <= 20_000_000;
  const band = full ? Math.max(tlen, qlen) : lengthDiff + 512;
  const width = 2 * band + 1;
  const offFor = (i: number, j: number): number => j - i + band;
  const loFor = (i: number): number => (semiglobal ? 0 : Math.max(0, i - band));
  const hiFor = (i: number): number => (semiglobal ? qlen + 1 : Math.min(qlen + 1, i + band + 1));
  const trace = new Uint8Array((tlen + 1) * width);

  // M/E/F rows.  Per-row arrays keep peak memory independent of sequence length.
  let pm = new Int32Array(width);
  let pe = new Int32Array(width);
  let pf = new Int32Array(width);
  pm.fill(NEG_INF);
  pe.fill(NEG_INF);
  pf.fill(NEG_INF);
  pm[offFor(0, 0)] = 0;

  let finalState = 0;
  const _finalJ = qlen;
  const _finalI = tlen;

  for (let i = 0; i <= tlen; i++) {
    const cm = new Int32Array(width);
    const ce = new Int32Array(width);
    const cf = new Int32Array(width);
    cm.fill(NEG_INF);
    ce.fill(NEG_INF);
    cf.fill(NEG_INF);
    const lo = loFor(i);
    const hi = hiFor(i);
    for (let j = lo; j < hi; j++) {
      const offset = offFor(i, j);
      if (i === 0) {
        if (j === 0) {
          cm[offset] = 0;
          continue;
        }
        cf[offset] = j === 1 ? -gapoe : cf[offset - 1] - gapExtend;
        trace[offset] = j === 1 ? 0 : 2 << 4;
        continue;
      }
      if (j === 0) {
        ce[offset] = i === 1 ? pm[offFor(0, 0)] - gapoe : pe[offset + 1] - gapExtend;
        trace[i * width + offset] = i === 1 ? 0 : 1 << 2;
        continue;
      }
      // Match/substitution.
      const po = offFor(i - 1, j - 1);
      let best = pm[po];
      let _pred = 0;
      if (pe[po] > best) {
        best = pe[po];
        _pred = 1;
      }
      if (pf[po] > best) {
        best = pf[po];
        _pred = 2;
      }
      cm[offset] = best + matrix[t[i - 1]][q[j - 1]];

      // Vertical gap (deletion).
      const eo = offFor(i - 1, j);
      best = pm[eo] - gapoe;
      _pred = 0;
      if (pe[eo] - gapExtend > best) {
        best = pe[eo] - gapExtend;
        _pred = 1;
      }
      ce[offset] = best;

      // Horizontal gap (insertion).
      const fo = offFor(i, j - 1);
      best = pm[fo] - gapoe;
      _pred = 0;
      if (pf[fo] - gapExtend > best) {
        best = pf[fo] - gapExtend;
        _pred = 2;
      }
      cf[offset] = best;

      const tcode = i * width + offset;
      let mpred = 0;
      let mbest = pm[po];
      if (pe[po] > mbest) {
        mbest = pe[po];
        mpred = 1;
      }
      if (pf[po] > mbest) {
        mbest = pf[po];
        mpred = 2;
      }
      let epred = 0;
      let ebest = pm[eo] - gapoe;
      if (pe[eo] - gapExtend > ebest) {
        ebest = pe[eo] - gapExtend;
        epred = 1;
      }
      let fpred = 0;
      let fbest = pm[fo] - gapoe;
      if (pf[fo] - gapExtend > fbest) {
        fbest = pf[fo] - gapExtend;
        fpred = 2;
      }
      trace[tcode] = mpred | (epred << 2) | (fpred << 4);
    }
    pm = cm;
    pe = ce;
    pf = cf;
  }

  // Global end; semi-global selects the best row ending at the whole query.
  let oi = tlen;
  let oj = qlen;
  if (semiglobal) {
    let best = NEG_INF;
    for (let i = 0; i <= tlen; i++) {
      const o = offFor(i, qlen);
      if (o >= 0 && o < width) {
        const v = pm[o];
        if (v > best) {
          best = v;
          oi = i;
          finalState = 0;
        }
      }
    }
  }
  oj = qlen;
  const endOffset = offFor(oi, oj);
  let best = pm[endOffset];
  finalState = 0;
  if (pe[endOffset] > best) {
    best = pe[endOffset];
    finalState = 1;
  }
  if (pf[endOffset] > best) {
    best = pf[endOffset];
    finalState = 2;
  }

  const cigar: number[] = [];
  let i = oi;
  let j = oj;
  let state = finalState;
  while (i > 0 || j > 0) {
    const off = offFor(i, j);
    if (off < 0 || off >= width) break;
    if (state === 0) {
      if (i === 0 || j === 0) break;
      cigarPush(cigar, CIGAR_MATCH, 1);
      const pred = trace[i * width + off] & 3;
      i--;
      j--;
      state = pred;
    } else if (state === 1) {
      cigarPush(cigar, CIGAR_DEL, 1);
      const tcode = i * width + off;
      i--;
      state = (trace[tcode] >> 2) & 3;
    } else {
      cigarPush(cigar, CIGAR_INS, 1);
      const tcode = i * width + off;
      j--;
      state = (trace[tcode] >> 4) & 3;
    }
  }
  cigar.reverse();
  return cigar;
}
