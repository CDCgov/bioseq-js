"use strict";
var bioseq = (() => {
  var __defProp = Object.defineProperty;
  var __getOwnPropDesc = Object.getOwnPropertyDescriptor;
  var __getOwnPropNames = Object.getOwnPropertyNames;
  var __hasOwnProp = Object.prototype.hasOwnProperty;
  var __export = (target, all) => {
    for (var name in all)
      __defProp(target, name, { get: all[name], enumerable: true });
  };
  var __copyProps = (to, from, except, desc) => {
    if (from && typeof from === "object" || typeof from === "function") {
      for (let key of __getOwnPropNames(from))
        if (!__hasOwnProp.call(to, key) && key !== except)
          __defProp(to, key, { get: () => from[key], enumerable: !(desc = __getOwnPropDesc(from, key)) || desc.enumerable });
    }
    return to;
  };
  var __toCommonJS = (mod) => __copyProps(__defProp({}, "__esModule", { value: true }), mod);

  // src/index.ts
  var src_exports = {};
  __export(src_exports, {
    BLOSUM45: () => BLOSUM45,
    BLOSUM62: () => BLOSUM62,
    BLOSUM80: () => BLOSUM80,
    CIGAR_OPS: () => CIGAR_OPS,
    PAM250: () => PAM250,
    aa24: () => aa24,
    aac: () => aac,
    align: () => align,
    alignMany: () => alignMany,
    alignParallel: () => alignParallel,
    alignSeeded: () => alignSeeded,
    alignWasm: () => alignWasm,
    alignWith: () => alignWith,
    alignmentStats: () => alignmentStats,
    alphabetSize: () => alphabetSize,
    alphabetSizeOf: () => alphabetSizeOf,
    bealign: () => bealign,
    bealignOutput: () => bealignOutput,
    bealignVariants: () => bealignVariants,
    bsg_enc_seq: () => bsg_enc_seq,
    cigar2gaps: () => cigar2gaps,
    cigar2str: () => cigar2str,
    createAligner: () => createAligner,
    createAlphabet: () => createAlphabet,
    createWasmBackend: () => createWasmBackend,
    createWorkerPool: () => createWorkerPool,
    encode: () => encode,
    genIdentityMatrix: () => genIdentityMatrix,
    genScoreMatrix: () => genScoreMatrix,
    gen_query_profile: () => gen_query_profile,
    gen_score_matrix: () => gen_score_matrix,
    makeAlphabetMap: () => makeAlphabetMap,
    makeIntArray: () => makeIntArray,
    matrices: () => matrices,
    nac: () => nac,
    nt5: () => nt5,
    reverseComplement: () => reverseComplement,
    seed: () => seed,
    str2cigar: () => str2cigar
  });

  // src/alphabet.ts
  function makeIntArray(length, bitSize, fill) {
    const arr = bitSize <= 8 ? new Int8Array(length) : bitSize <= 16 ? new Int16Array(length) : new Int32Array(length);
    if (fill !== void 0 && fill !== 0) arr.fill(fill);
    return arr;
  }
  function makeAlphabetMap(str, defaultVal) {
    const aMap = makeIntArray(256, 8, defaultVal);
    const lstr = str.toLowerCase();
    for (let n = 0; n < str.length; n++) {
      aMap[str.charCodeAt(n)] = n;
      aMap[lstr.charCodeAt(n)] = n;
    }
    return aMap;
  }
  var nt5 = makeAlphabetMap("ACGT", 4);
  var nac = makeAlphabetMap("ACGTURYMKWSBDHVN", 16);
  var aac = makeAlphabetMap("ARNDCQEGHILKMFPSTWYVBZX", 32);
  var aa24 = makeAlphabetMap("ARNDCQEGHILKMFPSTWYVBZX*", 22);
  function encode(seq, table = nt5) {
    const s = new Uint8Array(seq.length);
    for (let i = 0; i < seq.length; i++) {
      const c = seq.charCodeAt(i);
      s[i] = table[c < 256 ? c : 0];
    }
    return s;
  }
  function alphabetSize(table) {
    let max = 0;
    for (let i = 0; i < table.length; i++) if (table[i] > max) max = table[i];
    return max + 1;
  }
  var COMPLEMENT = {
    A: "T",
    C: "G",
    G: "C",
    T: "A",
    U: "A",
    R: "Y",
    Y: "R",
    S: "S",
    W: "W",
    K: "M",
    M: "K",
    B: "V",
    V: "B",
    D: "H",
    H: "D",
    N: "N"
  };
  function reverseComplement(seq) {
    let out = "";
    for (let i = seq.length - 1; i >= 0; i--) {
      const c = seq[i];
      const up = c.toUpperCase();
      const comp = COMPLEMENT[up];
      out += comp === void 0 ? c : c === up ? comp : comp.toLowerCase();
    }
    return out;
  }

  // src/cigar.ts
  var CIGAR_OPS = "MIDNSHP=XB";
  var CIGAR_MATCH = 0;
  var CIGAR_INS = 1;
  var CIGAR_DEL = 2;
  var CIGAR_SOFT_CLIP = 4;
  function cigar2str(cigar) {
    let s = "";
    for (let k = 0; k < cigar.length; k++) s += (cigar[k] >>> 4).toString() + CIGAR_OPS.charAt(cigar[k] & 15);
    return s;
  }
  function cigarPush(cigar, op, len) {
    const last = cigar.length - 1;
    if (last < 0 || op !== (cigar[last] & 15)) cigar.push(len << 4 | op);
    else cigar[last] += len << 4;
  }
  function str2cigar(str) {
    const out = [];
    const re = /(\d+)([MIDNSHP=XB])/gy;
    let m = re.exec(str);
    let consumed = 0;
    while (m !== null) {
      out.push(Number(m[1]) << 4 | CIGAR_OPS.indexOf(m[2]));
      consumed = re.lastIndex;
      m = re.exec(str);
    }
    if (consumed !== str.length) throw new SyntaxError(`Invalid CIGAR string: ${str}`);
    return out;
  }
  function cigar2gaps(reference, query, start, cigar, fixed) {
    let oq = "";
    let ot = "";
    let lq = 0;
    let lt = start;
    for (let k = 0; k < cigar.length; k++) {
      const op = cigar[k] & 15;
      const len = cigar[k] >>> 4;
      if (op === CIGAR_MATCH || op === 7 || op === 8) {
        oq += query.substr(lq, len);
        ot += reference.substr(lt, len);
        lq += len;
        lt += len;
      } else if (op === CIGAR_INS) {
        if (!fixed) {
          oq += query.substr(lq, len);
          ot += "-".repeat(len);
        }
        lq += len;
      } else if (op === CIGAR_DEL) {
        oq += "-".repeat(len);
        ot += reference.substr(lt, len);
        lt += len;
      } else if (op === CIGAR_SOFT_CLIP) {
        lq += len;
      }
    }
    return [ot, oq];
  }
  function alignmentStats(reference, query, aln) {
    let matches = 0;
    let mismatches = 0;
    let insertions = 0;
    let deletions = 0;
    let gapOpens = 0;
    let ext = "";
    let lq = 0;
    let lt = aln.position;
    for (const c of aln.CIGAR) {
      const op = c & 15;
      const len = c >>> 4;
      if (op === CIGAR_MATCH || op === 7 || op === 8) {
        let runOp = "";
        let runLen = 0;
        for (let n = 0; n < len; n++) {
          const same = reference[lt + n].toUpperCase() === query[lq + n].toUpperCase();
          if (same) matches++;
          else mismatches++;
          const o = same ? "=" : "X";
          if (o === runOp) runLen++;
          else {
            if (runLen) ext += runLen + runOp;
            runOp = o;
            runLen = 1;
          }
        }
        if (runLen) ext += runLen + runOp;
        lq += len;
        lt += len;
      } else {
        ext += len + CIGAR_OPS.charAt(op);
        if (op === CIGAR_INS) {
          insertions += len;
          gapOpens++;
          lq += len;
        } else if (op === CIGAR_DEL) {
          deletions += len;
          gapOpens++;
          lt += len;
        } else if (op === CIGAR_SOFT_CLIP) {
          lq += len;
        }
      }
    }
    const length = matches + mismatches + insertions + deletions;
    return {
      matches,
      mismatches,
      insertions,
      deletions,
      gapOpens,
      length,
      identity: length ? matches / length : 0,
      extendedCigar: ext
    };
  }

  // src/linear.ts
  var NEG_INF = -(1 << 29);
  function linearTraceback(t, q, opts) {
    const { matrix, gapOpen, gapExtend, tlen, qlen, semiglobal } = opts;
    const gapoe = gapOpen + gapExtend;
    const lengthDiff = Math.abs(tlen - qlen);
    const full = semiglobal ? tlen * qlen <= 2e7 : tlen * qlen <= 2e7;
    const band = full ? Math.max(tlen, qlen) : lengthDiff + 512;
    const width = 2 * band + 1;
    const offFor = (i2, j2) => j2 - i2 + band;
    const loFor = (i2) => semiglobal ? 0 : Math.max(0, i2 - band);
    const hiFor = (i2) => semiglobal ? qlen + 1 : Math.min(qlen + 1, i2 + band + 1);
    const maxCells = semiglobal ? qlen + 1 : 2 * band + 1;
    const trace = new Uint8Array((tlen + 1) * maxCells);
    const trowFor = (i2) => i2 * maxCells;
    let pm = new Int32Array(width);
    let pe = new Int32Array(width);
    let pf = new Int32Array(width);
    let cm = new Int32Array(width);
    let ce = new Int32Array(width);
    let cf = new Int32Array(width);
    pm.fill(NEG_INF);
    pe.fill(NEG_INF);
    pf.fill(NEG_INF);
    pm[offFor(0, 0)] = 0;
    let finalState = 0;
    for (let i2 = 0; i2 <= tlen; i2++) {
      cm.fill(NEG_INF);
      ce.fill(NEG_INF);
      cf.fill(NEG_INF);
      const lo = loFor(i2);
      const hi = hiFor(i2);
      const trow = trowFor(i2);
      for (let j2 = lo; j2 < hi; j2++) {
        const offset = offFor(i2, j2);
        const tcol = j2 - lo;
        if (i2 === 0) {
          if (j2 === 0) {
            cm[offset] = 0;
            continue;
          }
          cf[offset] = j2 === 1 ? -gapoe : cf[offset - 1] - gapExtend;
          trace[trow + tcol] = j2 === 1 ? 0 : 2 << 4;
          continue;
        }
        if (j2 === 0) {
          ce[offset] = i2 === 1 ? pm[offFor(0, 0)] - gapoe : pe[offset + 1] - gapExtend;
          trace[trow + tcol] = i2 === 1 ? 0 : 1 << 2;
          continue;
        }
        const po = offFor(i2 - 1, j2 - 1);
        let best2 = pm[po];
        let _pred = 0;
        if (pe[po] > best2) {
          best2 = pe[po];
          _pred = 1;
        }
        if (pf[po] > best2) {
          best2 = pf[po];
          _pred = 2;
        }
        cm[offset] = best2 + matrix[t[i2 - 1]][q[j2 - 1]];
        const eo = offFor(i2 - 1, j2);
        best2 = pm[eo] - gapoe;
        _pred = 0;
        if (pe[eo] - gapExtend > best2) {
          best2 = pe[eo] - gapExtend;
          _pred = 1;
        }
        ce[offset] = best2;
        const fo = offFor(i2, j2 - 1);
        best2 = pm[fo] - gapoe;
        _pred = 0;
        if (pf[fo] - gapExtend > best2) {
          best2 = pf[fo] - gapExtend;
          _pred = 2;
        }
        cf[offset] = best2;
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
        trace[trow + tcol] = mpred | epred << 2 | fpred << 4;
      }
      let tmp = pm;
      pm = cm;
      cm = tmp;
      tmp = pe;
      pe = ce;
      ce = tmp;
      tmp = pf;
      pf = cf;
      cf = tmp;
    }
    let oi = tlen;
    let oj = qlen;
    let best = NEG_INF;
    if (semiglobal) {
      for (let i2 = 0; i2 <= tlen; i2++) {
        const o = offFor(i2, qlen);
        if (o >= 0 && o < width) {
          const v = pm[o];
          if (v > best) {
            best = v;
            oi = i2;
            finalState = 0;
          }
        }
      }
    }
    const endOffset = offFor(oi, oj);
    if (!semiglobal) {
      best = pm[endOffset];
      finalState = 0;
      if (pe[endOffset] > best) {
        best = pe[endOffset];
        finalState = 1;
      }
      if (pf[endOffset] > best) {
        best = pf[endOffset];
        finalState = 2;
      }
    }
    const cigar = [];
    let i = oi;
    let j = oj;
    let state = finalState;
    while (i > 0 || j > 0) {
      const off = offFor(i, j);
      if (off < 0 || off >= width) break;
      const tcode = trowFor(i) + (j - loFor(i));
      if (state === 0) {
        if (i === 0 || j === 0) break;
        cigarPush(cigar, CIGAR_MATCH, 1);
        const pred = trace[tcode] & 3;
        i--;
        j--;
        state = pred;
      } else if (state === 1) {
        cigarPush(cigar, CIGAR_DEL, 1);
        i--;
        state = trace[tcode] >> 2 & 3;
      } else {
        cigarPush(cigar, CIGAR_INS, 1);
        j--;
        state = trace[tcode] >> 4 & 3;
      }
    }
    if (i > 0) cigarPush(cigar, CIGAR_DEL, i);
    if (j > 0) cigarPush(cigar, CIGAR_INS, j);
    cigar.reverse();
    return cigar;
  }

  // src/matrices.ts
  var BLOSUM62 = [
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, -2, -1, 0, -4],
    // A
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, -1, 0, -1, -4],
    // R
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3, 3, 0, -1, -4],
    // N
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3, 4, 1, -1, -4],
    // D
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -2, -4],
    // C
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, 0, 3, -1, -4],
    // Q
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1, -4],
    // E
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, -1, -2, -1, -4],
    // G
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, 0, 0, -1, -4],
    // H
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, -3, -3, -1, -4],
    // I
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, -4, -3, -1, -4],
    // L
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, 0, 1, -1, -4],
    // K
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, -3, -1, -1, -4],
    // M
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, -3, -3, -1, -4],
    // F
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, -2, -1, -2, -4],
    // P
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2, 0, 0, 0, -4],
    // S
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0, -1, -1, 0, -4],
    // T
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3, -4, -3, -2, -4],
    // W
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1, -3, -2, -1, -4],
    // Y
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4, -3, -2, -1, -4],
    // V
    [-2, -1, 3, 4, -3, 0, 1, -1, 0, -3, -4, 0, -3, -3, -2, 0, -1, -4, -3, -3, 4, 1, -1, -4],
    // B
    [-1, 0, 0, 1, -3, 3, 4, -2, 0, -3, -3, 1, -1, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1, -4],
    // Z
    [0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2, 0, 0, -2, -1, -1, -1, -1, -1, -4],
    // X
    [-4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, 1]
    // *
  ];
  var BLOSUM80 = [
    [7, -3, -3, -3, -1, -2, -2, 0, -3, -3, -3, -1, -2, -4, -1, 2, 0, -5, -4, -1, -3, -2, -1, -8],
    // A
    [-3, 9, -1, -3, -6, 1, -1, -4, 0, -5, -4, 3, -3, -5, -3, -2, -2, -5, -4, -4, -2, 0, -2, -8],
    // R
    [-3, -1, 9, 2, -5, 0, -1, -1, 1, -6, -6, 0, -4, -6, -4, 1, 0, -7, -4, -5, 5, -1, -2, -8],
    // N
    [-3, -3, 2, 10, -7, -1, 2, -3, -2, -7, -7, -2, -6, -6, -3, -1, -2, -8, -6, -6, 6, 1, -3, -8],
    // D
    [-1, -6, -5, -7, 13, -5, -7, -6, -7, -2, -3, -6, -3, -4, -6, -2, -2, -5, -5, -2, -6, -7, -4, -8],
    // C
    [-2, 1, 0, -1, -5, 9, 3, -4, 1, -5, -4, 2, -1, -5, -3, -1, -1, -4, -3, -4, -1, 5, -2, -8],
    // Q
    [-2, -1, -1, 2, -7, 3, 8, -4, 0, -6, -6, 1, -4, -6, -2, -1, -2, -6, -5, -4, 1, 6, -2, -8],
    // E
    [0, -4, -1, -3, -6, -4, -4, 9, -4, -7, -7, -3, -5, -6, -5, -1, -3, -6, -6, -6, -2, -4, -3, -8],
    // G
    [-3, 0, 1, -2, -7, 1, 0, -4, 12, -6, -5, -1, -4, -2, -4, -2, -3, -4, 3, -5, -1, 0, -2, -8],
    // H
    [-3, -5, -6, -7, -2, -5, -6, -7, -6, 7, 2, -5, 2, -1, -5, -4, -2, -5, -3, 4, -6, -6, -2, -8],
    // I
    [-3, -4, -6, -7, -3, -4, -6, -7, -5, 2, 6, -4, 3, 0, -5, -4, -3, -4, -2, 1, -7, -5, -2, -8],
    // L
    [-1, 3, 0, -2, -6, 2, 1, -3, -1, -5, -4, 8, -3, -5, -2, -1, -1, -6, -4, -4, -1, 1, -2, -8],
    // K
    [-2, -3, -4, -6, -3, -1, -4, -5, -4, 2, 3, -3, 9, 0, -4, -3, -1, -3, -3, 1, -5, -3, -2, -8],
    // M
    [-4, -5, -6, -6, -4, -5, -6, -6, -2, -1, 0, -5, 0, 10, -6, -4, -4, 0, 4, -2, -6, -6, -3, -8],
    // F
    [-1, -3, -4, -3, -6, -3, -2, -5, -4, -5, -5, -2, -4, -6, 12, -2, -3, -7, -6, -4, -4, -2, -3, -8],
    // P
    [2, -2, 1, -1, -2, -1, -1, -1, -2, -4, -4, -1, -3, -4, -2, 7, 2, -6, -3, -3, 0, -1, -1, -8],
    // S
    [0, -2, 0, -2, -2, -1, -2, -3, -3, -2, -3, -1, -1, -4, -3, 2, 8, -5, -3, 0, -1, -2, -1, -8],
    // T
    [-5, -5, -7, -8, -5, -4, -6, -6, -4, -5, -4, -6, -3, 0, -7, -6, -5, 16, 3, -5, -8, -5, -5, -8],
    // W
    [-4, -4, -4, -6, -5, -3, -5, -6, 3, -3, -2, -4, -3, 4, -6, -3, -3, 3, 11, -3, -5, -4, -3, -8],
    // Y
    [-1, -4, -5, -6, -2, -4, -4, -6, -5, 4, 1, -4, 1, -2, -4, -3, 0, -5, -3, 7, -6, -4, -2, -8],
    // V
    [-3, -2, 5, 6, -6, -1, 1, -2, -1, -6, -7, -1, -5, -6, -4, 0, -1, -8, -5, -6, 6, 0, -3, -8],
    // B
    [-2, 0, -1, 1, -7, 5, 6, -4, 0, -6, -5, 1, -3, -6, -2, -1, -2, -5, -4, -4, 0, 6, -1, -8],
    // Z
    [-1, -2, -2, -3, -4, -2, -2, -3, -2, -2, -2, -2, -2, -3, -3, -1, -1, -5, -3, -2, -3, -1, -2, -8],
    // X
    [-8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, 1]
    // *
  ];
  var BLOSUM45 = [
    [5, -2, -1, -2, -1, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -2, -2, 0, -1, -1, 0, -5],
    // A
    [-2, 7, 0, -1, -3, 1, 0, -2, 0, -3, -2, 3, -1, -2, -2, -1, -1, -2, -1, -2, -1, 0, -1, -5],
    // R
    [-1, 0, 6, 2, -2, 0, 0, 0, 1, -2, -3, 0, -2, -2, -2, 1, 0, -4, -2, -3, 4, 0, -1, -5],
    // N
    [-2, -1, 2, 7, -3, 0, 2, -1, 0, -4, -3, 0, -3, -4, -1, 0, -1, -4, -2, -3, 5, 1, -1, -5],
    // D
    [-1, -3, -2, -3, 12, -3, -3, -3, -3, -3, -2, -3, -2, -2, -4, -1, -1, -5, -3, -1, -2, -3, -2, -5],
    // C
    [-1, 1, 0, 0, -3, 6, 2, -2, 1, -2, -2, 1, 0, -4, -1, 0, -1, -2, -1, -3, 0, 4, -1, -5],
    // Q
    [-1, 0, 0, 2, -3, 2, 6, -2, 0, -3, -2, 1, -2, -3, 0, 0, -1, -3, -2, -3, 1, 4, -1, -5],
    // E
    [0, -2, 0, -1, -3, -2, -2, 7, -2, -4, -3, -2, -2, -3, -2, 0, -2, -2, -3, -3, -1, -2, -1, -5],
    // G
    [-2, 0, 1, 0, -3, 1, 0, -2, 10, -3, -2, -1, 0, -2, -2, -1, -2, -3, 2, -3, 0, 0, -1, -5],
    // H
    [-1, -3, -2, -4, -3, -2, -3, -4, -3, 5, 2, -3, 2, 0, -2, -2, -1, -2, 0, 3, -3, -3, -1, -5],
    // I
    [-1, -2, -3, -3, -2, -2, -2, -3, -2, 2, 5, -3, 2, 1, -3, -3, -1, -2, 0, 1, -3, -2, -1, -5],
    // L
    [-1, 3, 0, 0, -3, 1, 1, -2, -1, -3, -3, 5, -1, -3, -1, -1, -1, -2, -1, -2, 0, 1, -1, -5],
    // K
    [-1, -1, -2, -3, -2, 0, -2, -2, 0, 2, 2, -1, 6, 0, -2, -2, -1, -2, 0, 1, -2, -1, -1, -5],
    // M
    [-2, -2, -2, -4, -2, -4, -3, -3, -2, 0, 1, -3, 0, 8, -3, -2, -1, 1, 3, 0, -3, -3, -1, -5],
    // F
    [-1, -2, -2, -1, -4, -1, 0, -2, -2, -2, -3, -1, -2, -3, 9, -1, -1, -3, -3, -3, -2, -1, -1, -5],
    // P
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -3, -1, -2, -2, -1, 4, 2, -4, -2, -1, 0, 0, 0, -5],
    // S
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -1, -1, 2, 5, -3, -1, 0, 0, -1, 0, -5],
    // T
    [-2, -2, -4, -4, -5, -2, -3, -2, -3, -2, -2, -2, -2, 1, -3, -4, -3, 15, 3, -3, -4, -2, -2, -5],
    // W
    [-2, -1, -2, -2, -3, -1, -2, -3, 2, 0, 0, -1, 0, 3, -3, -2, -1, 3, 8, -1, -2, -2, -1, -5],
    // Y
    [0, -2, -3, -3, -1, -3, -3, -3, -3, 3, 1, -2, 1, 0, -3, -1, 0, -3, -1, 5, -3, -3, -1, -5],
    // V
    [-1, -1, 4, 5, -2, 0, 1, -1, 0, -3, -3, 0, -2, -3, -2, 0, 0, -4, -2, -3, 4, 2, -1, -5],
    // B
    [-1, 0, 0, 1, -3, 4, 4, -2, 0, -3, -2, 1, -1, -3, -1, 0, -1, -2, -2, -3, 2, 4, -1, -5],
    // Z
    [0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 0, 0, -2, -1, -1, -1, -1, -1, -5],
    // X
    [-5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, 1]
    // *
  ];
  var PAM250 = [
    [2, -2, 0, 0, -2, 0, 0, 1, -1, -1, -2, -1, -1, -3, 1, 1, 1, -6, -3, 0, 0, 0, 0, -8],
    // A
    [-2, 6, 0, -1, -4, 1, -1, -3, 2, -2, -3, 3, 0, -4, 0, 0, -1, 2, -4, -2, -1, 0, -1, -8],
    // R
    [0, 0, 2, 2, -4, 1, 1, 0, 2, -2, -3, 1, -2, -3, 0, 1, 0, -4, -2, -2, 2, 1, 0, -8],
    // N
    [0, -1, 2, 4, -5, 2, 3, 1, 1, -2, -4, 0, -3, -6, -1, 0, 0, -7, -4, -2, 3, 3, -1, -8],
    // D
    [-2, -4, -4, -5, 12, -5, -5, -3, -3, -2, -6, -5, -5, -4, -3, 0, -2, -8, 0, -2, -4, -5, -3, -8],
    // C
    [0, 1, 1, 2, -5, 4, 2, -1, 3, -2, -2, 1, -1, -5, 0, -1, -1, -5, -4, -2, 1, 3, -1, -8],
    // Q
    [0, -1, 1, 3, -5, 2, 4, 0, 1, -2, -3, 0, -2, -5, -1, 0, 0, -7, -4, -2, 3, 3, -1, -8],
    // E
    [1, -3, 0, 1, -3, -1, 0, 5, -2, -3, -4, -2, -3, -5, 0, 1, 0, -7, -5, -1, 0, 0, -1, -8],
    // G
    [-1, 2, 2, 1, -3, 3, 1, -2, 6, -2, -2, 0, -2, -2, 0, -1, -1, -3, 0, -2, 1, 2, -1, -8],
    // H
    [-1, -2, -2, -2, -2, -2, -2, -3, -2, 5, 2, -2, 2, 1, -2, -1, 0, -5, -1, 4, -2, -2, -1, -8],
    // I
    [-2, -3, -3, -4, -6, -2, -3, -4, -2, 2, 6, -3, 4, 2, -3, -3, -2, -2, -1, 2, -3, -3, -1, -8],
    // L
    [-1, 3, 1, 0, -5, 1, 0, -2, 0, -2, -3, 5, 0, -5, -1, 0, 0, -3, -4, -2, 1, 0, -1, -8],
    // K
    [-1, 0, -2, -3, -5, -1, -2, -3, -2, 2, 4, 0, 6, 0, -2, -2, -1, -4, -2, 2, -2, -2, -1, -8],
    // M
    [-3, -4, -3, -6, -4, -5, -5, -5, -2, 1, 2, -5, 0, 9, -5, -3, -3, 0, 7, -1, -4, -5, -2, -8],
    // F
    [1, 0, 0, -1, -3, 0, -1, 0, 0, -2, -3, -1, -2, -5, 6, 1, 0, -6, -5, -1, -1, 0, -1, -8],
    // P
    [1, 0, 1, 0, 0, -1, 0, 1, -1, -1, -3, 0, -2, -3, 1, 2, 1, -2, -3, -1, 0, 0, 0, -8],
    // S
    [1, -1, 0, 0, -2, -1, 0, 0, -1, 0, -2, 0, -1, -3, 0, 1, 3, -5, -3, 0, 0, -1, 0, -8],
    // T
    [-6, 2, -4, -7, -8, -5, -7, -7, -3, -5, -2, -3, -4, 0, -6, -2, -5, 17, 0, -6, -5, -6, -4, -8],
    // W
    [-3, -4, -2, -4, 0, -4, -4, -5, 0, -1, -1, -4, -2, 7, -5, -3, -3, 0, 10, -2, -3, -4, -2, -8],
    // Y
    [0, -2, -2, -2, -2, -2, -2, -1, -2, 4, 2, -2, 2, -1, -1, -1, 0, -6, -2, 4, -2, -2, -1, -8],
    // V
    [0, -1, 2, 3, -4, 1, 3, 0, 1, -2, -3, 1, -2, -4, -1, 0, 0, -5, -3, -2, 3, 2, -1, -8],
    // B
    [0, 0, 1, 3, -5, 3, 3, 0, 2, -2, -3, 0, -2, -5, 0, 0, -1, -6, -4, -2, 2, 3, -1, -8],
    // Z
    [0, -1, 0, -1, -3, -1, -1, -1, -1, -1, -1, -1, -1, -2, -1, 0, 0, -4, -2, -1, -1, -1, -1, -8],
    // X
    [-8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, -8, 1]
    // *
  ];
  var matrices = {
    BLOSUM62,
    BLOSUM80,
    BLOSUM45,
    PAM250
  };

  // src/normalize.ts
  function absPair(gap) {
    if (gap === void 0) return [1, 1];
    if (typeof gap === "number") return [0, Math.abs(gap)];
    return [Math.abs(gap[0]), Math.abs(gap[1])];
  }
  function isPair(m) {
    return m !== void 0 && m.length === 2 && typeof m[0] === "number" && typeof m[1] === "number";
  }
  function resolveMatrix(matrix, table) {
    if (isPair(matrix)) return genScoreMatrix(alphabetSize(table), matrix[0], matrix[1]);
    if (matrix !== void 0) return matrix;
    const n = alphabetSize(table);
    const m = genScoreMatrix(n, 1, -1);
    if (table === nac) {
      for (let a = 0; a < 16; a++) for (let b = 0; b < n; b++) if (a !== b) m[a][b] = 0;
    }
    return m;
  }
  function resolveBand(band, tlen, qlen) {
    const lenDiff = tlen > qlen ? tlen - qlen : qlen - tlen;
    if (band == null || band < 0) return Math.max(tlen, qlen);
    return Math.max(Math.floor(band), lenDiff);
  }
  function grow(current, min, factory) {
    return current !== null && current.length >= min ? current : factory(min);
  }
  function checkCodes(s, n, what) {
    for (let i = 0; i < s.length; i++) {
      if (!(s[i] >= 0 && s[i] < n)) {
        throw new RangeError(
          `${what} position ${i} encodes to symbol ${s[i]}, outside the ${n}x${n} score matrix. Check that the encoding table matches the matrix (e.g. use aa24 with BLOSUM62).`
        );
      }
    }
  }
  function normalizeAlign(reference, query, options = {}) {
    const mode = options.mode ?? "local";
    if (mode !== "local" && mode !== "global" && mode !== "semiglobal" && mode !== "splice")
      throw new TypeError(`Unknown mode: ${mode}`);
    const preset = options.preset === "protein" ? { table: aa24, matrix: BLOSUM62, gap: [11, 1] } : {};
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
      scoreOnly: options.scoreOnly === true
    };
  }

  // src/align.ts
  var NEG_INF2 = -(1 << 29);
  var MAX_TRACEBACK_CELLS = 2 ** 31;
  var AUTO_LINEAR_TRACEBACK_CELLS = 16 * 1024 * 1024;
  function complementCodes(q) {
    const out = new Uint8Array(q.length);
    for (let i = 0; i < q.length; i++) {
      const c = q[q.length - 1 - i];
      out[i] = c === 0 ? 3 : c === 1 ? 2 : c === 2 ? 1 : c === 3 ? 0 : c;
    }
    return out;
  }
  var scratchH = null;
  var scratchE = null;
  var scratchZ = null;
  var scratchQP = null;
  function genScoreMatrix(n, match, mismatch) {
    const b = mismatch > 0 ? -mismatch : mismatch;
    const m = [];
    for (let i = 0; i < n; i++) {
      m[i] = [];
      for (let j = 0; j < n; j++) m[i][j] = i === n - 1 || j === n - 1 ? 0 : i === j ? match : b;
    }
    return m;
  }
  function genIdentityMatrix(match = 1, mismatch = 0) {
    return (n) => genScoreMatrix(n, match, mismatch);
  }
  function alignWith(reference, query, options = {}) {
    const strand = options.strand ?? "+";
    if (strand === "both" || strand === "-") {
      if (options.table === void 0 || options.table === nt5 || options.table === nac) {
        const rc = typeof query === "string" ? reverseComplement(query) : complementCodes(query);
        if (strand === "-") {
          const minus2 = alignWith(reference, rc, { ...options, strand: "+" });
          return minus2 === null ? null : { ...minus2, strand: "-" };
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
      gapExtend: gape
    } = normalizeAlign(reference, query, options);
    const qp = grow(scratchQP, nsym * qlen, (n) => new Int32Array(n));
    scratchQP = qp;
    for (let a = 0; a < nsym; a++) {
      const row = matrix[a];
      for (let j = 0; j < qlen; j++) qp[a * qlen + j] = row[q[j]];
    }
    const w = isSemi ? Math.max(tlen, qlen) : band;
    const gapoe = gapo + gape;
    scratchH = grow(scratchH, qlen + 1, (n) => new Int32Array(n));
    scratchE = grow(scratchE, qlen + 1, (n) => new Int32Array(n));
    const H = scratchH;
    const E = scratchE;
    if (isLocal) {
      H.fill(0, 0, qlen + 1);
      E.fill(0, 0, qlen + 1);
    }
    if (!isLocal) {
      H[0] = 0;
      E[0] = w >= 1 ? -(gapoe + gapoe) : NEG_INF2;
      for (let j = 1; j <= qlen; j++) {
        H[j] = j > w ? NEG_INF2 : -(gapoe + gape * (j - 1));
        E[j] = j >= w ? NEG_INF2 : -(gapoe + gapoe + gape * j);
      }
    }
    const bw = qlen < 2 * w + 1 ? qlen : 2 * w + 1;
    const linear = !isLocal && (options.traceback === "linear" || options.traceback === void 0 && tlen * bw > AUTO_LINEAR_TRACEBACK_CELLS);
    if (!scoreOnly && !linear && tlen * bw > MAX_TRACEBACK_CELLS) {
      throw new RangeError(
        `Traceback matrix would need ${tlen * bw} cells; use the band option, scoreOnly, or shorter sequences.`
      );
    }
    if (!scoreOnly && !linear) scratchZ = grow(scratchZ, tlen * bw, (n) => new Uint8Array(n));
    const z = scoreOnly || linear ? new Uint8Array(0) : scratchZ;
    let max = 0;
    let endI = -1;
    let endJ = -1;
    let semiBest = NEG_INF2;
    let dropped = false;
    const xDrop = options.xDrop !== void 0 ? Math.max(0, options.xDrop) : Infinity;
    const zDrop = options.zDrop !== void 0 ? Math.max(0, options.zDrop) : Infinity;
    const isSplice = options.mode === "splice";
    const spliceOpen = isSplice ? new Uint8Array(tlen) : null;
    if (spliceOpen) {
      for (let i2 = 0; i2 < tlen; i2++) {
        spliceOpen[i2] = t[i2] === 2 && t[i2 + 1] === 3 || t[i2] === 0 && t[i2 + 1] === 3 ? 1 : 0;
      }
    }
    for (let i2 = 0; i2 < tlen; i2++) {
      let h1 = 0;
      let f = 0;
      let m = 0;
      let mj = -1;
      const qoff = t[i2] * qlen;
      const beg = i2 > w ? i2 - w : 0;
      const end = i2 + w + 1 < qlen ? i2 + w + 1 : qlen;
      const zoff = i2 * bw - beg;
      if (isSemi) {
        h1 = 0;
        f = -gapoe;
      } else if (!isLocal) {
        h1 = i2 >= w ? NEG_INF2 : -(gapoe + gape * i2);
        f = i2 >= w ? NEG_INF2 : -(gapoe + gapoe + gape * i2);
      }
      for (let j = beg; j < end; j++) {
        let e = E[j];
        let h = H[j];
        let d;
        H[j] = h1;
        h += qp[qoff + j];
        d = h > e ? 0 : 1;
        h = h > e ? h : e;
        d = h > f ? d : 2;
        h = h > f ? h : f;
        if (isLocal && !(h > 0)) d = 64;
        h1 = h;
        mj = m > h ? mj : j;
        m = m > h ? m : h;
        const open = spliceOpen !== null && spliceOpen[i2] ? Math.min(gapoe, gape) : gapoe;
        h -= open;
        if (isLocal && h < 0) h = 0;
        e -= gape;
        d |= e > h ? 4 : 0;
        e = e > h ? e : h;
        E[j] = e;
        f -= gape;
        d |= f > h ? 32 : 0;
        f = f > h ? f : h;
        if (!scoreOnly) z[zoff + j] = d;
      }
      H[end] = h1;
      E[end] = isLocal ? 0 : NEG_INF2;
      if (isLocal) {
        if (m > max) {
          max = m;
          endI = i2;
          endJ = mj;
        }
        if (max > 0 && endI >= 0 && max - m > xDrop) dropped = true;
        if (zDrop !== Infinity && max > 0 && endI >= 0 && m < zDrop) dropped = true;
      } else if (isSemi && h1 > semiBest) {
        semiBest = h1;
        endI = i2;
      }
    }
    let score;
    let refEnd;
    let queryEnd;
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
    if (linear) {
      const cigar2 = linearTraceback(t, q, {
        matrix,
        gapOpen: gapo,
        gapExtend: gape,
        tlen,
        qlen,
        semiglobal: isSemi
      });
      let refStart2 = 0;
      if (isSemi) {
        let consumedReference = 0;
        for (const packed of cigar2) {
          const op = packed & 15;
          const len = packed >> 4;
          if (op === CIGAR_MATCH || op === CIGAR_DEL) consumedReference += len;
        }
        refStart2 = refEnd - consumedReference;
      }
      return { score, position: refStart2, CIGAR: cigar2, refStart: refStart2, refEnd, queryStart: 0, queryEnd };
    }
    const cigar = [];
    const push = (op, len) => cigarPush(cigar, op, len);
    let i;
    let k;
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
      which = tmp >> (which << 1) & 3;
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

  // src/alphabet-user.ts
  function createAlphabet(str, defaultVal = 0) {
    return makeAlphabetMap(str, defaultVal);
  }
  function alphabetSizeOf(table) {
    return alphabetSize(table);
  }

  // src/batch.ts
  function createAligner(fixed, options) {
    const opts = options ?? {};
    const fixedIsReference = opts.fixed !== "query";
    const base = { ...opts };
    delete base.fixed;
    const resolved = normalizeAlign(fixedIsReference ? fixed : "", fixedIsReference ? "" : fixed, base);
    const fixedLen = fixedIsReference ? resolved.tlen : resolved.qlen;
    return {
      length: fixedLen,
      align(query, optsOrScore) {
        return alignWith(
          fixedIsReference ? fixed : query,
          fixedIsReference ? query : fixed,
          optsOrScore ? { ...base, ...optsOrScore } : base
        );
      },
      alignMany(queries, batchOpts) {
        const opts2 = batchOpts ? { ...base, ...batchOpts } : base;
        return queries.map(
          (q) => alignWith(fixedIsReference ? fixed : q, fixedIsReference ? q : fixed, opts2)
        );
      }
    };
  }
  function alignMany(reference, queries, options) {
    return createAligner(reference, options).alignMany(queries, options);
  }

  // src/bealign.ts
  var NEG_INF3 = -(1 << 29);
  var scratch = null;
  var scratchInt = false;
  var bealignVariants = {
    pairwise: { output: "pairwise" },
    refmap: { output: "refmap" }
  };
  function bealignOutput(options) {
    return options.output ?? "pairwise";
  }
  function bealign(reference, query, options = {}) {
    const mode = options.mode ?? "local";
    if (mode !== "local" && mode !== "global")
      throw new TypeError(`bealign supports modes local and global, got ${mode}`);
    const isLocal = mode === "local";
    const scoreOnly = options.scoreOnly === true;
    const { t, q, tlen, qlen, matrix, nsym, band: w } = normalizeAlign(reference, query, options);
    let minScore = 0;
    let maxScore = 0;
    for (let a = 0; a < nsym; a++)
      for (let b = 0; b < nsym; b++) {
        if (matrix[a][b] < minScore) minScore = matrix[a][b];
        if (matrix[a][b] > maxScore) maxScore = matrix[a][b];
      }
    const scoreWeight = Math.max(-minScore, maxScore);
    const openGap = options.gap === void 0 ? 2 * scoreWeight : typeof options.gap === "number" ? Math.abs(options.gap) : Math.abs(options.gap[0]);
    const extendGap = options.gap === void 0 ? (maxScore + minScore) / (40 / 3) : typeof options.gap === "number" ? 0 : Math.abs(options.gap[1]);
    const miscall = options.miscall ?? 3 * scoreWeight;
    const W = qlen + 1;
    const size = (tlen + 1) * W;
    const integerScores = Number.isInteger(openGap) && Number.isInteger(extendGap) && Number.isInteger(miscall) && matrix.every((row) => row.every((v) => Number.isInteger(v)));
    if (scratch === null || scratch.length < 3 * size || scratchInt !== integerScores) {
      scratch = integerScores ? new Int32Array(3 * size) : new Float64Array(3 * size);
      scratchInt = integerScores;
    }
    const H = (integerScores ? scratch : scratch).subarray(0, size);
    const D = (integerScores ? scratch : scratch).subarray(size, 2 * size);
    const I = (integerScores ? scratch : scratch).subarray(2 * size, 3 * size);
    H.fill(0, 0, size);
    D.fill(0, 0, size);
    I.fill(0, 0, size);
    const tHom = new Uint8Array(tlen);
    for (let k = 2; k < tlen; k++) tHom[k] = t[k] === t[k - 1] && t[k] === t[k - 2] ? 1 : 0;
    const qHom = new Uint8Array(qlen);
    for (let k = 2; k < qlen; k++) qHom[k] = q[k] === q[k - 1] && q[k] === q[k - 2] ? 1 : 0;
    let best = 0;
    let bestI = 0;
    let bestJ = 0;
    for (let i2 = 0; i2 < tlen; i2++) {
      const ti = t[i2];
      const beg = i2 > w ? i2 - w : 0;
      const end = i2 + w < qlen ? i2 + w + 1 : qlen;
      for (let j2 = beg; j2 < end; j2++) {
        const cur = (i2 + 1) * W + j2 + 1;
        const up = i2 * W + j2 + 1;
        const left = (i2 + 1) * W + j2;
        const upLeft = i2 * W + j2;
        const upIn = j2 + 1 <= i2 + w;
        const leftIn = j2 >= i2 - w;
        let d = upIn ? H[up] - openGap : NEG_INF3;
        const dRun = upIn ? D[up] - extendGap : NEG_INF3;
        if (dRun > d) d = dRun;
        let ins = leftIn ? H[left] - openGap : NEG_INF3;
        const iRun = leftIn ? I[left] - extendGap : NEG_INF3;
        if (iRun > ins) ins = iRun;
        const m = upIn && leftIn ? H[upLeft] + matrix[ti][q[j2]] : NEG_INF3;
        let score2 = m;
        if (d > score2) score2 = d;
        if (ins > score2) score2 = ins;
        if (score2 === d && d > m && tHom[i2]) score2 -= miscall;
        if (score2 === ins && ins > m && ins >= d && qHom[j2]) score2 -= miscall;
        H[cur] = score2;
        D[cur] = d;
        I[cur] = ins;
        if (isLocal && score2 > best) {
          best = score2;
          bestI = i2;
          bestJ = j2;
        }
      }
    }
    const score = isLocal ? best : H[tlen * W + qlen];
    if (scoreOnly) return { score, refEnd: isLocal ? bestI + 1 : tlen, queryEnd: isLocal ? bestJ + 1 : qlen };
    if (isLocal && best <= 0) return null;
    const cigar = [];
    const push = (op, len) => cigarPush(cigar, op, len);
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
      queryEnd: isLocal ? bestJ + 1 : qlen
    };
  }

  // src/seed.ts
  function seed(reference, query, options) {
    const k = options?.k ?? 8;
    const maxSeeds = options?.maxSeeds ?? Infinity;
    const diagonalBand = options?.diagonalBand ?? Infinity;
    const ref = typeof reference === "string" ? encode(reference, nt5) : reference;
    const q = typeof query === "string" ? encode(query, nt5) : query;
    if (k <= 0 || ref.length < k || q.length < k) return [];
    const map = /* @__PURE__ */ new Map();
    for (let i = 0; i <= ref.length - k; i++) {
      let key = "";
      for (let d = 0; d < k; d++) key += String.fromCharCode(ref[i + d]);
      const list = map.get(key);
      if (list) list.push(i);
      else map.set(key, [i]);
    }
    const seeds = [];
    for (let j = 0; j <= q.length - k; j++) {
      let key = "";
      for (let d = 0; d < k; d++) key += String.fromCharCode(q[j + d]);
      const hits = map.get(key);
      if (!hits) continue;
      for (const refStart of hits) {
        if (diagonalBand !== Infinity && Math.abs(refStart - j) > diagonalBand) continue;
        if (seeds.length >= maxSeeds) return seeds;
        seeds.push({ refStart, queryStart: j, length: k });
      }
    }
    return seeds;
  }
  function alignSeeded(reference, query, options = {}) {
    const seeds = seed(reference, query, options);
    const minSeeds = options.minSeeds ?? 1;
    if (seeds.length < minSeeds) return null;
    const refLen = typeof reference === "string" ? reference.length : reference.length;
    const qLen = typeof query === "string" ? query.length : query.length;
    let minRef = Infinity;
    let maxRef = -Infinity;
    let minQ = Infinity;
    let maxQ = -Infinity;
    for (const s of seeds) {
      if (s.refStart < minRef) minRef = s.refStart;
      if (s.refStart > maxRef) maxRef = s.refStart;
      if (s.queryStart < minQ) minQ = s.queryStart;
      if (s.queryStart > maxQ) maxQ = s.queryStart;
    }
    const seedBand = Math.max(maxRef - minRef, maxQ - minQ) + 1;
    const band = options.band !== void 0 ? options.band : Math.max(seedBand, refLen, qLen);
    return alignWith(reference, query, { ...options, band });
  }

  // src/wasm.ts
  function createWasmBackend(options) {
    const _simd = options?.simd !== false;
    return {
      isWasm: false,
      align(reference, query, opts) {
        return alignWith(reference, query, opts);
      }
    };
  }
  function alignWasm(reference, query, options) {
    const backend = createWasmBackend(options);
    return backend.align(reference, query, options);
  }

  // src/worker.ts
  function createWorkerPool(options) {
    const size = options?.size ?? 4;
    const factory = options?.factory ?? defaultFactory;
    const workers = [];
    let nextId = 0;
    for (let i = 0; i < size; i++) {
      const w = factory();
      workers.push(w);
    }
    function submit(task) {
      const id = task.id ?? nextId++;
      const worker = workers[id % size];
      return new Promise((resolve) => {
        worker.onmessage = (ev) => {
          resolve(ev.data);
        };
        worker.postMessage({ ...task, id });
      });
    }
    function submitAll(tasks) {
      return Promise.all(tasks.map((t) => submit(t)));
    }
    function terminate() {
      for (const w of workers) w.terminate();
    }
    return {
      submit,
      submitAll,
      terminate,
      get size() {
        return size;
      }
    };
  }
  function defaultFactory() {
    const g = globalThis;
    if (typeof g.Worker !== "undefined") {
      const W = g.Worker;
      return new W("./worker.js");
    }
    const createRe = g.createRequire;
    const req = g.require ?? (createRe ? createRe("file:///index.js") : void 0);
    if (!req) throw new Error("worker_threads is not available in this environment");
    const { Worker: NodeWorker } = req("worker_threads");
    return new NodeWorker("./worker.js");
  }
  async function alignParallel(tasks, options) {
    const pool = createWorkerPool(options);
    try {
      return await pool.submitAll(tasks);
    } finally {
      pool.terminate();
    }
  }

  // src/index.ts
  function align(reference, query, optsOrLocal, matrix, gapsc, w, table) {
    if (optsOrLocal !== null && typeof optsOrLocal === "object") return alignWith(reference, query, optsOrLocal);
    return alignWith(reference, query, {
      mode: optsOrLocal === void 0 || optsOrLocal ? "local" : "global",
      matrix,
      gap: gapsc,
      band: w ?? void 0,
      table: table ?? void 0
    });
  }
  var gen_score_matrix = genScoreMatrix;
  function bsg_enc_seq(seq, table = nt5) {
    return Array.from(encode(seq, table));
  }
  function gen_query_profile(seq, matrix, table) {
    const s = typeof seq === "string" ? bsg_enc_seq(seq, typeof table === "object" && table || nt5) : seq;
    let m;
    if (matrix.length >= 2 && typeof matrix[0] === "number" && typeof matrix[1] === "number") {
      if (table == null) return null;
      const n = typeof table === "number" ? table : table[table.length - 1] + 1;
      m = genScoreMatrix(n, matrix[0], matrix[1]);
    } else {
      m = matrix;
    }
    return m.map((row) => Array.from(s, (c) => row[c]));
  }
  return __toCommonJS(src_exports);
})();
