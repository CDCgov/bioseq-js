// Traceback storage abstraction. `align` packs one byte per in-band cell with
// a bit-encoding; `bealign` keeps three full matrices. This tiny store lets
// each algorithm pick either layout while sharing one traceback walker.

/**
 * A traceback store: one byte per cell, indexed by (row, col) within the
 * band. `set` records the direction bits for a cell; `get` reads them back.
 */
export interface TracebackStore {
  /** Record direction bits for cell (i, j). */
  set(i: number, j: number, bits: number): void;
  /** Read the direction bits for cell (i, j). */
  get(i: number, j: number): number;
}

/**
 * A packed-byte store: one Uint8Array of `tlen * bw` bytes, indexed by
 * `i * bw + (j - bandStart)`. This is the layout `align` uses today.
 */
export function packedStore(tlen: number, bw: number, bandStart: (i: number) => number): TracebackStore {
  const z = new Uint8Array(tlen * bw);
  return {
    set(i, j, bits) {
      z[i * bw + (j - bandStart(i))] = bits;
    },
    get(i, j) {
      return z[i * bw + (j - bandStart(i))];
    },
  };
}

/**
 * A full-matrix store: three Int32Arrays (H, E, F) of shape (tlen+1) x (qlen+1).
 * This is the layout `bealign` uses today.
 */
export function matrixStore(
  tlen: number,
  qlen: number,
): TracebackStore & { H: Int32Array; E: Int32Array; F: Int32Array } {
  const W = qlen + 1;
  const H = new Int32Array((tlen + 1) * W);
  const E = new Int32Array((tlen + 1) * W);
  const F = new Int32Array((tlen + 1) * W);
  return {
    H,
    E,
    F,
    set() {},
    get() {
      return 0;
    },
  };
}
