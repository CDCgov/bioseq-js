// User-defined alphabets: createAlphabet builds a custom encoding table.
// Solves CDCgov/bioseq-js#9.

import { type AlphabetTable, alphabetSize, makeAlphabetMap } from "./alphabet";

/**
 * Build a custom alphabet table from a string of symbols.
 *
 * The n-th character of `str` (in either case) is encoded as n; every other
 * character is encoded as `defaultVal` (default 0). The returned table is a
 * 256-entry lookup suitable for the `table` option of `align`.
 *
 * ```js
 * const custom = createAlphabet("ACDEFGHIKLMNPQRSTVWY", 0);
 * align(ref, query, { table: custom });
 * ```
 */
export function createAlphabet(str: string, defaultVal = 0): AlphabetTable {
  return makeAlphabetMap(str, defaultVal);
}

/**
 * Return the number of distinct symbol codes a table can produce.
 *
 * Equivalent to `alphabetSize` but exported for convenience alongside
 * `createAlphabet`.
 */
export function alphabetSizeOf(table: AlphabetTable): number {
  return alphabetSize(table);
}
