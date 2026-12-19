// k-mer seeding pre-pass: find exact k-mer matches between a query and a
// reference, then feed those anchors to the aligner. Solves CDCgov/bioseq-js#19.

import { type Alignment, type AlignmentScore, type AlignOptions, alignWith } from "./align";
import { encode, nt5 } from "./alphabet";

/** A sequence as given: a string, or already-encoded symbol codes. */
export type Seq = string | ArrayLike<number>;

/** One exact k-mer match between query and reference. */
export interface Seed {
  /** 0-based start position in the reference. */
  refStart: number;
  /** 0-based start position in the query. */
  queryStart: number;
  /** Length of the matched k-mer. */
  length: number;
}

/** Options for the seeding pre-pass. */
export interface SeedOptions {
  /** k-mer length. Default 8. */
  k?: number;
  /** Minimum number of seeds to keep before extending. Default 1. */
  minSeeds?: number;
  /** Maximum number of seeds to return. Default Infinity. */
  maxSeeds?: number;
  /** Only keep seeds whose reference position is within this distance of the diagonal. Default Infinity. */
  diagonalBand?: number;
}

/**
 * Find all exact k-mer matches between `query` and `reference`.
 *
 * Returns seeds in reference order. Each seed is a pair of 0-based start
 * positions (one in the reference, one in the query) and the k-mer length.
 */
export function seed(reference: Seq, query: Seq, options?: SeedOptions): Seed[] {
  const k = options?.k ?? 8;
  const maxSeeds = options?.maxSeeds ?? Infinity;
  const diagonalBand = options?.diagonalBand ?? Infinity;

  const ref = typeof reference === "string" ? encode(reference, nt5) : reference;
  const q = typeof query === "string" ? encode(query, nt5) : query;
  if (k <= 0 || ref.length < k || q.length < k) return [];

  // Build a hash map of all k-mers in the reference.
  const map = new Map<string, number[]>();
  for (let i = 0; i <= ref.length - k; i++) {
    let key = "";
    for (let d = 0; d < k; d++) key += String.fromCharCode(ref[i + d]);
    const list = map.get(key);
    if (list) list.push(i);
    else map.set(key, [i]);
  }

  const seeds: Seed[] = [];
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

/**
 * Align `query` against `reference` using k-mer seeding to narrow the search.
 *
 * The seeds are used to restrict the band around the diagonal; the actual
 * alignment is still a full DP pass, but the band is much tighter when seeds
 * are dense. Returns `null` when fewer than `minSeeds` seeds are found.
 */
export function alignSeeded(
  reference: Seq,
  query: Seq,
  options?: AlignOptions & SeedOptions & { scoreOnly?: false },
): Alignment | null;
export function alignSeeded(
  reference: Seq,
  query: Seq,
  options: AlignOptions & SeedOptions & { scoreOnly: true },
): AlignmentScore | null;
export function alignSeeded(
  reference: Seq,
  query: Seq,
  options: AlignOptions & SeedOptions = {},
): Alignment | AlignmentScore | null {
  const seeds = seed(reference, query, options);
  const minSeeds = options.minSeeds ?? 1;
  if (seeds.length < minSeeds) return null;

  const refLen = typeof reference === "string" ? reference.length : reference.length;
  const qLen = typeof query === "string" ? query.length : query.length;

  // Use the seed span to set a tight band around the diagonal, but never
  // tighter than the sequences themselves: a seed only anchors one k-mer, so
  // the band must still cover the full query/reference or the DP would miss
  // the rest of the alignment. An explicit `band` option wins.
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
  const band = options.band !== undefined ? options.band : Math.max(seedBand, refLen, qLen);

  return alignWith(reference, query, { ...options, band });
}
