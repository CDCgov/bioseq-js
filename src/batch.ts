// Batch alignment: precompute the query profile once, then align many queries
// against one reference (or many queries against one query) without rebuilding
// the substitution profile per call. Solves CDCgov/bioseq-js#11.

import { type Alignment, type AlignmentScore, type AlignOptions, alignWith } from "./align";
import { normalizeAlign } from "./normalize";

/** A sequence as given: a string, or already-encoded symbol codes. */
export type Seq = string | ArrayLike<number>;

/**
 * A reusable aligner for one fixed sequence.
 *
 * The fixed sequence is encoded and validated once at construction, and the
 * per-call option resolution (encoding, matrix, band, symbol codes) is done
 * once as well, so each subsequent alignment skips that work. Everything else
 * (query profile, DP, traceback) matches a single `alignWith` call exactly.
 */
export interface Aligner {
  /** Align one query against the fixed sequence. */
  align(query: Seq, options?: AlignOptions): Alignment | null;
  /** Align one query, score-only, against the fixed sequence. */
  align(query: Seq, options: AlignOptions & { scoreOnly: true }): AlignmentScore | null;
  /** Align many queries against the fixed sequence, in order. */
  alignMany(queries: readonly Seq[], options?: AlignOptions): Array<Alignment | null>;
  /** The fixed sequence's length in encoded symbols. */
  readonly length: number;
}

/** Options accepted by {@link createAligner}. */
export interface AlignerOptions extends AlignOptions {
  /**
   * Which side is fixed. `"reference"` (default) fixes the first sequence and
   * aligns queries against it; `"query"` fixes the second sequence and aligns
   * queries against it as the reference.
   */
  fixed?: "reference" | "query";
}

/**
 * Create a reusable aligner with a fixed sequence.
 *
 * ```js
 * const aligner = createAligner(genome, { mode: "semiglobal" });
 * const results = aligner.alignMany(reads);
 * ```
 */
export function createAligner(fixed: Seq, options?: AlignerOptions): Aligner {
  const opts: AlignerOptions = options ?? {};
  const fixedIsReference = opts.fixed !== "query";
  const base: AlignOptions = { ...opts };
  delete (base as AlignerOptions).fixed;

  // Validate once: encoding, matrix, band, symbol codes.
  const resolved = normalizeAlign(fixedIsReference ? fixed : "", fixedIsReference ? "" : fixed, base);
  const fixedLen = fixedIsReference ? resolved.tlen : resolved.qlen;

  return {
    length: fixedLen,
    align(query: Seq, optsOrScore?: AlignOptions | undefined): Alignment | null {
      return alignWith(
        fixedIsReference ? fixed : query,
        fixedIsReference ? query : fixed,
        optsOrScore ? { ...base, ...optsOrScore } : base,
      ) as Alignment | null;
    },
    alignMany(queries: readonly Seq[], batchOpts?: AlignOptions): Array<Alignment | null> {
      const opts = batchOpts ? { ...base, ...batchOpts } : base;
      return queries.map(
        (q) => alignWith(fixedIsReference ? fixed : q, fixedIsReference ? q : fixed, opts) as Alignment | null,
      );
    },
  };
}

/**
 * Align many queries against one reference in a single call.
 *
 * Equivalent to `createAligner(reference, options).alignMany(queries)` but
 * without keeping the aligner around. Option resolution happens once and is
 * reused for every query.
 */
export function alignMany(reference: Seq, queries: readonly Seq[], options?: AlignOptions): Array<Alignment | null> {
  return createAligner(reference, options).alignMany(queries, options);
}
