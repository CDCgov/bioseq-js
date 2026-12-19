// The minimal contract every pairwise-alignment algorithm in this package
// satisfies, so new algorithms or `mode` values can plug in without
// hand-editing dispatch. Internal: not part of the public API.

import type { Alignment, AlignmentScore } from "./align";
import type { AlignOptions } from "./align";

/**
 * The shape every aligner function must have: given a reference, a query and
 * options, return the alignment, or only the score/coordinates when
 * `scoreOnly` is set, or `null` for a local alignment with no positive score.
 */
export type PairwiseAlgorithm<O extends AlignOptions = AlignOptions> = {
  (reference: string | ArrayLike<number>, query: string | ArrayLike<number>, options?: O): Alignment | null;
  (
    reference: string | ArrayLike<number>,
    query: string | ArrayLike<number>,
    options: O & { scoreOnly: true },
  ): AlignmentScore | null;
};

/**
 * Metadata describing an algorithm: its name, the modes it supports, and a
 * one-line description. Used by dispatch and documentation.
 */
export interface AlgorithmInfo {
  name: string;
  modes: readonly string[];
  description: string;
}

/** Registry of the algorithms shipped with the package, keyed by name. */
export const ALGORITHMS: Record<string, AlgorithmInfo> = {
  align: {
    name: "align",
    modes: ["local", "global", "semiglobal"],
    description: "Affine-gap dynamic programming (Smith-Waterman / Needleman-Wunsch).",
  },
  bealign: {
    name: "bealign",
    modes: ["local", "global"],
    description: "bealign: affine gaps plus a homopolymer (miscall) penalty.",
  },
};