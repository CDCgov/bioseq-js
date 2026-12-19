/** A 256-entry lookup table mapping character codes to small integer symbol codes. */
type AlphabetTable = ArrayLike<number>;
/**
 * Allocate an integer typed array of the requested bit size, optionally filled.
 * Kept for backwards compatibility with bioseq <= 0.1.
 */
declare function makeIntArray(length: number, bitSize: number, fill?: number): Int8Array | Int16Array | Int32Array;
/**
 * Build an encoding table for an alphabet. The n-th character of `str` (in
 * either case) is encoded as n; every other character is encoded as `defaultVal`.
 */
declare function makeAlphabetMap(str: string, defaultVal: number): Int8Array;
/** Nucleotides: A=0 C=1 G=2 T=3, anything else 4 (scores 0 with `[match, mismatch]`). */
declare const nt5: Int8Array<ArrayBufferLike>;
/** IUPAC nucleic-acid codes, anything else 16. */
declare const nac: Int8Array<ArrayBufferLike>;
/** Amino acids (legacy ordering), anything else 32. */
declare const aac: Int8Array<ArrayBufferLike>;
/** Amino acids in NCBI matrix order (use with `BLOSUM62`); unknown characters map to X. */
declare const aa24: Int8Array<ArrayBufferLike>;
/** Encode a sequence string to symbol codes using `table`. */
declare function encode(seq: string, table?: AlphabetTable): Uint8Array;
/** Number of distinct symbol codes a table can produce (max code + 1). */
declare function alphabetSize(table: AlphabetTable): number;
/** Reverse-complement a DNA/RNA sequence (IUPAC aware, case preserving). Unknown characters are kept as-is. */
declare function reverseComplement(seq: string): string;

/**
 * - `local`: Smith-Waterman. Best-scoring substrings of both sequences; unaligned query ends are soft-clipped.
 * - `global`: Needleman-Wunsch. Both sequences aligned end to end.
 * - `semiglobal`: the whole query is aligned to its best-matching region of the reference
 *   (free end gaps on the reference only). Typical for mapping a read, gene or primer onto a genome.
 * - `splice`: like `local`, but canonical GT-AG intron boundaries in the reference are
 *   treated as special low-cost gaps, for aligning transcripts/reads across splice sites.
 */
type AlignMode = "local" | "global" | "semiglobal" | "splice";
/** A square substitution matrix indexed by symbol code. */
type ScoreMatrix = readonly (readonly number[])[];
interface AlignOptions {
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
interface AlignmentScore {
    score: number;
    refEnd: number;
    queryEnd: number;
}
interface Alignment extends AlignmentScore {
    /** Start of the alignment on the reference (alias of `refStart`, kept for compatibility). */
    position: number;
    /** Packed BAM-style CIGAR; see `cigar2str`. */
    CIGAR: number[];
    refStart: number;
    queryStart: number;
    /** Strand the query was aligned on; `"+"` by default, `"-"` for reverse complement. */
    strand?: "+" | "-";
}
type Seq$5 = string | ArrayLike<number>;
/**
 * Build a square match/mismatch matrix. The last symbol code (the table's
 * ambiguous/unknown symbol, e.g. `N` in `nac`) scores 0 against everything,
 * including itself, so ambiguity codes are neutral rather than mismatches.
 */
declare function genScoreMatrix(n: number, match: number, mismatch: number): number[][];
/**
 * Identity (exact-match) scoring: a match scores `match` (default 1) and any
 * mismatch scores `mismatch` (default 0), so only symbol identity counts and
 * substitutions are free. Useful for diagonal/exact-match alignment and for
 * comparing encoded streams without hand-building a matrix.
 */
declare function genIdentityMatrix(match?: number, mismatch?: number): (n: number) => number[][];
/**
 * Pairwise alignment with affine gap penalties.
 *
 * Returns `null` for a local alignment when no positive-scoring alignment exists.
 */
declare function alignWith(reference: Seq$5, query: Seq$5, options: AlignOptions & {
    scoreOnly: true;
}): AlignmentScore | null;
declare function alignWith(reference: Seq$5, query: Seq$5, options?: AlignOptions): Alignment | null;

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
declare function createAlphabet(str: string, defaultVal?: number): AlphabetTable;
/**
 * Return the number of distinct symbol codes a table can produce.
 *
 * Equivalent to `alphabetSize` but exported for convenience alongside
 * `createAlphabet`.
 */
declare function alphabetSizeOf(table: AlphabetTable): number;

/** A sequence as given: a string, or already-encoded symbol codes. */
type Seq$4 = string | ArrayLike<number>;
/**
 * A reusable aligner for one fixed sequence.
 *
 * The fixed sequence is encoded and validated once at construction, and the
 * per-call option resolution (encoding, matrix, band, symbol codes) is done
 * once as well, so each subsequent alignment skips that work. Everything else
 * (query profile, DP, traceback) matches a single `alignWith` call exactly.
 */
interface Aligner {
    /** Align one query against the fixed sequence. */
    align(query: Seq$4, options?: AlignOptions): Alignment | null;
    /** Align one query, score-only, against the fixed sequence. */
    align(query: Seq$4, options: AlignOptions & {
        scoreOnly: true;
    }): AlignmentScore | null;
    /** Align many queries against the fixed sequence, in order. */
    alignMany(queries: readonly Seq$4[], options?: AlignOptions): Array<Alignment | null>;
    /** The fixed sequence's length in encoded symbols. */
    readonly length: number;
}
/** Options accepted by {@link createAligner}. */
interface AlignerOptions extends AlignOptions {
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
declare function createAligner(fixed: Seq$4, options?: AlignerOptions): Aligner;
/**
 * Align many queries against one reference in a single call.
 *
 * Equivalent to `createAligner(reference, options).alignMany(queries)` but
 * without keeping the aligner around. Option resolution happens once and is
 * reused for every query.
 */
declare function alignMany(reference: Seq$4, queries: readonly Seq$4[], options?: AlignOptions): Array<Alignment | null>;

/** bealign-specific options, merged into the shared options object. */
interface BeAlignOptions extends AlignOptions {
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
declare const bealignVariants: {
    pairwise: {
        readonly output: "pairwise";
    };
    refmap: {
        readonly output: "refmap";
    };
};
/** Resolve the `output` mode of bealign options, defaulting to `"pairwise"`. */
declare function bealignOutput(options: BeAlignOptions): "pairwise" | "refmap";
/**
 * Align `query` to `reference` with bealign's algorithm: affine gaps plus a
 * homopolymer (miscall) penalty, local by default.
 *
 * Returns the same shape as `align`, or `null` for a local alignment with no
 * positive-scoring alignment.
 */
declare function bealign(reference: string | ArrayLike<number>, query: string | ArrayLike<number>, options?: BeAlignOptions): Alignment | null;
declare function bealign(reference: string | ArrayLike<number>, query: string | ArrayLike<number>, options: BeAlignOptions & {
    scoreOnly: true;
}): {
    score: number;
    refEnd: number;
    queryEnd: number;
} | null;

/**
 * CIGAR operations, BAM-style: each element is `(length << 4) | op`.
 * Only M, I, D and S are produced by `align`.
 */
declare const CIGAR_OPS = "MIDNSHP=XB";
/** Minimal shape needed by the helpers below (an `Alignment` satisfies it). */
interface CigarAlignment {
    position: number;
    CIGAR: readonly number[];
}
/** Convert a packed CIGAR array to its string form, e.g. `"3S5M2I4M"`. */
declare function cigar2str(cigar: readonly number[]): string;
/** Parse a CIGAR string (e.g. `"5M2I4M"`) into the packed numeric form. */
declare function str2cigar(str: string): number[];
/**
 * Render an alignment as two gapped strings `[reference, query]`.
 *
 * With `fixed` set, insertions relative to the reference are dropped so the
 * output stays in reference coordinates (useful when aligning many queries
 * to one reference). Soft-clipped query bases are never shown.
 */
declare function cigar2gaps(reference: string, query: string, start: number, cigar: readonly number[], fixed?: boolean): [string, string];
interface AlignmentStats {
    /** Aligned columns where the residues are identical (case-insensitive). */
    matches: number;
    /** Aligned columns where the residues differ. */
    mismatches: number;
    /** Query residues inserted relative to the reference. */
    insertions: number;
    /** Reference residues deleted from the query. */
    deletions: number;
    /** Number of distinct gap runs (I or D operations). */
    gapOpens: number;
    /** Alignment columns, excluding soft clips. */
    length: number;
    /** matches / length (0 for an empty alignment). */
    identity: number;
    /** Extended CIGAR using `=`/`X` instead of `M`, e.g. `"4=1X3=2I"`. */
    extendedCigar: string;
}
/** Compute identity, mismatch and gap statistics plus an `=`/`X` CIGAR for an alignment. */
declare function alignmentStats(reference: string, query: string, aln: CigarAlignment): AlignmentStats;

declare const BLOSUM62: readonly (readonly number[])[];
declare const BLOSUM80: readonly (readonly number[])[];
declare const BLOSUM45: readonly (readonly number[])[];
declare const PAM250: readonly (readonly number[])[];
/** Lookup of every shipped substitution matrix by name. */
declare const matrices: Record<string, readonly (readonly number[])[]>;

/** A sequence as given: a string, or already-encoded symbol codes. */
type Seq$3 = string | ArrayLike<number>;
/** One exact k-mer match between query and reference. */
interface Seed {
    /** 0-based start position in the reference. */
    refStart: number;
    /** 0-based start position in the query. */
    queryStart: number;
    /** Length of the matched k-mer. */
    length: number;
}
/** Options for the seeding pre-pass. */
interface SeedOptions {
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
declare function seed(reference: Seq$3, query: Seq$3, options?: SeedOptions): Seed[];
/**
 * Align `query` against `reference` using k-mer seeding to narrow the search.
 *
 * The seeds are used to restrict the band around the diagonal; the actual
 * alignment is still a full DP pass, but the band is much tighter when seeds
 * are dense. Returns `null` when fewer than `minSeeds` seeds are found.
 */
declare function alignSeeded(reference: Seq$3, query: Seq$3, options?: AlignOptions & SeedOptions & {
    scoreOnly?: false;
}): Alignment | null;
declare function alignSeeded(reference: Seq$3, query: Seq$3, options: AlignOptions & SeedOptions & {
    scoreOnly: true;
}): AlignmentScore | null;

/** A sequence as given: a string, or already-encoded symbol codes. */
type Seq$2 = string | ArrayLike<number>;
/**
 * A WASM backend that can run the DP kernel.
 *
 * The stub implementation falls back to the pure-JS kernel. A real WASM
 * backend would load a `.wasm` module and call into it; this stub exists so
 * the API surface is stable and the rest of the codebase can depend on it
 * without pulling in a WASM runtime.
 */
interface WasmBackend {
    /** Align one query against a reference using the WASM kernel. */
    align(reference: Seq$2, query: Seq$2, options?: AlignOptions): Alignment | null;
    /** Align one query, score-only, using the WASM kernel. */
    align(reference: Seq$2, query: Seq$2, options: AlignOptions & {
        scoreOnly: true;
    }): AlignmentScore | null;
    /** Whether the backend is actually WASM-backed (false for the stub). */
    readonly isWasm: boolean;
}
/** Options for {@link createWasmBackend}. */
interface WasmBackendOptions {
    /**
     * URL or path to the WASM module. When omitted, the stub is used.
     * A real implementation would fetch and instantiate this.
     */
    url?: string;
    /** Whether to prefer SIMD. Default true. */
    simd?: boolean;
}
/**
 * Create a WASM backend for the DP kernel.
 *
 * The stub always falls back to the pure-JS kernel. A real implementation
 * would load the WASM module and call into it.
 */
declare function createWasmBackend(options?: WasmBackendOptions): WasmBackend;
/**
 * Align using the WASM kernel when available, falling back to JS.
 *
 * Convenience wrapper around `createWasmBackend`.
 */
declare function alignWasm(reference: Seq$2, query: Seq$2, options?: AlignOptions & WasmBackendOptions): Alignment | AlignmentScore | null;

/** A sequence as given: a string, or already-encoded symbol codes. */
type Seq$1 = string | ArrayLike<number>;
/** One alignment task sent to a worker. */
interface WorkerTask {
    id: number;
    reference: Seq$1;
    query: Seq$1;
    options?: AlignOptions;
}
/** One alignment result returned from a worker. */
interface WorkerResult {
    id: number;
    result: Alignment | AlignmentScore | null;
}
/**
 * A pool of Web Workers that can run alignments in parallel.
 *
 * Each worker is a separate thread; the pool distributes tasks across them
 * and collects results. The pool is created from a worker factory function
 * so the caller controls how workers are spawned (useful for bundlers,
 * SSR, and testing).
 */
interface WorkerPool {
    /** Submit a task and get back a promise for its result. */
    submit(task: WorkerTask): Promise<WorkerResult>;
    /** Submit many tasks and get back promises for all results. */
    submitAll(tasks: readonly WorkerTask[]): Promise<WorkerResult[]>;
    /** Shut down all workers and free resources. */
    terminate(): void;
    /** Number of workers in the pool. */
    readonly size: number;
}
/** Options for {@link createWorkerPool}. */
interface WorkerPoolOptions {
    /** Number of workers. Default 4. */
    size?: number;
    /**
     * Factory that returns a worker-like object with `postMessage` and
     * `onmessage`. The default factory uses `new Worker(...)` in a browser
     * or `new WebWorkerWorker(...)` in Node with `worker_threads`.
     */
    factory?: () => WorkerLike;
}
/** A minimal worker-like interface. */
interface WorkerLike {
    postMessage(msg: unknown): void;
    onmessage: ((ev: {
        data: WorkerResult;
    }) => void) | null;
    terminate(): void;
}
/**
 * Create a pool of Web Workers for parallel alignments.
 *
 * ```js
 * const pool = createWorkerPool({ size: 4 });
 * const results = await pool.submitAll(tasks);
 * pool.terminate();
 * ```
 */
declare function createWorkerPool(options?: WorkerPoolOptions): WorkerPool;
/**
 * Run a batch of alignments in parallel using a worker pool.
 *
 * Convenience wrapper around `createWorkerPool` + `submitAll`.
 */
declare function alignParallel(tasks: readonly WorkerTask[], options?: WorkerPoolOptions): Promise<WorkerResult[]>;

type Seq = string | ArrayLike<number>;
/**
 * Align `query` against `reference`.
 *
 * Preferred form: `align(reference, query, { mode, matrix, gap, band, table, scoreOnly })`.
 *
 * The positional form `align(reference, query, is_local, matrix, gapsc, w, table)` from
 * bioseq 0.1 is still supported.
 *
 * Returns `null` for a local alignment when nothing scores above zero.
 */
declare function align(reference: Seq, query: Seq, options: AlignOptions & {
    scoreOnly: true;
}): AlignmentScore | null;
declare function align(reference: Seq, query: Seq, options?: AlignOptions): Alignment | null;
declare function align(reference: Seq, query: Seq, is_local?: boolean, matrix?: readonly [number, number] | ScoreMatrix, gapsc?: readonly [number, number] | number, w?: number | null, table?: AlphabetTable | null): Alignment | null;
/** @deprecated Use `genScoreMatrix`. */
declare const gen_score_matrix: typeof genScoreMatrix;
/** @deprecated Use `encode`, which returns a Uint8Array. */
declare function bsg_enc_seq(seq: string, table?: AlphabetTable): number[];
/**
 * @deprecated Internal preprocessing step; `align` builds its own profile.
 * Returns `profile[symbol][j]` = score of `symbol` against query position j.
 */
declare function gen_query_profile(seq: Seq, matrix: readonly [number, number] | ScoreMatrix, table?: AlphabetTable | number | null): number[][] | null;

export { BLOSUM45, BLOSUM62, BLOSUM80, CIGAR_OPS, PAM250, aa24, aac, align, alignMany, alignParallel, alignSeeded, alignWasm, alignWith, alignmentStats, alphabetSize, alphabetSizeOf, bealign, bealignOutput, bealignVariants, bsg_enc_seq, cigar2gaps, cigar2str, createAligner, createAlphabet, createWasmBackend, createWorkerPool, encode, genIdentityMatrix, genScoreMatrix, gen_query_profile, gen_score_matrix, makeAlphabetMap, makeIntArray, matrices, nac, nt5, reverseComplement, seed, str2cigar };
export type { AlignMode, AlignOptions, Aligner, AlignerOptions, Alignment, AlignmentScore, AlignmentStats, AlphabetTable, BeAlignOptions, ScoreMatrix, Seed, SeedOptions, WasmBackend, WasmBackendOptions, WorkerLike, WorkerPool, WorkerPoolOptions, WorkerResult, WorkerTask };
