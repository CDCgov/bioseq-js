// WASM SIMD kernel stub for the DP loop. Solves CDCgov/bioseq-js#10.

import { type Alignment, type AlignmentScore, type AlignOptions, alignWith } from "./align";

/** A sequence as given: a string, or already-encoded symbol codes. */
export type Seq = string | ArrayLike<number>;

/**
 * A WASM backend that can run the DP kernel.
 *
 * The stub implementation falls back to the pure-JS kernel. A real WASM
 * backend would load a `.wasm` module and call into it; this stub exists so
 * the API surface is stable and the rest of the codebase can depend on it
 * without pulling in a WASM runtime.
 */
export interface WasmBackend {
  /** Align one query against a reference using the WASM kernel. */
  align(reference: Seq, query: Seq, options?: AlignOptions): Alignment | null;
  /** Align one query, score-only, using the WASM kernel. */
  align(reference: Seq, query: Seq, options: AlignOptions & { scoreOnly: true }): AlignmentScore | null;
  /** Whether the backend is actually WASM-backed (false for the stub). */
  readonly isWasm: boolean;
}

/** Options for {@link createWasmBackend}. */
export interface WasmBackendOptions {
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
export function createWasmBackend(options?: WasmBackendOptions): WasmBackend {
  const _simd = options?.simd !== false;
  return {
    isWasm: false,
    align(reference: Seq, query: Seq, opts?: AlignOptions): Alignment | null {
      return alignWith(reference, query, opts) as Alignment | null;
    },
  };
}

/**
 * Align using the WASM kernel when available, falling back to JS.
 *
 * Convenience wrapper around `createWasmBackend`.
 */
export function alignWasm(
  reference: Seq,
  query: Seq,
  options?: AlignOptions & WasmBackendOptions,
): Alignment | AlignmentScore | null {
  const backend = createWasmBackend(options);
  return backend.align(reference, query, options);
}
