# AGENTS.md

Guidance for agents (and humans) working in this repository.

## What this is

`bioseq-js` is a fast, lightweight pairwise sequence aligner: local
(Smith-Waterman), global (Needleman-Wunsch), semi-global and splice modes, with
affine gap penalties, for DNA, RNA and protein. It runs in Node and the browser
and ships TypeScript types. The built `dist/` directory is committed because the
GitHub Pages demo loads `dist/bioseq.js`.

## Layout

- `src/` — the library.
  - `align.ts` — the main `align`/`alignWith` DP (local/global/semiglobal/splice),
    banding, XDrop/ZDrop, strand, linear-traceback selection.
  - `bealign.ts` — the bealign algorithm (affine gaps + homopolymer miscall penalty).
  - `linear.ts` — bounded-memory (Hirschberg) affine traceback.
  - `normalize.ts` — shared option normalization/validation for the aligners.
  - `alphabet.ts` / `alphabet-user.ts` — encoding tables; `createAlphabet`.
  - `matrices.ts` — BLOSUM/PAM substitution matrices.
  - `cigar.ts` — packed CIGAR helpers (`cigar2str`, `str2cigar`, `cigar2gaps`,
    `alignmentStats`, `cigarBuilder`).
  - `batch.ts` — `createAligner`/`alignMany` (fixed-side batch alignment).
  - `seed.ts` — k-mer seeding (`seed`, `alignSeeded`).
  - `worker.ts` — Web Worker pool (`createWorkerPool`, `alignParallel`).
  - `wasm.ts` — WASM kernel stub (`createWasmBackend`, `alignWasm`).
  - `contract.ts` — the internal algorithm registry.
  - `index.ts` — the public export surface.
- `test/` — vitest tests, including a fast-check property suite and a naive
  Gotoh oracle (`test/reference.ts`) used to verify scores.
- `bench/` — `npm run bench` benchmarks.
- `scripts/gen-matrices.mjs` — regenerates `src/matrices.ts`.
- `dist/` — committed build output. Rebuild after changing `src/`.

## Commands

```bash
npm install
npm test          # vitest
npm run lint      # biome check
npm run format    # biome check --write
npm run typecheck # tsc --noEmit (src and test)
npm run build     # tsup -> dist/
npm run bench
```

## Conventions

- One commit per logical change; the issue sweep used one commit per issue.
- CIGAR ops are packed as `(len << 4) | op` with `M=0, I=1, D=2, S=4`.
- nt5 codes are `A=0, C=1, G=2, T=3`, unknown `=4`; `nac` unknown is `16`.
- The aligners reuse module-level scratch buffers; zero them each pass when a
  previous call may have left stale cells (see `bealign.ts`).
- After changing `src/`, run `npm run build` and commit `dist/` — CI verifies
  the committed `dist/` matches a fresh build.
- Keep the public API in `src/index.ts` in sync with any new module.

## Testing

- Scores are checked against the naive oracle in `test/reference.ts`; CIGARs are
  checked by rescoring (`test/helpers.ts`).
- Property tests live in `test/align.property.test.ts`.
- Coverage thresholds are enforced in `vitest.config.ts`.