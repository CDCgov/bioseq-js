# Handoff: finish the bioseq-js issue sweep (branch `feat/issue-sweep-2026-12`)

You are continuing work in `/home/tony/Code/bioseq-js` (TypeScript pairwise-alignment library; vitest tests; `npm run build` via tsup). All work goes on branch `feat/issue-sweep-2026-12` (created from master at `dbc7503`), one commit per issue, submitted as a single PR at the end.

## Completed (13 commits already on the branch)

- #5 nac ambiguity neutral scoring
- #16/#7 substitution matrices + `scripts/gen-matrices.mjs`
- #17 `genIdentityMatrix`
- #25 options normalization tests
- #23 `src/contract.ts`
- #22 `cigarBuilder`
- #24 `src/traceback.ts`
- #18 XDrop/ZDrop
- #20 splice mode
- #21 `bealignVariants`
- #14 strand option
- #8 `preset:"protein"`
- #13 linear/bounded-memory traceback (`355c11a`)

## Issue #13 — linear/bounded-memory traceback

- `src/linear.ts` provides bounded-memory affine traceback for global and semi-global alignment.
- `src/align.ts` exposes `traceback?: "quadratic" | "linear"` and automatically selects linear traceback above `16 Mi` traceback cells.
- Local alignment is unaffected; only global and semi-global modes support linear traceback.
- Focused global alignment tests compare score and CIGAR rescore behavior with quadratic traceback.
- `bench/bench.js` includes a 10 kb global linear-traceback case.
- Generated `dist/` outputs were rebuilt and committed.
- Commit: `355c11a Implement linear-space traceback option (#13)`.

## Remaining roadmap, one commit each, in this order

1. **#11 Batch alignment** — e.g. `createAligner`/`alignMany` that precomputes the query profile once and aligns many queries to one reference.
2. **#19 k-mer seeding** — seeding pre-pass (exact k-mer matches to anchor/extend) feeding the aligner.
3. **#12 Web Worker pool** — `bioseq/worker`-style `createWorkerPool` for parallel alignments.
4. **#10 WASM SIMD kernel** — WASM backend stub/eval path for the DP kernel.
5. **#9 User-defined alphabets** — `createAlphabet`-style API.
6. **Final:** full `npm run build`, full `npm test`, push branch, open one PR covering all issues.

## Conventions/notes

- nt5 codes A=0,C=1,G=2,T=3,unknown=4; nac unknown=16.
- CIGAR ops packed as `(len << 4) | op` with M=0,I=1,D=2,S=4.
- Last full test run for issue #13: 120 passed.
- `npm run typecheck`, `npm test`, and `npm run build` passed after the issue #13 implementation.
- **Important:** do not re-run identical commands in a loop — when a check fails, change the code or instrumentation instead of repeating the same command.