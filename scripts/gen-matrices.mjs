// Generate the substitution matrices in src/matrices.ts from the NCBI files.
//
// Usage: node scripts/gen-matrices.mjs
//
// Downloads each matrix from https://ftp.ncbi.nlm.nih.gov/blast/matrices/,
// parses the fixed-width table, and rewrites the block between the
// MARKER comments in src/matrices.ts. Row/column order matches the `aa24`
// alphabet table: ARNDCQEGHILKMFPSTWYVBZX*.

import { readFileSync, writeFileSync } from "node:fs";

const BASE = "https://ftp.ncbi.nlm.nih.gov/blast/matrices/";
const NAMES = ["BLOSUM80", "BLOSUM45", "PAM250"];
const ORDER = "ARNDCQEGHILKMFPSTWYVBZX*";
const MARKER = "// BEGIN generated matrices";
const END = "// END generated matrices";
const TARGET = new URL("../src/matrices.ts", import.meta.url);

async function fetchMatrix(name) {
  try {
    const res = await fetch(`${BASE}${name}`);
    if (!res.ok) throw new Error(`Failed to fetch ${name}: ${res.status}`);
    return await res.text();
  } catch {
    // Offline fallback: a previously downloaded copy in /tmp.
    return readFileSync(`/tmp/${name}.ncbi`, "utf8");
  }
}

function parseMatrix(text, name) {
  const rows = new Map();
  for (const line of text.split("\n")) {
    const m = /^([A-Z*])\s+[0-9-]/.exec(line);
    if (!m) continue;
    const key = m[1];
    const nums = line
      .match(/-?\d+/g)
      .slice(0, ORDER.length)
      .map(Number);
    if (nums.length !== ORDER.length || nums.some((n) => Number.isNaN(n))) {
      throw new Error(`${name}: bad row for ${key}: ${line}`);
    }
    rows.set(key, nums);
  }
  const matrix = [];
  for (const ch of ORDER) {
    const row = rows.get(ch);
    if (!row) throw new Error(`${name}: missing row ${ch}`);
    matrix.push(row);
  }
  // Sanity: square, symmetric, and every symbol present.
  for (let i = 0; i < ORDER.length; i++) {
    for (let j = 0; j < ORDER.length; j++) {
      if (matrix[i][j] !== matrix[j][i]) throw new Error(`${name}: not symmetric at ${ORDER[i]}/${ORDER[j]}`);
    }
  }
  return matrix;
}

function render(name, matrix) {
  const lines = matrix.map((row, i) => `  [${row.join(", ")}], // ${ORDER[i]}`);
  lines[lines.length - 1] = lines[lines.length - 1].replace(" // *", " // *");
  return `export const ${name}: readonly (readonly number[])[] = [\n${lines.join("\n")}\n];`;
}

const src = readFileSync(TARGET, "utf8");
const before = src.slice(0, src.indexOf(MARKER) + MARKER.length);
const after = src.slice(src.indexOf(END));

let out = before + "\n";
for (const name of NAMES) {
  const matrix = parseMatrix(await fetchMatrix(name), name);
  out += render(name, matrix) + "\n";
}
out += after;

writeFileSync(TARGET, out);
console.log(`Wrote ${NAMES.length} matrices to src/matrices.ts`);