import { describe, expect, it } from "vitest";
import { align, alphabetSizeOf, createAlphabet } from "../src/index";

describe("user-defined alphabets (#9)", () => {
  it("createAlphabet builds a custom table", () => {
    const custom = createAlphabet("ACDEFGHIKLMNPQRSTVWY", 0);
    expect(custom.length).toBe(256);
    expect(custom[65]).toBe(0); // 'A'
    expect(custom[97]).toBe(0); // 'a'
    expect(custom[66]).toBe(0); // 'B' -> default
  });

  it("createAlphabet with a custom default", () => {
    const custom = createAlphabet("AC", 5);
    expect(custom[65]).toBe(0);
    expect(custom[66]).toBe(5);
  });

  it("custom table works with align", () => {
    const custom = createAlphabet("AC", 0);
    const r = align("AC", "AC", { table: custom });
    expect(r).not.toBeNull();
    expect(r!.score).toBe(1);
  });

  it("alphabetSizeOf reports the size", () => {
    const custom = createAlphabet("AC", 0);
    expect(alphabetSizeOf(custom)).toBe(2);
  });
});
