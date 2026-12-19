import { describe, expect, it } from "vitest";
import { ALGORITHMS } from "../src/contract";

describe("ALGORITHMS registry", () => {
  it("contains align and bealign", () => {
    expect(ALGORITHMS).toHaveProperty("align");
    expect(ALGORITHMS).toHaveProperty("bealign");
  });

  it("align has the right modes", () => {
    const a = ALGORITHMS.align;
    expect(a.name).toBe("align");
    expect(a.modes).toContain("local");
    expect(a.modes).toContain("global");
    expect(a.modes).toContain("semiglobal");
  });

  it("bealign has the right modes", () => {
    const b = ALGORITHMS.bealign;
    expect(b.name).toBe("bealign");
    expect(b.modes).toContain("local");
    expect(b.modes).toContain("global");
  });

  it("each entry has a description", () => {
    for (const key of Object.keys(ALGORITHMS)) {
      expect(ALGORITHMS[key].description).toBeTruthy();
    }
  });
});
