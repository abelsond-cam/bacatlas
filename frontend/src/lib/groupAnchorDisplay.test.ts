import { describe, expect, it } from "vitest";

import {
  diagonalFillImage,
  genomesText,
  groupAxisLegend,
  groupOptionText,
  groupShare,
  groupShareClause,
  groupShareSentence,
  shortGroupLabel,
} from "./groupAnchorDisplay";

describe("⭐ the legend is named by the AXIS, never hard-wired to species", () => {
  it.each([
    ["species", "Anchor to species:"],
    ["sublineage", "Anchor to sublineage:"],
    ["st", "Anchor to ST:"],
    ["genus", "Anchor to genus:"],
  ])("%s → %s", (axis, legend) => {
    expect(groupAxisLegend(axis)).toBe(legend);
  });

  it("names an axis it has not met by its own key rather than hiding it", () => {
    expect(groupAxisLegend("serotype")).toBe("Anchor to serotype:");
  });
});

describe("⭐ shortGroupLabel — the catalogue's genus cut to its initial", () => {
  it("abbreviates a species of the page's genus", () => {
    expect(shortGroupLabel("Klebsiella pneumoniae", "Klebsiella")).toBe("K. pneumoniae");
  });

  it("keeps a subspecies' whole tail", () => {
    expect(shortGroupLabel("Klebsiella variicola subsp. variicola", "Klebsiella")).toBe(
      "K. variicola subsp. variicola",
    );
  });

  it("⛔ only where the label BEGINS with the genus as a whole word", () => {
    // A label that merely starts with the same letters is a different name.
    expect(shortGroupLabel("Klebsiellaceae bacterium", "Klebsiella")).toBe("Klebsiellaceae bacterium");
    expect(shortGroupLabel("Raoultella planticola", "Klebsiella")).toBe("Raoultella planticola");
  });

  it("leaves a label that IS the genus alone — there is nothing to abbreviate it to", () => {
    expect(shortGroupLabel("Klebsiella", "Klebsiella")).toBe("Klebsiella");
  });

  it("⭐ reads the genus off a SPECIES page's own name, so a sublineage label is untouched", () => {
    expect(shortGroupLabel("SL258", "Klebsiella pneumoniae")).toBe("SL258");
    expect(shortGroupLabel("Klebsiella pneumoniae", "Klebsiella pneumoniae")).toBe("K. pneumoniae");
  });

  it("leaves every label alone where no taxon name is known", () => {
    expect(shortGroupLabel("Klebsiella pneumoniae", null)).toBe("Klebsiella pneumoniae");
  });
});

describe("the option and tooltip text", () => {
  it("composes the short label and the count: `K. pneumoniae — 1,234 genomes`", () => {
    expect(groupOptionText("Klebsiella pneumoniae", 1_234, "Klebsiella")).toBe("K. pneumoniae — 1,234 genomes");
  });

  it("agrees with itself in the singular", () => {
    expect(genomesText(1)).toBe("1 genome");
    expect(groupOptionText("Klebsiella africana", 1, "Klebsiella")).toBe("K. africana — 1 genome");
  });

  it("⭐ says what the fill is: the group's genomes OF THIS NEIGHBOURHOOD's", () => {
    expect(groupShareSentence(380, 412, "K. pneumoniae")).toBe(
      "380 of 412 genomes in this neighbourhood are K. pneumoniae",
    );
    expect(groupShareSentence(1, 1, "K. africana")).toBe("1 of 1 genome in this neighbourhood is K. africana");
    expect(groupShareSentence(0, 12, "K. africana")).toBe("0 of 12 genomes in this neighbourhood are K. africana");
  });

  it("⛔ the verb agrees whenever EITHER count is one — `0 of 1 genome are` was on the rendered page", () => {
    // Found by rendering the genus page (2026-12-11): the tooltip read "0 of 1 genome in this neighbourhood are
    // K. pneumoniae", and the A0 card "1 of 11 genomes are K. variicola" and "1 of 1 genome are K. variicola".
    expect(groupShareSentence(0, 1, "K. pneumoniae")).toBe("0 of 1 genome in this neighbourhood is K. pneumoniae");
    expect(groupShareClause(1, 11, "K. variicola")).toBe("1 of 11 genomes is K. variicola");
    expect(groupShareClause(1, 1, "K. variicola")).toBe("1 of 1 genome is K. variicola");
    expect(groupShareClause(0, 1, "K. variicola")).toBe("0 of 1 genome is K. variicola");
    expect(groupShareClause(0, 7, "K. variicola")).toBe("0 of 7 genomes are K. variicola");
    expect(groupShareClause(1_234, 5_000, "K. variicola")).toBe("1,234 of 5,000 genomes are K. variicola");
  });
});

describe("⛔ the fill draws the RAW share, with its geometry inline", () => {
  it("divides by the arrangement's genomes, clamps, and never divides by zero", () => {
    expect(groupShare(380, 412)).toBeCloseTo(380 / 412, 12);
    expect(groupShare(5, 0)).toBe(0);
    expect(groupShare(9, 4)).toBe(1);
  });

  it("is a hard edge — one stop for both colours — coloured by the group variable, never --anchor", () => {
    const image = diagonalFillImage(0.5);
    expect(image).toBe("linear-gradient(to top right, var(--group-fill) 50.0000%, transparent 50.0000%)");
    expect(image).not.toContain("--anchor");
  });
});
