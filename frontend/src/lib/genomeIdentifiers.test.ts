import { describe, expect, it } from "vitest";

import {
  anchoredGenomeLabel,
  genomeIdLabel,
  genomeKindLabel,
  genomeNamesLabel,
  namesMatchedFirst,
} from "@/lib/genomeIdentifiers";

describe("genomeNamesLabel", () => {
  it.each([
    [[], ""],
    [undefined, ""],
    [["KPNIH1"], "KPNIH1"],
    [["ATCC 700721", "MGH 78578"], "ATCC 700721 · MGH 78578"],
    [["KP13", "K-13", "Kp 13"], "KP13 · K-13 · +1"],
  ] as const)("%j → %s", (names, label) => {
    expect(genomeNamesLabel(names)).toBe(label);
  });

  it("puts the names the query MATCHED first, so a match on a third name is not hidden behind +1", () => {
    const names = ["SB6814", "4891562", "ATCC:13883"];
    expect(genomeNamesLabel(names)).toBe("SB6814 · 4891562 · +1");
    expect(genomeNamesLabel(names, "atcc 13883")).toBe("ATCC:13883 · SB6814 · +1");
    expect(genomeNamesLabel(names, "nothing")).toBe("SB6814 · 4891562 · +1");
  });
});

describe("namesMatchedFirst", () => {
  it("keeps the server's order, with the names the query matched moved to the front", () => {
    const names = ["ATCC 700721", "MGH 78578"];
    expect(namesMatchedFirst(names)).toEqual(["ATCC 700721", "MGH 78578"]);
    expect(namesMatchedFirst(names, "mgh78578")).toEqual(["MGH 78578", "ATCC 700721"]);
    // An ID query matches no name, and changes nothing.
    expect(namesMatchedFirst(names, "GCF_000016305")).toEqual(["ATCC 700721", "MGH 78578"]);
    expect(namesMatchedFirst(undefined, "x")).toEqual([]);
  });
});

describe("anchoredGenomeLabel", () => {
  it.each([
    // ⭐ David, 2026-12-03: found as MGH78578, chosen as the GCF — the box still says MGH 78578.
    ["GCF_000016305.1_ASM1630v1_genomic", ["MGH 78578", "ATCC 700721"], "GCF_000016305.1 · MGH 78578"],
    ["SAMN07312724", ["KPNIH1"], "SAMN07312724 · KPNIH1"],
    ["GCF_000016305.1_ASM1630v1_genomic", [], "GCF_000016305.1"],
    ["SAMEA103923484", [], "SAMEA103923484"],
  ] as const)("%s %j → %s", (sampleId, names, label) => {
    expect(anchoredGenomeLabel(sampleId, names)).toBe(label);
  });
});

describe("genomeIdLabel", () => {
  it.each([
    ["GCF_000016305.1_ASM1630v1_genomic", "GCF_000016305.1"],
    ["GCA_003855335.1_ASM385533v1_genomic", "GCA_003855335.1"],
    // ⚠ A stem whose second part is a strain name, not ASM…: still cut at the accession.
    ["GCF_013407495.1_KP-1_genomic", "GCF_013407495.1"],
    ["SAMN07312724", "SAMN07312724"],
    ["SAMEA103923484", "SAMEA103923484"],
    // ⛔ A bare accession has no stem to cut, and stays whole.
    ["GCF_000016305.1", "GCF_000016305.1"],
  ])("%s → %s", (sampleId, label) => {
    expect(genomeIdLabel(sampleId)).toBe(label);
  });
});

describe("genomeKindLabel", () => {
  it("names RefSeq and GenBank by the accession's own prefix, whatever group the server says", () => {
    expect(genomeKindLabel("GCF_000016305.1_ASM1630v1_genomic", "ncbi_draft")).toBe("RefSeq");
    expect(genomeKindLabel("GCF_000016305.1_ASM1630v1_genomic", "ncbi_complete")).toBe("RefSeq");
    expect(genomeKindLabel("GCA_003855335.1_ASM385533v1_genomic", "ncbi_draft")).toBe("GenBank");
  });

  it("names a BioSample-keyed genome ATB", () => {
    expect(genomeKindLabel("SAMN07312724", "atb")).toBe("ATB");
  });

  it("says nothing it cannot back: no group and no NCBI prefix is no label", () => {
    expect(genomeKindLabel("SAMN07312724", undefined)).toBe("");
  });
});
