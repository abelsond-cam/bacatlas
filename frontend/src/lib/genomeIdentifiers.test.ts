import { describe, expect, it } from "vitest";

import { genomeIdLabel, genomeKindLabel } from "@/lib/genomeIdentifiers";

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
