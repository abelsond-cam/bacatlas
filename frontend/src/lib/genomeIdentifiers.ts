/**
 * How the anchor box names a genome, and what it says around the list.
 *
 * ⭐ A genome's `sample_id` is either a BioSample (`SAMN…`, `SAMEA…`, `SAMD…` — an AllTheBacteria
 * short-read assembly) or an NCBI assembly FILE STEM (`GCF_000016305.1_ASM1630v1_genomic`). The
 * stem is what the files are called, not what a reader types or cites, so the box shows the
 * accession (`GCF_000016305.1`) and keeps the stem only as the row's title.
 */
import type { GenomeSourceGroup } from "@/api/types";

/** David, 2026-12-02: the box says this, and only this, when what was typed matches no genome. */
export const NO_MATCH_SENTENCE = "No matching genome assembly ID";

/** What an empty box says when opened — the box lists nothing until the reader types. */
export const TYPE_TO_SEARCH_SENTENCE =
  "Type a genome assembly ID: an AllTheBacteria BioSample (SAMN…, SAMEA…, SAMD…) or an NCBI assembly (GCF_…, GCA_…).";

/** An NCBI assembly accession at the head of a file stem: `GCF_000016305.1` of `GCF_000016305.1_ASM1630v1_genomic`. */
const ASSEMBLY_STEM = /^(GC[AF]_\d+\.\d+)_/;

/** The ID a reader would type or cite: the assembly accession of a stem, otherwise the ID itself. */
export function genomeIdLabel(sampleId: string): string {
  return ASSEMBLY_STEM.exec(sampleId)?.[1] ?? sampleId;
}

/**
 * Which kind of genome this is, in the words a reader uses: ATB, RefSeq or GenBank.
 *
 * ⚠ RefSeq and GenBank come from the accession's own prefix (`GCF_` / `GCA_`), which is NCBI's
 * definition of them; ATB from the server's source group. ⛔ Nothing is said about completeness —
 * the server's "complete"/"draft" split is not what this label is for.
 */
export function genomeKindLabel(sampleId: string, sourceGroup: GenomeSourceGroup | undefined): string {
  if (sampleId.startsWith("GCF_")) return "RefSeq";
  if (sampleId.startsWith("GCA_")) return "GenBank";
  if (sourceGroup === "atb") return "ATB";
  return sourceGroup === undefined ? "" : "NCBI";
}
