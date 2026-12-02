/**
 * How the anchor box names a genome, and what it says around the list.
 *
 * ⭐ A genome's `sample_id` is either a BioSample (`SAMN…`, `SAMEA…`, `SAMD…` — an AllTheBacteria
 * short-read assembly) or an NCBI assembly FILE STEM (`GCF_000016305.1_ASM1630v1_genomic`). The
 * stem is what the files are called, not what a reader types or cites, so the box shows the
 * accession (`GCF_000016305.1`) and keeps the stem only as the row's title.
 */
import type { GenomeSourceGroup } from "@/api/types";

/** What the box says when what was typed matches no genome. ⚠ David's words (2026-12-02) were "No matching genome
 *  assembly ID", for a box that searched IDs only; the same day it learned names, so the sentence says both. */
export const NO_MATCH_SENTENCE = "No matching genome assembly ID or strain name";

/** What an empty box says when opened — the box lists nothing until the reader types. ⚠ No example strain: the box
 *  serves every catalogue, and a Klebsiella name offered on the E. coli page would find nothing. */
export const TYPE_TO_SEARCH_SENTENCE =
  "Type a genome assembly ID or a strain name: an AllTheBacteria BioSample (SAMN…, SAMEA…, SAMD…), an NCBI assembly (GCF_…, GCA_…), or the strain or isolate name its BioSample gives.";

/** How many of a genome's names a row shows before saying how many more it has. */
const NAMES_SHOWN = 2;

/** The server's fold of a name and of a query (`fold_genome_name`): lower-case, ASCII letters and digits only. */
export function foldGenomeName(value: string): string {
  return value.toLowerCase().replace(/[^a-z0-9]+/g, "");
}

/**
 * A row's names: `"ATCC 700721 · MGH 78578"`, or `"KP13 · K-13 · +1"` past two. Empty for none.
 *
 * ⭐ The names the QUERY matched come first (in their own order), then the rest: the row exists to show why it
 * matched, and a match on a genome's third name would otherwise hide behind "+1".
 */
export function genomeNamesLabel(names: readonly string[] | undefined, query = ""): string {
  if (!names || names.length === 0) return "";
  const key = foldGenomeName(query);
  const matched = key ? names.filter((name) => foldGenomeName(name).includes(key)) : [];
  const ordered = [...matched, ...names.filter((name) => !matched.includes(name))];
  const shown = ordered.slice(0, NAMES_SHOWN).join(" · ");
  return ordered.length > NAMES_SHOWN ? `${shown} · +${ordered.length - NAMES_SHOWN}` : shown;
}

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
