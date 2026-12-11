/**
 * How a GROUP anchor is named on the page — the control's legend, its options, and the sentences the
 * neighbourhood buttons carry while a group is anchored.
 *
 * ⭐ **Built around the AXIS, never around "species".** A genus catalogue anchors on species today; a
 * species catalogue will anchor on sublineage or ST, and a family on genus, through the same control,
 * the same fill and these same functions. Nothing here may assume the groups are species — the one
 * species-shaped rule (abbreviating the genus) applies only where a label actually begins with it.
 *
 * Pure: no DOM, no API, no store, like everything else in `lib/`.
 */

import { diagonalFillStop } from "./arrangementDisplay";

/**
 * The control's legend per axis. ⚠ `ST` is an acronym and is never lower-cased; an axis this page has not
 * met yet is still named — by its own key — rather than hidden, because a control with no legend is one a
 * reader cannot tell the purpose of.
 */
const AXIS_NOUNS: Readonly<Record<string, string>> = {
  species: "species",
  sublineage: "sublineage",
  st: "ST",
  genus: "genus",
};

/** `"Anchor to species:"`, `"Anchor to ST:"`. */
export function groupAxisLegend(axis: string): string {
  return `Anchor to ${AXIS_NOUNS[axis] ?? axis}:`;
}

/**
 * The group's name with the catalogue's GENUS cut to its initial — `Klebsiella pneumoniae` on the
 * *Klebsiella* page reads `K. pneumoniae`, and `Klebsiella variicola subsp. variicola` reads
 * `K. variicola subsp. variicola`.
 *
 * ⚠ The genus is the FIRST WORD of the catalogue's own taxon name, and the label is cut only where it
 * begins with that word followed by more: a label that IS the genus, or that names another genus, or a
 * sublineage (`SL258`) on a species page, is returned unchanged. That is what keeps one rule right on a
 * genus page, a species page and a family page alike.
 */
export function shortGroupLabel(label: string, taxonName: string | null): string {
  const genus = taxonName?.trim().split(/\s+/)[0] ?? "";
  if (genus === "" || !label.startsWith(`${genus} `)) return label;
  const rest = label.slice(genus.length + 1).trimStart();
  return rest === "" ? label : `${genus.charAt(0)}. ${rest}`;
}

/** `n genomes`, singular at one — the count with thousands separators, as the cohort picker prints it. */
export function genomesText(count: number): string {
  return `${count.toLocaleString()} ${count === 1 ? "genome" : "genomes"}`;
}

/** One option of the group control: `K. pneumoniae — 1,234 genomes`. */
export function groupOptionText(label: string, genomeCount: number, taxonName: string | null): string {
  return `${shortGroupLabel(label, taxonName)} — ${genomesText(genomeCount)}`;
}

/**
 * The verb of "*n* of *m* genome(s) … is/are *group*". ⛔ Singular whenever EITHER count is one: "1 of 11
 * genomes is", and "0 of 1 genome is" — the noun there is singular. The A0 card printed "1 of 11 genomes
 * are" and "0 of 1 genome are", and the tooltip "0 of 1 genome … are", until the page was rendered
 * (2026-12-11).
 */
export function groupShareVerb(groupCount: number, genomeCount: number): "is" | "are" {
  return groupCount === 1 || genomeCount === 1 ? "is" : "are";
}

/**
 * An arrangement's share of the group in words: *"380 of 412 genomes are K. pneumoniae"* — the A0 card's
 * row line. `where` goes between the count and the verb; the button's tooltip names the neighbourhood there.
 * ⭐ ONE composition for both places, so the card and the button cannot disagree about the grammar.
 */
export function groupShareClause(groupCount: number, genomeCount: number, groupName: string, where = ""): string {
  return (
    `${groupCount.toLocaleString()} of ${genomesText(genomeCount)}${where} ` +
    `${groupShareVerb(groupCount, genomeCount)} ${groupName}`
  );
}

/**
 * The button's tooltip sentence: *"380 of 412 genomes in this neighbourhood are K. pneumoniae"*.
 *
 * ⛔ The denominator is the ARRANGEMENT's genomes, never the group's: the fill is the share of this
 * neighbourhood that belongs to the group, and a sentence over the group's total would describe a
 * different fraction from the one drawn beside it.
 */
export function groupShareSentence(groupCount: number, genomeCount: number, groupName: string): string {
  return groupShareClause(groupCount, genomeCount, groupName, " in this neighbourhood");
}

/**
 * The raw share the fill draws — the group's genomes in this arrangement over ALL its genomes. `0` where
 * the arrangement holds no genomes (never a division by zero), clamped into [0, 1].
 */
export function groupShare(groupCount: number, genomeCount: number): number {
  if (genomeCount <= 0) return 0;
  return Math.min(1, Math.max(0, groupCount / genomeCount));
}

/**
 * ⭐ The fill as an INLINE `background-image` — a hard-edged diagonal whose AREA is `share`.
 *
 * ⛔ **Inline, and it must stay inline**: jsdom loads no stylesheet, so an inline style is the only
 * version of this geometry any test can see — the rule `NeighbourGeneSlot`'s width already lives by. The
 * colour is a variable (`--group-fill`) so the two themes own it; only the stop is computed here. Four
 * decimals of a percent keep the drawn area within 1e-5 of the share.
 */
export function diagonalFillImage(share: number): string {
  const stop = `${(100 * diagonalFillStop(share)).toFixed(4)}%`;
  return `linear-gradient(to top right, var(--group-fill) ${stop}, transparent ${stop})`;
}
