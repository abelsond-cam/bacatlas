/**
 * The track's scale: how many bases one pixel stands for at the locus on screen.
 *
 * ⭐ **One scale per locus, fitted so its WIDEST listed neighbourhood fits the page** (David,
 * 2026-12-13). At the old fixed 10 bases/px the ±5 window ran past the page at most loci, and the
 * reader scrolled sideways to see the neighbourhood they had asked for. The scale is chosen once
 * per response and held while the reader flips between that locus's neighbourhoods, so a gene keeps
 * its drawn size from one neighbourhood to the next and two neighbourhoods compare by eye; a shorter
 * one leaves room at the right rather than being stretched.
 *
 * ⚠ **Zoomed in no closer than `MIN_BP_PER_PX`** (5 bases/px). A short window is stretched to fill
 * the page up to that cap and no further.
 *
 * ⛔ **The row measured here must be the row `GeneTrack` draws**, item for item: the ten slots with the
 * focal gene after five of them, and an intergenic block between two adjacent genes ONLY while an
 * arrangement is drawn (the marginal fallback has none — `GeneTrack.vue`'s header says why). Every
 * drawn block also takes a 6 px flex gap, so a gap the track does not draw must not be counted here
 * either: an IGR with no measured length renders nothing at all. Measure a row the track does not
 * draw and the fit is wrong by exactly the difference, with no rule anywhere appearing to be broken.
 *
 * jsdom measures nothing, so where the width is unknown the store keeps `BP_PER_PX`.
 */

import type { IntergenicGap, LocusDetailResponse, NeighbourDisplayRow } from "@/api/types";

import { gapAppearance, gapKeyFor, indexGapsByPair } from "./intergenicGaps";
import { type NeighbourSlot, SLOT_COUNT } from "./slotSpaces";
import {
  FOCAL_MIN_PX,
  JOINT_PX,
  MIN_BP_PER_PX,
  widthForGeneLength,
  widthForRegion,
} from "./trackGeometry";

/** `.track { gap: 6px }` — the space between two drawn blocks. ⚠ In step with the stylesheet. */
export const TRACK_GAP_PX = 6;

/** `.track { padding: 0 2px }`, both sides together. ⚠ In step with the stylesheet. */
export const TRACK_PADDING_PX = 4;

/**
 * `.track { min-width: 720px }` — the narrowest the track is drawn. ⚠ In step with the stylesheet.
 * On a page narrower than this the track scrolls, as it always did, rather than crushing every gene
 * to its 6 px floor.
 */
export const TRACK_MIN_PX = 720;

/**
 * Room kept free at the right of the row for the LAST gene's name. A name rises from the middle of
 * its block raked at 60°, so on a block narrower than about 64 px it reaches past the block's right
 * edge (`.slot > .gname`), and a row fitted flush to the page would then scroll by those few pixels.
 */
export const NAME_OVERHANG_PX = 32;

/** One drawn block of the row, by what decides its width. */
export type TrackItem =
  | { readonly kind: "gene"; readonly lengthNt: number | null; readonly isFocal: boolean }
  | { readonly kind: "region"; readonly lengthNt: number }
  | { readonly kind: "seam" };

/** A block's drawn width at this scale — the same arithmetic the slot components use. */
export function itemWidthPx(item: TrackItem, bpPerPx: number): number {
  switch (item.kind) {
    case "gene": {
      const width = widthForGeneLength(item.lengthNt, bpPerPx);
      return item.isFocal ? Math.max(FOCAL_MIN_PX, width) : width;
    }
    case "region":
      return widthForRegion(item.lengthNt, bpPerPx);
    case "seam":
      return JOINT_PX;
  }
}

/** The whole row's width at this scale: its blocks, the gaps between them, and the padding. */
export function rowWidthPx(items: readonly TrackItem[], bpPerPx: number): number {
  let total = TRACK_PADDING_PX + TRACK_GAP_PX * Math.max(0, items.length - 1);
  for (const item of items) total += itemWidthPx(item, bpPerPx);
  return total;
}

/**
 * The blocks of one row, in the order `GeneTrack` draws them.
 *
 * ⚠ The ten slots in RECORDED order measure the same as in display order: mirroring reverses the
 * row, which keeps every width and every adjacent pair, and only flips strand bits.
 */
export function trackItemsFor(
  slots: readonly NeighbourSlot[],
  focal: { readonly label: string; readonly medianGeneLengthNt: number | null },
  neighboursByLabel: ReadonlyMap<string, NeighbourDisplayRow>,
  gapsByPair: ReadonlyMap<string, IntergenicGap> | null,
): TrackItem[] {
  const half = SLOT_COUNT / 2;
  const genes: { locus: string | null; item: TrackItem }[] = slots.map((slot) => {
    // `NeighbourGeneSlot`: an occupant is a locus AND a strand; anything else is drawn as an absence.
    const hasOccupant = slot.locus !== null && slot.same_strand !== null;
    const lengthNt = hasOccupant
      ? (neighboursByLabel.get(slot.locus as string)?.median_gene_length_nt ?? null)
      : null;
    return { locus: slot.locus, item: { kind: "gene", lengthNt, isFocal: false } };
  });
  genes.splice(half, 0, {
    locus: focal.label,
    item: { kind: "gene", lengthNt: focal.medianGeneLengthNt, isFocal: true },
  });

  const items: TrackItem[] = [];
  genes.forEach((gene, index) => {
    const previous = genes[index - 1];
    if (gapsByPair !== null && previous !== undefined && previous.locus !== null && gene.locus !== null) {
      const appearance = gapAppearance(gapsByPair.get(gapKeyFor(previous.locus, gene.locus)));
      if (appearance.kind === "region") items.push({ kind: "region", lengthNt: appearance.lengthNt });
      else if (appearance.kind === "seam") items.push({ kind: "seam" });
    }
    items.push(gene.item);
  });
  return items;
}

/**
 * Every row the reader can draw at this locus without a new request: each LISTED neighbourhood, or —
 * where none is listed — the marginal fallback row, which draws no gaps.
 */
export function candidateRows(
  detail: LocusDetailResponse,
  fallbackSlots: readonly NeighbourSlot[],
): TrackItem[][] {
  const neighboursByLabel = new Map<string, NeighbourDisplayRow>();
  for (const row of detail.neighbour_display_rows) neighboursByLabel.set(row.label, row);
  const focal = {
    label: detail.locus.label,
    medianGeneLengthNt: detail.locus.median_gene_length_nt,
  };
  const listed = detail.arrangements.listed;
  if (listed.length === 0) return [trackItemsFor(fallbackSlots, focal, neighboursByLabel, null)];
  const gapsByPair = indexGapsByPair(detail.intergenic_gaps);
  return listed.map((arrangement) =>
    trackItemsFor(arrangement.slots, focal, neighboursByLabel, gapsByPair),
  );
}

/** How wide a row may be drawn in a scroller this wide. */
export function availableTrackPx(scrollerWidthPx: number): number {
  return Math.max(scrollerWidthPx, TRACK_MIN_PX) - NAME_OVERHANG_PX;
}

/**
 * The scale at which every candidate row fits `availablePx`: the closest zoom, but never closer than
 * `MIN_BP_PER_PX`.
 *
 * A row's width never grows as the scale coarsens (each block is `max(floor, round(length / scale))`),
 * so the smallest fitting scale is found by bisection. Rounded UP to a hundredth, which still fits.
 * ⚠ If even every block at its floor does not fit, the coarsest scale tried is returned and the track
 * scrolls — it cannot happen above `TRACK_MIN_PX`, where 21 blocks at their floors take ~280 px.
 */
export function fitBpPerPx(rows: readonly (readonly TrackItem[])[], availablePx: number): number {
  const widest = (bpPerPx: number) => Math.max(0, ...rows.map((row) => rowWidthPx(row, bpPerPx)));
  if (widest(MIN_BP_PER_PX) <= availablePx) return MIN_BP_PER_PX;
  let fits = MIN_BP_PER_PX * 2;
  while (widest(fits) > availablePx) {
    if (fits > 1e7) return fits;
    fits *= 2;
  }
  let overflows = fits / 2;
  for (let step = 0; step < 50 && fits - overflows > 1e-4; step++) {
    const middle = (fits + overflows) / 2;
    if (widest(middle) <= availablePx) fits = middle;
    else overflows = middle;
  }
  const tidy = Math.ceil(fits * 100) / 100;
  return widest(tidy) <= availablePx ? tidy : fits;
}
