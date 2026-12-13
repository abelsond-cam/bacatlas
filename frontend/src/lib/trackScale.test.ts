import { describe, expect, it } from "vitest";

import type { IntergenicGap, NeighbourDisplayRow } from "@/api/types";

import { gapKeyFor } from "./intergenicGaps";
import { type NeighbourSlot, SIGNED_OFFSETS } from "./slotSpaces";
import {
  NAME_OVERHANG_PX,
  TRACK_MIN_PX,
  type TrackItem,
  availableTrackPx,
  fitBpPerPx,
  itemWidthPx,
  rowWidthPx,
  trackItemsFor,
} from "./trackScale";

function row(label: string, lengthNt: number | null): NeighbourDisplayRow {
  return {
    label,
    catalogue_ordinal: 0,
    best_product: null,
    display_name: label,
    display_name_source: "bakta_symbol",
    genome_count: 10,
    median_gene_length_nt: lengthNt,
    prevalence_band: "core",
  } as NeighbourDisplayRow;
}

function slots(labels: readonly (string | null)[]): NeighbourSlot[] {
  return SIGNED_OFFSETS.map((signed_offset, position) => {
    const locus = labels[position] ?? null;
    return {
      signed_offset,
      locus,
      absence_reason: locus === null ? ("contig_end" as const) : null,
      same_strand: locus === null ? null : true,
    };
  });
}

function gap(a: string, b: string, median: number | null): IntergenicGap {
  return {
    flanking_loci: [a, b],
    median_signed_length_nt: median,
    length_variance_score: 0,
    every_genome_agrees: true,
    observed_genome_count: 5,
  } as unknown as IntergenicGap;
}

const LABELS = ["a0", "a1", "a2", "a3", "a4", "a5", "a6", "a7", "a8", "a9"];
const FOCAL = { label: "F", medianGeneLengthNt: 1200 };

describe("a row's width is the arithmetic the track draws", () => {
  it("blocks, plus a 6 px gap between each pair of blocks, plus 2 px padding each side", () => {
    const items: TrackItem[] = [
      { kind: "gene", lengthNt: 1000, isFocal: false }, // 100
      { kind: "region", lengthNt: 200 }, // 20
      { kind: "gene", lengthNt: null, isFocal: false }, // nominal 880 → 88
      { kind: "seam" }, // 7, at every scale
    ];
    expect(rowWidthPx(items, 10)).toBe(100 + 20 + 88 + 7 + 3 * 6 + 4);
    expect(rowWidthPx(items, 20)).toBe(50 + 10 + 44 + 7 + 3 * 6 + 4);
  });

  it("floors a short block at 6 px, and the FOCAL gene at the stylesheet's 24 px", () => {
    expect(itemWidthPx({ kind: "gene", lengthNt: 30, isFocal: false }, 10)).toBe(6);
    expect(itemWidthPx({ kind: "region", lengthNt: 30 }, 10)).toBe(6);
    expect(itemWidthPx({ kind: "gene", lengthNt: 100, isFocal: true }, 10)).toBe(24);
  });

  it("⚠ an unknown length is a NOMINAL 880 bases, so it zooms with the rest", () => {
    expect(itemWidthPx({ kind: "gene", lengthNt: null, isFocal: false }, 10)).toBe(88);
    expect(itemWidthPx({ kind: "gene", lengthNt: null, isFocal: false }, 40)).toBe(22);
  });
});

describe("⛔ the row measured is the row GeneTrack draws", () => {
  const rows = new Map(LABELS.map((label) => [label, row(label, 900)]));

  it("puts the focal gene after five slots", () => {
    const items = trackItemsFor(slots(LABELS), FOCAL, rows, null);
    expect(items).toHaveLength(11);
    expect(items.findIndex((item) => item.kind === "gene" && item.isFocal)).toBe(5);
  });

  it("draws a gap only between two present genes whose gap is measured — a null median draws nothing", () => {
    const gaps = new Map([
      [gapKeyFor("a4", "F"), gap("a4", "F", 300)],
      [gapKeyFor("F", "a5"), gap("F", "a5", -4)],
      [gapKeyFor("a0", "a1"), gap("a0", "a1", null)],
    ]);
    const kinds = trackItemsFor(slots(LABELS), FOCAL, rows, gaps).map((item) => item.kind);
    expect(kinds.filter((kind) => kind === "region")).toHaveLength(1);
    expect(kinds.filter((kind) => kind === "seam")).toHaveLength(1);
    expect(kinds).toHaveLength(13);
  });

  it("⛔ the marginal fallback draws no gaps, whatever the response carries", () => {
    const items = trackItemsFor(slots(LABELS), FOCAL, rows, null);
    expect(items.every((item) => item.kind === "gene")).toBe(true);
  });

  it("an absent slot, an outside-catalogue occupant and a gene with no display row are all nominal", () => {
    const labels = [...LABELS];
    labels[0] = null as unknown as string;
    const shown = slots(labels);
    shown[1] = { ...shown[1]!, locus: null, absence_reason: "outside_catalogue", same_strand: null };
    const items = trackItemsFor(shown, FOCAL, new Map([["a3", row("a3", 600)]]), null);
    expect(items.slice(0, 3).map((item) => itemWidthPx(item, 10))).toEqual([88, 88, 88]);
    expect(itemWidthPx(items[3]!, 10)).toBe(60);
  });

  it("⚠ a mirrored row measures the same: reversing keeps every width and every adjacent pair", () => {
    const lengths = new Map(LABELS.map((label, index) => [label, row(label, 300 + 250 * index)]));
    const gaps = new Map([[gapKeyFor("a1", "a2"), gap("a1", "a2", 400)]]);
    const recorded = slots(LABELS);
    const mirrored = [...recorded].reverse();
    for (const scale of [5, 9.3, 17]) {
      expect(rowWidthPx(trackItemsFor(mirrored, FOCAL, lengths, gaps), scale)).toBe(
        rowWidthPx(trackItemsFor(recorded, FOCAL, lengths, gaps), scale),
      );
    }
  });
});

describe("⭐ the fitted scale", () => {
  const long = new Map(LABELS.map((label) => [label, row(label, 3000)]));
  const short = new Map(LABELS.map((label) => [label, row(label, 300)]));

  it("fits EVERY row, and is the closest scale that does — the widest row binds", () => {
    const narrowRow = trackItemsFor(slots(LABELS), FOCAL, short, null);
    const wideRow = trackItemsFor(slots(LABELS), FOCAL, long, null);
    const available = 1000;
    const scale = fitBpPerPx([narrowRow, wideRow], available);
    expect(rowWidthPx(wideRow, scale)).toBeLessThanOrEqual(available);
    expect(rowWidthPx(narrowRow, scale)).toBeLessThanOrEqual(available);
    expect(rowWidthPx(wideRow, scale - 0.05)).toBeGreaterThan(available);
    // The order of the rows does not matter.
    expect(fitBpPerPx([wideRow, narrowRow], available)).toBe(scale);
  });

  it("zooms IN to fill a short window, but no closer than 5 bases per pixel", () => {
    const shortRow = trackItemsFor(slots(LABELS), FOCAL, short, null);
    expect(rowWidthPx(shortRow, 5)).toBeLessThan(1200);
    expect(fitBpPerPx([shortRow], 1200)).toBe(5);
  });

  it("is the same whichever of a locus's rows is DRAWN — it is computed over all of them", () => {
    const rows = [
      trackItemsFor(slots(LABELS), FOCAL, short, null),
      trackItemsFor(slots(LABELS), FOCAL, long, null),
    ];
    expect(fitBpPerPx(rows, 900)).toBe(fitBpPerPx([...rows].reverse(), 900));
  });

  it("returns a finite scale, and the track scrolls, if even every block at its floor overflows", () => {
    const items = trackItemsFor(slots(LABELS), FOCAL, long, null);
    const scale = fitBpPerPx([items], 100);
    expect(Number.isFinite(scale)).toBe(true);
    expect(rowWidthPx(items, scale)).toBeGreaterThan(100);
  });

  it("measures against the scroller less the last name's overhang, never below the track's floor", () => {
    expect(availableTrackPx(1200)).toBe(1200 - NAME_OVERHANG_PX);
    expect(availableTrackPx(400)).toBe(TRACK_MIN_PX - NAME_OVERHANG_PX);
  });
});
