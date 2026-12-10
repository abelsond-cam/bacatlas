/**
 * How one arrangement is described against the commonest one — the single line under every row in
 * the arrangement browser and in the A0 card.
 *
 * ⛔ **The comparison happens in the DISPLAYED frame, not the recorded one.** Each row is mirrored
 * by its own recorded reverse-complement composed with the reader's walk direction, and only then
 * compared column by column. Comparing the recorded vectors instead reports a difference at every
 * position of an inverted arrangement whose neighbours the reader can plainly see are the same —
 * which is the opposite of what the line is for (`app.js:297-315`).
 *
 * ⚠ **Only the occupant's identity is compared, never its strand.** A neighbour transcribed the
 * other way round is the same neighbour, and `viewVec` has already flipped every strand bit on a
 * mirrored row, so reading strand here would report a difference at all ten positions of exactly
 * the rows the mirroring exists to make comparable. Two absent slots are equal to each other.
 *
 * ⚠ **`inverted` reads the arrangement's INTRINSIC recorded flip, not the display mirror.** It is a
 * property of the data — a badge on the row — so it must not appear and disappear as the reader
 * walks the other way. This reproduces the published page exactly, including that the badge is
 * absolute rather than relative to rank 1: where rank 1 is itself recorded reverse-complemented,
 * a second inverted row is still badged `inverted` though the two are drawn the same way up.
 */

import {
  type NeighbourSlot,
  displayMirrorApplied,
  displaySlots,
  labelSlotFor,
  signedOffsetForLabelSlot,
  slotsInDisplayOrder,
} from "./slotSpaces";
import type { WalkDirection } from "./walkDirection";

/**
 * The shape this module needs of an arrangement. Structural rather than an import of
 * `api/types`, so `lib/` keeps no dependency on the wire contract — the arrow already points the
 * other way, `api/types` importing {@link NeighbourSlot} from here.
 */
export interface DisplayableArrangement {
  readonly rank: number;
  readonly is_recorded_reverse_complement: boolean;
  readonly slots: readonly NeighbourSlot[];
}

/** How many differing positions are named one by one before the line gives a count instead. */
export const NAMED_DIFFERENCE_LIMIT = 3;

/** `A-1`, `A+3` — the offset as the track labels it. */
export function offsetLabel(signedOffset: number): string {
  return `A${signedOffset > 0 ? "+" : ""}${signedOffset}`;
}

/**
 * Which display columns two arrangements differ at, named in **label** space.
 *
 * ⚠ Label space, not observed space: the line has to name the offsets the reader can see on the
 * track, or it points at positions the track is not showing. Under a reversed walk that also means
 * the labels come out descending — `A+5` first — because the leftmost column is then `A+5`.
 */
export function differingOffsetLabels(
  base: DisplayableArrangement,
  candidate: DisplayableArrangement,
  direction: WalkDirection,
): string[] {
  const baseView = viewOf(base, direction);
  const candidateView = viewOf(candidate, direction);
  const labels: string[] = [];
  for (const display of displaySlots()) {
    if ((baseView[display]?.locus ?? null) !== (candidateView[display]?.locus ?? null)) {
      labels.push(offsetLabel(signedOffsetForLabelSlot(labelSlotFor(display, direction))));
    }
  }
  return labels;
}

/**
 * The one-line description of `candidate` against `base`, or `null` where there is nothing to say
 * — `base` missing, or `candidate` being the base itself, which callers render as "commonest
 * arrangement" (or "commonest in K. pneumoniae") rather than as an empty line.
 *
 * ⛔ **"Is the base" is `candidate.rank === base.rank`, never `candidate.rank === 0`.** The two were the same
 * test while the base was always rank 1. Under a group anchor the base is the GROUP's commonest — rank 4,
 * say — and the old test then printed "commonest arrangement" under the catalogue's rank 1 (which is not
 * the base) and "same neighbours" under the base itself.
 */
export function arrangementDifference(
  base: DisplayableArrangement | null | undefined,
  candidate: DisplayableArrangement,
  direction: WalkDirection,
): string | null {
  if (base === null || base === undefined || candidate.rank === base.rank) return null;
  const differing = differingOffsetLabels(base, candidate, direction);
  const order = candidate.is_recorded_reverse_complement ? "inverted" : null;
  if (differing.length === 0) {
    return order === null ? "same neighbours" : "inverted · same neighbours";
  }
  const where =
    differing.length > NAMED_DIFFERENCE_LIMIT
      ? `differs at ${differing.length} positions`
      : `differs at ${differing.join(", ")}`;
  return order === null ? where : `${order} · ${where}`;
}

/**
 * What the difference line is read AGAINST.
 *
 * - `catalogue` — the catalogue's commonest: rank 1, found by rank. What the page has always done.
 * - `group` — the anchored group's commonest: the first in {@link orderByGroup}. ⚠ Only where some
 *   arrangement holds at least one of the group's genomes; where none does, the group has no commonest
 *   here, and the catalogue's is returned rather than an arrangement chosen by a tie at zero.
 */
export type ArrangementBase = "catalogue" | "group";

/**
 * The arrangement the difference line compares against — found by RANK or by GROUP COUNT, never taken
 * as `listed[0]`.
 *
 * ⚠ `group` needs `group_genome_count` on the rows; rows without one (no group asked for) fall back to
 * the catalogue's base, so a caller that passes `group` on an ungrouped response cannot invent a base.
 */
export function commonestArrangement<
  T extends DisplayableArrangement & { readonly group_genome_count?: number | null },
>(arrangements: readonly T[], base: ArrangementBase = "catalogue"): T | null {
  if (base === "group") {
    const first = orderByGroup(arrangements)[0];
    const count = first?.group_genome_count ?? null;
    if (first !== undefined && count !== null && count > 0) return first;
  }
  return arrangements.find((arrangement) => arrangement.rank === 0) ?? null;
}

/**
 * ⭐ **The group order: the group's genome count descending, then the catalogue rank ascending** — the
 * server's own order for `?group=`, so the buttons, the A0 card and the paged list agree on one order.
 *
 * ⚠ A NEW array: the caller's is `listed`, which the track indexes into, and sorting it in place would
 * move every index the store holds. A row with no group count (`null`) sorts last, never as a zero.
 */
export function orderByGroup<
  T extends { readonly rank: number; readonly group_genome_count?: number | null },
>(arrangements: readonly T[]): T[] {
  const count = (arrangement: T): number => arrangement.group_genome_count ?? -1;
  return [...arrangements].sort((left, right) => count(right) - count(left) || left.rank - right.rank);
}

/**
 * ⭐ **Where a hard-edged diagonal fill must stop for its AREA to equal `share`.**
 *
 * The button is filled with `linear-gradient(to top right, C t, transparent t)`. For a `to <corner>`
 * gradient the 0 % line passes through the bottom-left corner and the 100 % line through the top-right,
 * with every iso-line parallel to the other diagonal — so in coordinates normalised to the box, the
 * gradient position of a point is (u + v) / 2 WHATEVER the aspect ratio. The filled region is the corner
 * triangle u + v < 2t, of area
 *
 *     f(t) = 2t²             for t ≤ ½
 *     f(t) = 1 − 2(1 − t)²   for t > ½
 *
 * and this is f's inverse. ⛔ **Never `t = share`**: a stop at 25 % fills 12.5 % of the box, under-drawing
 * every minority by up to half, and the eye reads AREA, not the stop.
 *
 * Clamped to [0, 1]: a share outside it is a data fault, and a stop past the corner draws nothing more.
 */
export function diagonalFillStop(share: number): number {
  const s = Math.min(1, Math.max(0, share));
  return s <= 0.5 ? Math.sqrt(s / 2) : 1 - Math.sqrt((1 - s) / 2);
}

function viewOf(
  arrangement: DisplayableArrangement,
  direction: WalkDirection,
): readonly NeighbourSlot[] {
  return slotsInDisplayOrder(
    arrangement.slots,
    displayMirrorApplied(arrangement.is_recorded_reverse_complement, direction),
  );
}
