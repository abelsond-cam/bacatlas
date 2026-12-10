import { describe, expect, it } from "vitest";

import {
  type DisplayableArrangement,
  arrangementDifference,
  commonestArrangement,
  diagonalFillStop,
  differingOffsetLabels,
  offsetLabel,
  orderByGroup,
} from "./arrangementDisplay";
import { SIGNED_OFFSETS, type NeighbourSlot } from "./slotSpaces";
import { FORWARD, REVERSED } from "./walkDirection";

const NEIGHBOURS: readonly string[] = ["10", "11", "12", "13", "14", "15", "16", "17", "18", "19"];

function slotsFrom(loci: readonly (string | null)[], sameStrand = true): NeighbourSlot[] {
  return loci.map((locus, index) => ({
    signed_offset: SIGNED_OFFSETS[index] as number,
    locus,
    absence_reason: locus === null ? ("contig_end" as const) : null,
    same_strand: locus === null ? null : sameStrand,
  }));
}

function arrangement(
  rank: number,
  loci: readonly (string | null)[],
  options: { flip?: boolean; sameStrand?: boolean } = {},
): DisplayableArrangement {
  return {
    rank,
    is_recorded_reverse_complement: options.flip ?? false,
    slots: slotsFrom(loci, options.sameStrand ?? true),
  };
}

const BASE = arrangement(0, NEIGHBOURS);

/** The same ten neighbours, recorded backwards — i.e. genuinely reverse-complemented. */
const REVERSED_RECORDING: readonly string[] = [...NEIGHBOURS].reverse();

describe("offsetLabel", () => {
  it("signs a downstream offset and leaves an upstream one as it is", () => {
    expect([offsetLabel(-5), offsetLabel(-1), offsetLabel(1), offsetLabel(5)]).toEqual([
      "A-5",
      "A-1",
      "A+1",
      "A+5",
    ]);
  });
});

describe("⛔ the comparison is made in the DISPLAYED frame", () => {
  it("calls an inverted row with the same neighbours the SAME neighbours", () => {
    // The whole reason a flipped row is drawn reverse-complemented: read in one frame the rows
    // become comparable. Comparing the recorded vectors instead reports all ten positions differing
    // at a row the reader can see is identical.
    const inverted = arrangement(1, REVERSED_RECORDING, { flip: true });
    expect(arrangementDifference(BASE, inverted, FORWARD)).toBe("inverted · same neighbours");
  });

  it("still finds a real difference inside an inverted row", () => {
    const changed = [...REVERSED_RECORDING];
    changed[5] = "99"; // recorded slot 5 -> display slot 4 -> label A-1
    const inverted = arrangement(1, changed, { flip: true });
    expect(arrangementDifference(BASE, inverted, FORWARD)).toBe("inverted · differs at A-1");
  });

  it("⚠ ignores STRAND entirely — a neighbour transcribed the other way is the same neighbour", () => {
    // `slotsInDisplayOrder` flips every strand bit on a mirrored row, so reading strand here would
    // report all ten positions differing at exactly the rows the mirroring exists to make comparable.
    const opposed = arrangement(1, NEIGHBOURS, { sameStrand: false });
    expect(arrangementDifference(BASE, opposed, FORWARD)).toBe("same neighbours");
  });

  it("treats two absences as equal, and an absence against an occupant as a difference", () => {
    const withHole = [...NEIGHBOURS] as (string | null)[];
    withHole[0] = null;
    const bothMissing = arrangement(0, withHole);
    expect(arrangementDifference(bothMissing, arrangement(1, withHole), FORWARD)).toBe(
      "same neighbours",
    );
    expect(arrangementDifference(BASE, arrangement(1, withHole), FORWARD)).toBe("differs at A-5");
  });
});

describe("the line names the positions the TRACK shows", () => {
  it("names up to three of them, in the order the columns are drawn", () => {
    const changed = [...NEIGHBOURS] as (string | null)[];
    changed[0] = "90";
    changed[4] = "94";
    changed[9] = "99";
    expect(arrangementDifference(BASE, arrangement(1, changed), FORWARD)).toBe(
      "differs at A-5, A-1, A+5",
    );
  });

  it("counts them instead once there are more than three", () => {
    const changed = NEIGHBOURS.map((locus, index) => (index < 4 ? `9${index}` : locus));
    expect(arrangementDifference(BASE, arrangement(1, changed), FORWARD)).toBe(
      "differs at 4 positions",
    );
  });

  it("⭐ a WALK flip moves the label with the gene, so the same change is named the same way", () => {
    // This is the asymmetry the three slot spaces exist for: an arrangement flip keeps the column's
    // label where it is; a walk flip carries it along. A difference at one physical neighbour must
    // therefore keep its name whichever way the reader is walking.
    const changed = [...NEIGHBOURS] as (string | null)[];
    changed[4] = "94";
    const candidate = arrangement(1, changed);
    expect(arrangementDifference(BASE, candidate, FORWARD)).toBe("differs at A-1");
    expect(arrangementDifference(BASE, candidate, REVERSED)).toBe("differs at A-1");
  });

  it("⚠ lists them DESCENDING under a reversed walk, because the leftmost column is then A+5", () => {
    const changed = [...NEIGHBOURS] as (string | null)[];
    changed[4] = "94";
    changed[5] = "95";
    expect(differingOffsetLabels(BASE, arrangement(1, changed), FORWARD)).toEqual(["A-1", "A+1"]);
    expect(differingOffsetLabels(BASE, arrangement(1, changed), REVERSED)).toEqual(["A+1", "A-1"]);
  });
});

describe("⚠ `inverted` is the arrangement's INTRINSIC flip, not the display mirror", () => {
  it("does not appear or disappear as the reader walks the other way", () => {
    const inverted = arrangement(1, REVERSED_RECORDING, { flip: true });
    expect(arrangementDifference(BASE, inverted, REVERSED)).toContain("inverted");
    expect(arrangementDifference(BASE, arrangement(1, NEIGHBOURS), REVERSED)).not.toContain(
      "inverted",
    );
  });

  it("is ABSOLUTE, not relative to rank 1 — reproducing the published page exactly", () => {
    // Both recorded reverse-complemented, so both draw the same way up; the published page still
    // badges the second one, and parity is the governing rule here.
    const flippedBase = arrangement(0, REVERSED_RECORDING, { flip: true });
    const flippedOther = arrangement(1, REVERSED_RECORDING, { flip: true });
    expect(arrangementDifference(flippedBase, flippedOther, FORWARD)).toBe(
      "inverted · same neighbours",
    );
  });
});

describe("nothing to say", () => {
  it("says nothing about rank 1 itself — the caller writes `commonest arrangement`", () => {
    expect(arrangementDifference(BASE, BASE, FORWARD)).toBeNull();
    expect(arrangementDifference(BASE, arrangement(0, REVERSED_RECORDING), FORWARD)).toBeNull();
  });

  it("says nothing when there is no rank 1 to compare against", () => {
    expect(arrangementDifference(null, arrangement(3, NEIGHBOURS), FORWARD)).toBeNull();
  });
});

describe("⛔ the base is found by RANK, never taken as the first element", () => {
  it("picks rank 1 out of a list a display cap has spliced an anchored row into", () => {
    const listed = [arrangement(0, NEIGHBOURS), arrangement(37, NEIGHBOURS)];
    expect(commonestArrangement(listed)?.rank).toBe(0);
  });

  it("returns null rather than a wrong base when rank 1 is genuinely absent", () => {
    // A page fetched at an offset past the cut has no rank 1 in it, and measuring every row against
    // whatever happened to come first would describe differences from a row nobody is looking at.
    expect(commonestArrangement([arrangement(50, NEIGHBOURS)])).toBeNull();
  });
});

/**
 * ⭐ **The base under a GROUP anchor** — the difference line is read against the group's commonest, which
 * is first in the group order, and which need not be rank 1.
 */
describe("⭐ commonestArrangement's base argument", () => {
  function counted(rank: number, groupCount: number | null) {
    return { ...arrangement(rank, NEIGHBOURS), group_genome_count: groupCount };
  }

  it("is rank 1 by default — the catalogue's base, as it always was", () => {
    const listed = [counted(3, 90), counted(0, 10)];
    expect(commonestArrangement(listed)?.rank).toBe(0);
    expect(commonestArrangement(listed, "catalogue")?.rank).toBe(0);
  });

  it("⭐ is the GROUP's commonest under `group` — the most of its genomes, whatever its rank", () => {
    expect(commonestArrangement([counted(0, 10), counted(3, 90), counted(5, 40)], "group")?.rank).toBe(3);
  });

  it("breaks a tie in group count by the catalogue rank, as the server orders", () => {
    expect(commonestArrangement([counted(6, 50), counted(2, 50), counted(0, 1)], "group")?.rank).toBe(2);
  });

  it("⛔ falls back to rank 1 where none of the group's genomes is here — no base chosen by a tie at zero", () => {
    expect(commonestArrangement([counted(4, 0), counted(0, 0), counted(2, 0)], "group")?.rank).toBe(0);
  });

  it("⛔ falls back to rank 1 on rows that carry no group count at all", () => {
    expect(commonestArrangement([counted(4, null), counted(0, null)], "group")?.rank).toBe(0);
  });

  it("⛔ the base itself prints nothing, and rank 1 is DESCRIBED against it, not labelled commonest", () => {
    const base = counted(3, 90);
    const rankOne = { ...arrangement(0, ["99", ...NEIGHBOURS.slice(1)]), group_genome_count: 10 };
    expect(arrangementDifference(base, base, FORWARD)).toBeNull();
    expect(arrangementDifference(base, rankOne, FORWARD)).toBe("differs at A-5");
  });
});

describe("⭐ orderByGroup", () => {
  it("orders by the group's genome count descending, then by rank, and leaves its input alone", () => {
    const input = [
      { rank: 0, group_genome_count: 10 },
      { rank: 7, group_genome_count: 40 },
      { rank: 2, group_genome_count: 40 },
      { rank: 1, group_genome_count: 0 },
    ];
    expect(orderByGroup(input).map((row) => row.rank)).toEqual([2, 7, 0, 1]);
    // ⚠ A NEW array — the input is `listed`, which the track indexes into.
    expect(input.map((row) => row.rank)).toEqual([0, 7, 2, 1]);
  });

  it("puts a row with no count AFTER a measured zero, never level with it", () => {
    const ordered = orderByGroup([
      { rank: 0, group_genome_count: null },
      { rank: 5, group_genome_count: 0 },
    ]);
    expect(ordered.map((row) => row.rank)).toEqual([5, 0]);
  });
});

/**
 * ⛔ **The fill's AREA is the share.** The area under `linear-gradient(to top right, C t, transparent t)` is
 * computed here from first principles — by counting a fine grid of points of the unit box whose gradient
 * position (u + v) / 2 falls below t — rather than from the closed form the module inverts, so a wrong
 * inverse cannot be checked against itself.
 */
describe("⛔ diagonalFillStop — the area of the fill equals the share", () => {
  function areaBelow(t: number): number {
    const n = 1_000;
    let inside = 0;
    for (let i = 0; i < n; i += 1) {
      for (let j = 0; j < n; j += 1) {
        if (((i + 0.5) / n + (j + 0.5) / n) / 2 < t) inside += 1;
      }
    }
    return inside / (n * n);
  }

  it.each([0, 0.05, 0.25, 0.5, 0.8, 0.95, 1])("share %s → a fill of that area", (share) => {
    expect(areaBelow(diagonalFillStop(share))).toBeCloseTo(share, 2);
  });

  it("⛔ is NOT the share itself — a stop at 25 % would fill only 12.5 %", () => {
    expect(areaBelow(0.25)).toBeCloseTo(0.125, 2);
    expect(diagonalFillStop(0.25)).not.toBeCloseTo(0.25, 2);
  });

  it("clamps a share outside [0, 1] instead of drawing past the corner", () => {
    expect(diagonalFillStop(-0.2)).toBe(0);
    expect(diagonalFillStop(1.3)).toBe(1);
  });
});
