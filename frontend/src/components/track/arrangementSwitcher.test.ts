/**
 * @vitest-environment jsdom
 */
import { readFileSync } from "node:fs";
import { resolve } from "node:path";

import { mount } from "@vue/test-utils";
import { describe, expect, it } from "vitest";

import type { Arrangement, GroupAnchor, Locus } from "@/api/types";
import { SIGNED_OFFSETS, type NeighbourSlot } from "@/lib/slotSpaces";
import { FORWARD } from "@/lib/walkDirection";

import ArrangementSwitcher from "./ArrangementSwitcher.vue";

const NEIGHBOURS: readonly string[] = ["10", "11", "12", "13", "14", "15", "16", "17", "18", "19"];

function slotsFrom(loci: readonly (string | null)[]): NeighbourSlot[] {
  return loci.map((locus, index) => ({
    signed_offset: SIGNED_OFFSETS[index] as number,
    locus,
    absence_reason: locus === null ? ("contig_end" as const) : null,
    same_strand: locus === null ? null : true,
  }));
}

function arrangement(rank: number, genes: number, overrides: Partial<Arrangement> = {}): Arrangement {
  return {
    rank,
    gene_count: genes,
    genome_count: genes,
    is_recorded_reverse_complement: false,
    group_genome_count: null,
    slots: slotsFrom(NEIGHBOURS),
    ...overrides,
  };
}

function locus(geneCount = 100, genomeCount = 97): Locus {
  return {
    label: "77",
    display_name: "rfaL",
    gene_count: geneCount,
    genome_count: genomeCount,
  } as unknown as Locus;
}

function mountSwitcher(props: Partial<InstanceType<typeof ArrangementSwitcher>["$props"]> = {}) {
  return mount(ArrangementSwitcher, {
    props: {
      locus: locus(),
      arrangements: [arrangement(0, 60), arrangement(1, 30)],
      total: 4,
      selectedIndex: 0,
      anchorRanks: [],
      anchorGenomeName: null,
      membershipIsComplete: true,
      projectedCopies: null,
      walkDirection: FORWARD,
      ...props,
    },
  });
}

describe("⭐ this is the control that PICKS an arrangement", () => {
  it("offers one button per row the track holds slots for", () => {
    const buttons = mountSwitcher().findAll(".arr-opt");
    expect(buttons).toHaveLength(2);
    expect(buttons.map((b) => b.find(".arr-rank").text())).toEqual(["#1", "#2"]);
  });

  it("emits the INDEX, which is what the track selects by", () => {
    // Not the rank: an anchored row spliced in past the cap makes the two diverge, and the store
    // indexes into `arrangements.listed`.
    const switcher = mountSwitcher({ arrangements: [arrangement(0, 60), arrangement(36, 1)] });
    switcher.findAll(".arr-opt")[1]!.trigger("click");
    expect(switcher.emitted("select")).toEqual([[1]]);
  });

  it("renders nothing at all when there is no arrangement to offer", () => {
    const empty = mountSwitcher({ arrangements: [] });
    expect(empty.find(".arr-row").exists()).toBe(false);
    expect(empty.find(".arr-notes").exists()).toBe(false);
  });

  it("⛔ puts the SWITCH and the notes at the ROOT, with nothing wrapping them", () => {
    // `app.css` places `.arr-switch` at column 2 / row 2 and `.arr-notes` at row 3 of the page grid.
    // A wrapping <div> would make them a grid of one and silently drop both placements.
    const switcher = mountSwitcher();
    const host = switcher.find(".arr-switch").element;
    const notes = switcher.find(".arr-notes").element;
    expect(notes.parentElement).toBe(host.parentElement);
    // …and that shared parent belongs to the harness, not to this component: an empty class name
    // is the mount host. Any class here would be a wrapper this component rendered.
    expect(host.parentElement?.className).toBe("");
  });

  it("⛔ and the ROW sits inside the switch, where the grid places it", () => {
    // Nothing places `.arr-row` in the grid itself. At the root it auto-flowed into the 260 px anchor
    // gutter and the buttons stacked down the left of the page — found only by rendering the page.
    const switcher = mountSwitcher();
    expect(switcher.find(".arr-row").element.parentElement?.classList.contains("arr-switch")).toBe(true);
  });
});

describe("⛔ two marks, not one", () => {
  it("separates `this is drawn` from `this is yours`", () => {
    // A manual pick overriding the anchor is exactly when a reader has to see both.
    const switcher = mountSwitcher({ selectedIndex: 1, anchorRanks: [0], anchorGenomeName: "SAMEA1" });
    const drawn = switcher.findAll(".arr-opt").filter((b) => b.classes("on"));
    const anchored = switcher.findAll(".arr-opt").filter((b) => b.classes("anchored"));
    expect(drawn[0]!.find(".arr-rank").text()).toBe("#2");
    expect(anchored[0]!.find(".arr-rank").text()).toBe("#1");
    expect(switcher.findAll(".arr-anch-mark")).toHaveLength(1);
  });

  it("marks the drawn button for assistive technology too", () => {
    const switcher = mountSwitcher({ selectedIndex: 1 });
    expect(switcher.findAll(".arr-opt").map((b) => b.attributes("aria-pressed"))).toEqual([
      "false",
      "true",
    ]);
  });
});

describe("⚠ the sentence counts EVERY arrangement; the row draws a few", () => {
  it("names the total, not the number of buttons", () => {
    const head = mountSwitcher({ total: 84 }).find(".arr-head").text();
    expect(head).toContain("sits in 84 neighbourhoods across 97 genomes");
  });

  it("⛔ takes coverage over what is DRAWN, so the line qualifies the buttons", () => {
    // Summing every arrangement would print "100% of its genes" at every locus — true, and useless.
    expect(mountSwitcher({ total: 84 }).find(".arr-head").text()).toContain(
      "The 2 here account for 90% of its genes",
    );
  });

  it("agrees with itself in the singular", () => {
    const switcher = mountSwitcher({ arrangements: [arrangement(0, 60)], total: 84 });
    expect(switcher.find(".arr-head").text()).toContain("The 1 here accounts for 60% of its genes");
  });
});

describe("the single-arrangement locus", () => {
  it("says so in words and offers no buttons to press", () => {
    const switcher = mountSwitcher({ arrangements: [arrangement(0, 97)], total: 1 });
    expect(switcher.findAll(".arr-opt")).toHaveLength(0);
    expect(switcher.find(".arr-only").text()).toBe(
      "All 97 genomes put the same genes around this locus — one arrangement.",
    );
  });

  it("⚠ still carries the anchor line — it is the shape an uncarried locus usually has", () => {
    const switcher = mountSwitcher({
      arrangements: [arrangement(0, 97)],
      total: 1,
      anchorGenomeName: "SAMEA1",
      anchorRanks: [],
      membershipIsComplete: true,
      projectedCopies: null,
    });
    expect(switcher.find(".arr-anchored").text()).toContain("has no gene at this locus");
  });
});

describe("⛔ the anchor line says one of two DIFFERENT things, and only one is ever true", () => {
  it("names the genome plainly when it carries an arrangement here", () => {
    const line = mountSwitcher({ anchorGenomeName: "SAMEA1", anchorRanks: [0] }).find(".arr-anchored");
    expect(line.text()).toBe("Anchored to SAMEA1");
    expect(line.classes()).not.toContain("muted");
  });

  it("says `no gene at this locus` ONLY where every genome present reaches an arrangement", () => {
    const line = mountSwitcher({
      anchorGenomeName: "SAMEA1",
      anchorRanks: [],
      membershipIsComplete: true,
      projectedCopies: null,
    }).find(".arr-anchored");
    expect(line.text()).toContain("has no gene at this locus");
    expect(line.classes()).toContain("muted");
  });

  it("⛔ says `no recorded neighbourhood` where it does not — at 6.26 % of ecoli loci", () => {
    // `coords` is an inner join in the export, so a gene with no coordinates never reaches a
    // window: its genome is counted present and sits in no arrangement. Saying "has no gene here"
    // there is simply false.
    const line = mountSwitcher({
      anchorGenomeName: "SAMEA1",
      anchorRanks: [],
      membershipIsComplete: false,
      projectedCopies: null,
    }).find(".arr-anchored");
    expect(line.text()).toContain("has no recorded neighbourhood at this locus");
    expect(line.text()).not.toContain("has no gene at this locus");
  });

  it("prints no anchor line at all when nothing is anchored", () => {
    expect(mountSwitcher().find(".arr-anchored").exists()).toBe(false);
  });
});

describe("↺ an inverted row", () => {
  it("is badged and explained, and the badge names the focal gene", () => {
    const switcher = mountSwitcher({
      arrangements: [
        arrangement(0, 60),
        arrangement(1, 30, {
          is_recorded_reverse_complement: true,
          slots: slotsFrom([...NEIGHBOURS].reverse()),
        }),
      ],
    });
    const badge = switcher.find(".arr-inv");
    expect(badge.exists()).toBe(true);
    expect(badge.attributes("title")).toContain("rfaL inverted relative to it");
    expect(switcher.findAll(".arr-opt")[1]!.classes()).toContain("flip");
    expect(switcher.findAll(".arr-diff")[1]!.text()).toBe("inverted · same neighbours");
  });

  it("says so in the button's own tooltip, where the counts are", () => {
    const switcher = mountSwitcher({
      arrangements: [arrangement(0, 60), arrangement(1, 30, { is_recorded_reverse_complement: true })],
    });
    expect(switcher.findAll(".arr-opt")[1]!.attributes("title")).toBe(
      "30 of 100 member genes, in 30 genomes — displayed reverse-complemented",
    );
  });
});

/**
 * ⭐ **Under a GROUP anchor** ("Anchor to species:", David 2026-12-10): the buttons are ordered by the
 * group's genome count, filled with a hard-edged diagonal of area = the group's share, and described
 * against the GROUP's commonest. Every expected value below is written out, never read back from the
 * component.
 */
describe("⭐ a group anchor orders, fills and re-bases the buttons", () => {
  const KP: GroupAnchor = {
    axis: "species",
    key: "kp",
    label: "Klebsiella pneumoniae",
    catalogue_genome_count: 3_000,
    locus_genome_count: 2_900,
  };

  /** Rank 0 is the catalogue's commonest; rank 3 holds the most K. pneumoniae. Neighbours differ at A-5. */
  const GROUPED: Arrangement[] = [
    arrangement(0, 60, { genome_count: 500, group_genome_count: 100 }),
    arrangement(1, 30, { genome_count: 200, group_genome_count: 50, slots: slotsFrom(["90", ...NEIGHBOURS.slice(1)]) }),
    arrangement(3, 20, { genome_count: 412, group_genome_count: 380, slots: slotsFrom(["99", ...NEIGHBOURS.slice(1)]) }),
    arrangement(5, 5, { genome_count: 50, group_genome_count: 50, slots: slotsFrom(["99", ...NEIGHBOURS.slice(1)]) }),
  ];

  function grouped(props: Partial<InstanceType<typeof ArrangementSwitcher>["$props"]> = {}) {
    return mountSwitcher({ arrangements: GROUPED, total: 9, groupAnchor: KP, groupName: "K. pneumoniae", ...props });
  }

  /** The stop the inline gradient was drawn at, as a fraction. */
  function stopOf(button: ReturnType<ReturnType<typeof grouped>["find"]>): number {
    const image = (button.element as HTMLElement).style.backgroundImage;
    const match = /var\(--group-fill\) ([\d.]+)%, transparent ([\d.]+)%/.exec(image);
    if (match === null) throw new Error(`no hard-edged group fill in ${JSON.stringify(image)}`);
    // ⛔ A hard edge: the coloured stop and the transparent one sit at the SAME position.
    expect(match[1]).toBe(match[2]);
    return Number(match[1]) / 100;
  }

  /** The area a `to top right` fill to stop t covers — the closed form, written here independently. */
  function areaOf(t: number): number {
    return t <= 0.5 ? 2 * t * t : 1 - 2 * (1 - t) * (1 - t);
  }

  it("⭐ orders the buttons by the group's genome count, then rank — not by the catalogue's rank", () => {
    const ranks = grouped().findAll(".arr-rank").map((rank) => rank.text());
    // 380 > 100 > 50 = 50, the tie broken by rank (#2 before #6).
    expect(ranks).toEqual(["#4", "#1", "#2", "#6"]);
  });

  it("⛔ still emits the row's INDEX in `arrangements`, which the track selects by — not its place on screen", async () => {
    const switcher = grouped();
    await switcher.findAll(".arr-opt")[0]!.trigger("click");
    // The first button on screen is rank 3, the THIRD row of the prop.
    expect(switcher.emitted("select")).toEqual([[2]]);
  });

  it("marks the drawn button by index whatever order it is shown in", () => {
    const switcher = grouped({ selectedIndex: 2 });
    const on = switcher.findAll(".arr-opt").filter((button) => button.classes("on"));
    expect(on.map((button) => button.find(".arr-rank").text())).toEqual(["#4"]);
  });

  it.each([
    [0, 0],
    [25, 0.25],
    [50, 0.5],
    [80, 0.8],
    [100, 1],
    [380, 380 / 412],
  ])("⛔ %s of the neighbourhood's genomes → a fill whose AREA is %s", (groupCount, share) => {
    const genomeCount = groupCount === 380 ? 412 : 100;
    const switcher = mountSwitcher({
      arrangements: [arrangement(0, 60, { genome_count: genomeCount, group_genome_count: groupCount })],
      total: 4,
      groupAnchor: KP,
      groupName: "K. pneumoniae",
    });
    const t = stopOf(switcher.find(".arr-opt"));
    expect(areaOf(t)).toBeCloseTo(share, 4);
  });

  it("⛔ a share of ZERO is still drawn — as no fill — and still stated, never skipped as falsy", () => {
    const switcher = mountSwitcher({
      arrangements: [arrangement(0, 60, { genome_count: 12, group_genome_count: 0 }), arrangement(1, 30)],
      total: 4,
      groupAnchor: KP,
      groupName: "K. pneumoniae",
    });
    const button = switcher.findAll(".arr-opt").find((b) => b.find(".arr-rank").text() === "#1")!;
    expect(stopOf(button)).toBe(0);
    expect(button.attributes("title")).toContain("0 of 12 genomes in this neighbourhood are K. pneumoniae");
  });

  it("⭐ the tooltip says what the fill is, over the NEIGHBOURHOOD's genomes", () => {
    const first = grouped().findAll(".arr-opt")[0]!;
    expect(first.attributes("title")).toContain("380 of 412 genomes in this neighbourhood are K. pneumoniae");
    // …beside what it always said.
    expect(first.attributes("title")).toContain("20 of 100 member genes, in 412 genomes");
  });

  it("⛔ the difference line is read against the GROUP's commonest, which is labelled as the group's", () => {
    const switcher = grouped();
    const byRank = Object.fromEntries(
      switcher.findAll(".arr-opt").map((b) => [b.find(".arr-rank").text(), b.find(".arr-diff").text()]),
    );
    expect(byRank["#4"]).toBe("commonest in K. pneumoniae");
    // Rank 1 is the CATALOGUE's commonest, and is now described against rank 4 rather than called commonest.
    expect(byRank["#1"]).toBe("differs at A-5");
    expect(byRank["#6"]).toBe("same neighbours");
    expect(Object.values(byRank)).not.toContain("commonest arrangement");
  });

  it("⭐ names the group with its denominator under the buttons", () => {
    const line = grouped().find(".arr-group-line");
    expect(line.text()).toBe(
      "Ordered for K. pneumoniae: 2,900 of its 3,000 genomes carry this locus. " +
        "Each neighbourhood's shading is the share of its genomes that are K. pneumoniae.",
    );
    expect(line.classes()).not.toContain("muted");
  });

  it("⛔ says so when NONE of the group is here — and then the base is the catalogue's again", () => {
    const switcher = mountSwitcher({
      arrangements: [
        arrangement(0, 60, { group_genome_count: 0 }),
        arrangement(1, 30, { group_genome_count: 0, slots: slotsFrom(["90", ...NEIGHBOURS.slice(1)]) }),
      ],
      total: 4,
      groupAnchor: { ...KP, locus_genome_count: 0 },
      groupName: "K. pneumoniae",
    });
    const line = switcher.find(".arr-group-line");
    expect(line.text()).toBe(
      "None of K. pneumoniae's 3,000 genomes carries this locus — the neighbourhoods are in the catalogue's order.",
    );
    expect(line.classes()).toContain("muted");
    expect(switcher.findAll(".arr-diff").map((d) => d.text())).toEqual(["commonest arrangement", "differs at A-5"]);
  });

  it("⛔ and a muted line is a CAPTION of the buttons, not a footer note: the notes row's full width, centred", () => {
    // `.muted` is also the footer-notes class, capped at 72ch. On the rendered genus page (2026-12-11) that cap boxed
    // this line at the LEFT of the notes row, wrapped and off-centre from the buttons — and the anchor's muted line
    // with it. jsdom loads no stylesheet, so this pins the RULE that lifts the cap, and that BOTH muted lines this
    // component writes sit where that rule reaches them.
    const switcher = mountSwitcher({
      arrangements: [arrangement(0, 60, { group_genome_count: 0 }), arrangement(1, 30, { group_genome_count: 0 })],
      total: 4,
      groupAnchor: { ...KP, locus_genome_count: 0 },
      groupName: "K. pneumoniae",
      anchorGenomeName: "SAMEA1",
      anchorRanks: [],
      membershipIsComplete: true,
      projectedCopies: null,
    });
    const muted = switcher.findAll(".muted");
    expect(muted.map((line) => line.classes().find((name) => name !== "muted"))).toEqual([
      "arr-group-line",
      "arr-anchored",
    ]);
    for (const line of muted) expect(line.element.closest(".arr-notes")).not.toBeNull();
    // ⚠ From the project root, not `import.meta.url` — under jsdom that is an http URL (`shell.test.ts`).
    const css = readFileSync(resolve(process.cwd(), "src/styles/app.css"), "utf8");
    expect(css).toMatch(/\.arr-notes \.muted \{\s*max-width: none;/);
  });

  describe("⛔ an anchored genome with nothing here: the line names what the track DRAWS instead", () => {
    // `trackDisplayStore.defaultArrangementIndex` draws the GROUP's commonest here (`groupAnchorStore.test`), so
    // "the most common neighbourhood is shown instead" would name an arrangement that is not on the track.
    it("a member genome with no gene here", () => {
      const text = grouped({ anchorGenomeName: "SAMEA1", anchorRanks: [], membershipIsComplete: true, selectedIndex: 2 })
        .find(".arr-anchored").text();
      expect(text).toBe("SAMEA1 has no gene at this locus — the commonest neighbourhood among K. pneumoniae is shown instead");
    });

    it("a member genome with no recorded neighbourhood here", () => {
      const text = grouped({ anchorGenomeName: "SAMEA1", anchorRanks: [], membershipIsComplete: false, selectedIndex: 2 })
        .find(".arr-anchored").text();
      expect(text).toBe(
        "SAMEA1 has no recorded neighbourhood at this locus — the commonest among K. pneumoniae is shown instead",
      );
    });

    it("a PLACED genome with no gene placed here", () => {
      const text = grouped({ anchorGenomeName: "MY-1", anchorRanks: [], projectedCopies: [], selectedIndex: 2 })
        .find(".arr-anchored").text();
      expect(text).toBe("MY-1 has no gene placed at this locus — the commonest neighbourhood among K. pneumoniae is shown instead");
    });

    it("⚠ and the catalogue's commonest where NONE of the group is here — which is then what is drawn", () => {
      const text = mountSwitcher({
        arrangements: [arrangement(0, 60, { group_genome_count: 0 }), arrangement(1, 30, { group_genome_count: 0 })],
        total: 4,
        groupAnchor: { ...KP, locus_genome_count: 0 },
        groupName: "K. pneumoniae",
        anchorGenomeName: "SAMEA1",
        anchorRanks: [],
        membershipIsComplete: true,
      }).find(".arr-anchored").text();
      expect(text).toBe("SAMEA1 has no gene at this locus — the most common neighbourhood is shown instead");
    });
  });

  describe("⛔ a single-arrangement locus has no buttons, so the group's share is said in WORDS", () => {
    function single(groupAnchor: GroupAnchor) {
      return mountSwitcher({
        locus: locus(100, 3_100),
        arrangements: [arrangement(0, 97, { genome_count: 3_050, group_genome_count: 2_880 })],
        total: 1,
        groupAnchor,
        groupName: "K. pneumoniae",
      });
    }

    it("over the genomes carrying this locus — never about shading no button shows", () => {
      const switcher = single(KP);
      expect(switcher.findAll(".arr-opt")).toHaveLength(0);
      const line = switcher.find(".arr-group-line");
      // ⭐ `locus_genome_count` of `locus.genome_count`: one population, the genomes with a gene here — NOT the one
      // arrangement's 2,880 of 3,050, which leaves out the genomes present here with no recorded neighbourhood.
      expect(line.text()).toBe("2,900 of the 3,100 genomes carrying this locus are K. pneumoniae.");
      expect(line.text()).not.toMatch(/shading|Ordered for/);
      expect(line.classes()).not.toContain("muted");
    });

    it("and says so, muted, when none of the group is here", () => {
      const line = single({ ...KP, locus_genome_count: 0 }).find(".arr-group-line");
      expect(line.text()).toBe("None of K. pneumoniae's 3,000 genomes carries this locus.");
      expect(line.classes()).toContain("muted");
    });
  });

  it("⭐ the genome anchor coexists: its ⚓ stays on ITS arrangement, wherever the group puts it", () => {
    const switcher = grouped({ anchorRanks: [5], anchorGenomeName: "SAMEA1", selectedIndex: 3 });
    const anchored = switcher.findAll(".arr-opt").filter((b) => b.classes("anchored"));
    expect(anchored.map((b) => b.find(".arr-rank").text())).toEqual(["#6"]);
    expect(anchored[0]!.classes()).toContain("on");
    expect(switcher.find(".arr-anchored").text()).toBe("Anchored to SAMEA1");
    expect(switcher.find(".arr-group-line").exists()).toBe(true);
  });

  it("⛔ with NO group: no fill, no group line, catalogue order — exactly as before", () => {
    const switcher = mountSwitcher({ arrangements: GROUPED.map((a) => ({ ...a, group_genome_count: null })), total: 9 });
    expect(switcher.findAll(".arr-rank").map((rank) => rank.text())).toEqual(["#1", "#2", "#4", "#6"]);
    expect(switcher.findAll(".arr-opt").every((b) => (b.element as HTMLElement).style.backgroundImage === "")).toBe(true);
    expect(switcher.find(".arr-group-line").exists()).toBe(false);
    expect(switcher.findAll(".arr-diff")[0]!.text()).toBe("commonest arrangement");
  });
});
