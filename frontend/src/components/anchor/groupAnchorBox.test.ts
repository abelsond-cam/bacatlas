/**
 * @vitest-environment jsdom
 */
/**
 * ⭐ **"Anchor to species:"** — the group control at the top of the "Anchor to:" gutter (David, 2026-12-10).
 *
 * Pinned on what it exists to get right: it is REMOVED (not disabled) on a catalogue whose shell names no
 * axis; its legend comes from the AXIS, never a hard-wired "species"; its first option is the off switch;
 * its options name each group short (`K. pneumoniae — 1,234 genomes`); it sits ABOVE the genome question;
 * and choosing a group re-asks for the locus on screen WITH `?group=` and re-orders the buttons.
 *
 * ⚠ jsdom sees no layout — whether the gutter still centres on the option row with a third control in
 * it needs a screenshot beside the page.
 */
import { flushPromises, mount } from "@vue/test-utils";
import { createPinia, setActivePinia } from "pinia";
import { beforeEach, describe, expect, it, vi } from "vitest";
import { nextTick } from "vue";

import { success } from "@/api/result";
import { asCatalogueKey } from "@/api/types";
import type { Arrangement, GroupAnchor, GroupAxisMenu, Locus, LocusDetailResponse } from "@/api/types";
import GroupAnchorBox from "@/components/anchor/GroupAnchorBox.vue";
import TrackPanel from "@/components/layout/TrackPanel.vue";
import { SIGNED_OFFSETS } from "@/lib/slotSpaces";
import { useGroupAnchorStore } from "@/stores/groupAnchorStore";
import { useLocusNavigationStore } from "@/stores/locusNavigationStore";

const fetchLocus = vi.hoisted(() => vi.fn());
// ⚠ A PARTIAL mock: `anchorQuery` and `groupQuery` stay real — they are where the anchors become
// query parameters, and a stub would assert that the stub agrees with itself.
vi.mock("@/api/client", async (importOriginal) => ({
  ...(await importOriginal<typeof import("@/api/client")>()),
  fetchLocus,
}));

/** The genus shell's menu, in the server's display order (genome count desc). */
const SPECIES_MENU: GroupAxisMenu = {
  axis: "species",
  groups: [
    { key: "kp", label: "Klebsiella pneumoniae", genome_count: 3_120 },
    { key: "kvv", label: "Klebsiella variicola subsp. variicola", genome_count: 640 },
    { key: "kaf", label: "Klebsiella africana", genome_count: 1 },
  ],
};

beforeEach(() => {
  setActivePinia(createPinia());
  fetchLocus.mockReset();
});

describe("⛔ removed, not disabled, where the catalogue has no group axis", () => {
  it("renders nothing at all before a shell has named an axis", () => {
    const box = mount(GroupAnchorBox);
    expect(box.find("select").exists()).toBe(false);
    expect(box.text()).toBe("");
  });

  it("renders nothing for a shell whose `group_axis` is null", () => {
    useGroupAnchorStore().setMenu(null, "Pseudomonas aeruginosa");
    expect(mount(GroupAnchorBox).find("select").exists()).toBe(false);
  });

  it("⭐ appears as soon as the shell names an axis and its groups", () => {
    useGroupAnchorStore().setMenu(SPECIES_MENU, "Klebsiella");
    expect(mount(GroupAnchorBox).find("select#group-anchor").exists()).toBe(true);
  });
});

describe("⭐ named by the AXIS, and listing each group short", () => {
  it.each([
    ["species", "Anchor to species:"],
    ["sublineage", "Anchor to sublineage:"],
    ["st", "Anchor to ST:"],
    ["genus", "Anchor to genus:"],
  ])("axis %s → %s", (axis, legend) => {
    useGroupAnchorStore().setMenu({ ...SPECIES_MENU, axis }, "Klebsiella");
    expect(mount(GroupAnchorBox).find(".legend").text()).toBe(legend);
  });

  it("⭐ offers `all genomes` FIRST — the off switch — then every group in the shell's order", () => {
    useGroupAnchorStore().setMenu(SPECIES_MENU, "Klebsiella");
    const options = mount(GroupAnchorBox).findAll("option");
    expect(options.map((option) => option.text())).toEqual([
      "all genomes",
      "K. pneumoniae — 3,120 genomes",
      "K. variicola subsp. variicola — 640 genomes",
      "K. africana — 1 genome",
    ]);
    expect(options[0]!.attributes("value")).toBe("");
    expect(options.slice(1).map((option) => option.attributes("value"))).toEqual(["kp", "kvv", "kaf"]);
  });

  it("puts the full name in each option's title, since the text abbreviates it", () => {
    useGroupAnchorStore().setMenu(SPECIES_MENU, "Klebsiella");
    expect(mount(GroupAnchorBox).findAll("option")[1]!.attributes("title")).toBe("Klebsiella pneumoniae");
  });
});

describe("choosing", () => {
  it("anchors the group the reader picked, and `all genomes` releases it", async () => {
    const store = useGroupAnchorStore();
    store.setMenu(SPECIES_MENU, "Klebsiella");
    const box = mount(GroupAnchorBox);
    await box.find("select").setValue("kvv");
    expect(store.groupKey).toBe("kvv");
    expect(box.find(".group-anchor").classes()).toContain("on");
    await box.find("select").setValue("");
    expect(store.groupKey).toBeNull();
  });

  it("⚠ refuses a key the menu does not hold rather than sending it as a guess", () => {
    const store = useGroupAnchorStore();
    store.setMenu(SPECIES_MENU, "Klebsiella");
    store.setGroup("kp");
    store.setGroup("not-a-species");
    expect(store.groupKey).toBe("kp");
  });

  it("⛔ a new menu releases a selection it does not hold — group keys are private to a catalogue", () => {
    const store = useGroupAnchorStore();
    store.setMenu(SPECIES_MENU, "Klebsiella");
    store.setGroup("kp");
    store.setMenu({ axis: "sublineage", groups: [{ key: "SL258", label: "SL258", genome_count: 9 }] }, "Klebsiella pneumoniae");
    expect(store.groupKey).toBeNull();
  });
});

// ── the gutter, and the round trip a choice makes ─────────────────────────────────────────────────

const KP: GroupAnchor = {
  axis: "species", key: "kp", label: "Klebsiella pneumoniae", catalogue_genome_count: 3_120, locus_genome_count: 3_000,
};

function arrangement(rank: number, genomes: number, groupCount: number | null): Arrangement {
  return {
    rank,
    gene_count: genomes,
    genome_count: genomes,
    group_genome_count: groupCount,
    is_recorded_reverse_complement: false,
    slots: SIGNED_OFFSETS.map((signed_offset, position) => ({
      signed_offset,
      locus: `n${position}`,
      absence_reason: null,
      same_strand: true,
    })),
  };
}

function detail(group: GroupAnchor | null): LocusDetailResponse {
  const counts = group === null ? [null, null] : [200, 2_800];
  return {
    locus: { label: "77", display_name: "wzi", gene_count: 5_000, genome_count: 5_000 } as Locus,
    annotations: {},
    uniref50_families: [],
    arrangements: {
      listed: [arrangement(0, 4_000, counts[0]!), arrangement(1, 1_000, counts[1]!)],
      total: 2,
      arrangements_not_listed: 0,
      members_in_arrangements_not_listed: 0,
      members_without_a_neighbourhood: 0,
      membership_is_complete: true,
    },
    anchor: { is_anchored: false, arrangement_ranks: [], kind: null, projected_copies: [] },
    offsets: [],
    intergenic_gaps: [],
    pfam_reference: {},
    neighbour_display_rows: [],
    resolved_neighbour_count: 0,
    group_anchor: group,
  };
}

async function panelOnALocus(menu: GroupAxisMenu | null) {
  const navigation = useLocusNavigationStore();
  navigation.setCatalogue(asCatalogueKey("klebsiella-5k"));
  useGroupAnchorStore().setMenu(menu, "Klebsiella");
  fetchLocus.mockResolvedValueOnce(success(detail(null)));
  await navigation.navigateTo("77");
  const panel = mount(TrackPanel, {
    props: { catalogueKey: asCatalogueKey("klebsiella-5k"), speciesKey: "klebsiella", collectionGenomeCount: 5_138, landingLocus: "77" },
    global: { stubs: { GeneTrack: true, OwnGenomesBox: true, AnchorGenomeBox: true, BandKey: true } },
  });
  await nextTick();
  return { panel, navigation };
}

describe("⭐ the TOP row of the “Anchor to:” gutter", () => {
  it("sits above the genome question, which keeps its own header", async () => {
    const { panel } = await panelOnALocus(SPECIES_MENU);
    const gutter = panel.find(".arr-gutter").element;
    expect(gutter.firstElementChild?.classList.contains("group-anchor")).toBe(true);
    const legends = panel.findAll(".arr-gutter .legend").map((legend) => legend.text());
    expect(legends).toEqual(["Anchor to species:", "Anchor to:"]);
  });

  it("⛔ is absent from the gutter on a catalogue with no axis, which starts with “Anchor to:” as before", async () => {
    const { panel } = await panelOnALocus(null);
    expect(panel.find(".group-anchor").exists()).toBe(false);
    expect(panel.find(".arr-gutter").element.firstElementChild?.textContent).toBe("Anchor to:");
  });

  it("⭐ choosing a species re-asks for the locus on screen WITH the group, and the buttons re-order", async () => {
    const { panel } = await panelOnALocus(SPECIES_MENU);
    expect(panel.findAll(".arr-rank").map((rank) => rank.text())).toEqual(["#1", "#2"]);

    fetchLocus.mockResolvedValueOnce(success(detail(KP)));
    await panel.find("select#group-anchor").setValue("kp");
    await flushPromises();
    await nextTick();

    expect(fetchLocus).toHaveBeenLastCalledWith(
      "klebsiella-5k",
      "77",
      expect.objectContaining({ groupKey: "kp" }),
    );
    // 2,800 of rank 1's genomes are K. pneumoniae against 200 of rank 0's, so #2 now comes first —
    // and is drawn, because no genome is anchored to say otherwise.
    expect(panel.findAll(".arr-rank").map((rank) => rank.text())).toEqual(["#2", "#1"]);
    expect(panel.find(".arr-opt.on .arr-rank").text()).toBe("#2");
    expect(panel.find(".arr-group-line").text()).toContain("Ordered for K. pneumoniae: 3,000 of its 3,120 genomes");
  });
});
