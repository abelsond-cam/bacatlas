/**
 * ⭐ **The group anchor in the stores** — the cache key, the locus fetch, the re-ask on a change, the drawn
 * default, the prefetch and the catalogue switch. Each is a place the group could be dropped silently: the
 * page would then draw an ungrouped response under a control that says a species is anchored.
 */
import { createPinia, setActivePinia } from "pinia";
import { beforeEach, describe, expect, it, vi } from "vitest";
import { nextTick } from "vue";

import { failure, success } from "@/api/result";
import { asCatalogueKey } from "@/api/types";
import type { Arrangement, GroupAnchor, GroupAxisMenu, LocusDetailResponse, SpeciesCatalogueResponse } from "@/api/types";
import { SIGNED_OFFSETS } from "@/lib/slotSpaces";

import { useAnchorGenomeStore } from "./anchorGenomeStore";
import { useGroupAnchorStore } from "./groupAnchorStore";
import { locusCacheKey, useLocusDetailCacheStore } from "./locusDetailCacheStore";
import { useLocusNavigationStore } from "./locusNavigationStore";
import { useSpeciesCatalogueStore } from "./speciesCatalogueStore";
import { useTrackDisplayStore } from "./trackDisplayStore";

const fetchLocus = vi.hoisted(() => vi.fn());
const fetchSpeciesCatalogue = vi.hoisted(() => vi.fn());
// ⚠ PARTIAL: `anchorQuery` / `groupQuery` stay real — they are where the anchors become parameters.
vi.mock("@/api/client", async (importOriginal) => ({
  ...(await importOriginal<typeof import("@/api/client")>()),
  fetchLocus,
  fetchSpeciesCatalogue,
}));

const CATALOGUE = asCatalogueKey("klebsiella-5k");
const MENU: GroupAxisMenu = {
  axis: "species",
  groups: [
    { key: "kp", label: "Klebsiella pneumoniae", genome_count: 3_120 },
    { key: "kv", label: "Klebsiella variicola", genome_count: 640 },
  ],
};
const KP: GroupAnchor = {
  axis: "species", key: "kp", label: "Klebsiella pneumoniae", catalogue_genome_count: 3_120, locus_genome_count: 3_000,
};

function arrangement(rank: number, groupCount: number | null): Arrangement {
  return {
    rank,
    gene_count: 10,
    genome_count: 10,
    group_genome_count: groupCount,
    is_recorded_reverse_complement: false,
    slots: SIGNED_OFFSETS.map((signed_offset) => ({
      signed_offset, locus: "x", absence_reason: null, same_strand: true,
    })),
  };
}

function detail(
  label: string,
  group: GroupAnchor | null,
  listed: readonly Arrangement[] = [arrangement(0, null)],
  anchorRanks: readonly number[] = [],
): LocusDetailResponse {
  return {
    locus: { label } as LocusDetailResponse["locus"],
    annotations: {},
    uniref50_families: [],
    arrangements: {
      listed,
      total: listed.length,
      arrangements_not_listed: 0,
      members_in_arrangements_not_listed: 0,
      members_without_a_neighbourhood: 0,
      membership_is_complete: true,
    },
    anchor: { is_anchored: anchorRanks.length > 0, arrangement_ranks: anchorRanks, kind: null, projected_copies: [] },
    offsets: [],
    intergenic_gaps: [],
    pfam_reference: {},
    neighbour_display_rows: [],
    resolved_neighbour_count: 0,
    group_anchor: group,
  };
}

/** A catalogue with the menu loaded, and nothing on screen yet. */
async function openCatalogue() {
  const navigation = useLocusNavigationStore();
  navigation.setCatalogue(CATALOGUE);
  useGroupAnchorStore().setMenu(MENU, "Klebsiella");
  await nextTick();
  return navigation;
}

beforeEach(() => {
  setActivePinia(createPinia());
  fetchLocus.mockReset();
  fetchSpeciesCatalogue.mockReset();
});

describe("⛔ the cache key carries the GROUP", () => {
  it("separates a grouped response from the ungrouped one at the same locus", () => {
    expect(locusCacheKey(CATALOGUE, "77", null, "catalogue", "kp")).not.toBe(locusCacheKey(CATALOGUE, "77", null));
  });

  it("separates two groups", () => {
    expect(locusCacheKey(CATALOGUE, "77", null, "catalogue", "kp")).not.toBe(
      locusCacheKey(CATALOGUE, "77", null, "catalogue", "kv"),
    );
  });

  it("treats `` and null as the same absence, like the genome anchor", () => {
    expect(locusCacheKey(CATALOGUE, "77", null, "catalogue", "")).toBe(locusCacheKey(CATALOGUE, "77", null));
  });

  it("⚠ never reads a group key as a genome anchor of the same spelling", () => {
    expect(locusCacheKey(CATALOGUE, "77", "kp")).not.toBe(locusCacheKey(CATALOGUE, "77", null, "catalogue", "kp"));
  });
});

describe("⭐ the locus fetch and the re-ask", () => {
  it("sends the group with the locus request, beside a genome anchor rather than instead of it", async () => {
    const navigation = await openCatalogue();
    useAnchorGenomeStore().setAnchor("SAMN1");
    useGroupAnchorStore().setGroup("kp");
    await nextTick();
    fetchLocus.mockResolvedValueOnce(success(detail("77", KP)));
    await navigation.navigateTo("77");
    expect(fetchLocus).toHaveBeenLastCalledWith(CATALOGUE, "77", expect.objectContaining({ anchorSampleId: "SAMN1", groupKey: "kp" }));
  });

  it("⭐ choosing a group RE-ASKS for the locus on screen, and releasing it is answered from the cache", async () => {
    const navigation = await openCatalogue();
    fetchLocus.mockResolvedValueOnce(success(detail("77", null)));
    await navigation.navigateTo("77");
    expect(fetchLocus.mock.calls[0]![2]).not.toHaveProperty("groupKey");

    fetchLocus.mockResolvedValueOnce(success(detail("77", KP)));
    useGroupAnchorStore().setGroup("kp");
    await vi.waitFor(() => expect(navigation.drawable?.group_anchor?.key).toBe("kp"));
    expect(fetchLocus).toHaveBeenCalledTimes(2);
    expect(fetchLocus.mock.calls[1]![2]).toMatchObject({ groupKey: "kp" });
    // The trail did not grow: the same locus, re-asked.
    expect(navigation.trail).toEqual(["77"]);

    useGroupAnchorStore().setGroup(null);
    await vi.waitFor(() => expect(navigation.drawable?.group_anchor ?? null).toBeNull());
    expect(fetchLocus).toHaveBeenCalledTimes(2);
  });

  it("⚠ a prefetch carries the group, so a grouped walk finds what it warmed", async () => {
    const navigation = await openCatalogue();
    useGroupAnchorStore().setGroup("kp");
    await nextTick();
    fetchLocus.mockResolvedValueOnce(success(detail("78", KP)));
    useTrackDisplayStore().prefetchNeighbour(CATALOGUE, "78");
    await vi.waitFor(() => expect(useLocusDetailCacheStore().has(locusCacheKey(CATALOGUE, "78", null, "catalogue", "kp"))).toBe(true));
    expect(fetchLocus).toHaveBeenLastCalledWith(CATALOGUE, "78", { groupKey: "kp" });
    await navigation.navigateTo("78");
    expect(fetchLocus).toHaveBeenCalledTimes(1);
  });

  it("⛔ a catalogue switch clears the group AND its menu — the keys belonged to the catalogue left", async () => {
    const navigation = await openCatalogue();
    useGroupAnchorStore().setGroup("kp");
    navigation.setCatalogue(asCatalogueKey("pa-9k"));
    const group = useGroupAnchorStore();
    expect(group.groupKey).toBeNull();
    expect(group.isAvailable).toBe(false);
  });
});

describe("⭐ which arrangement is DRAWN: the genome decides, then the group, then rank 1", () => {
  const LISTED = [arrangement(0, 5), arrangement(1, 9), arrangement(2, 1)];

  it("draws the GROUP's commonest where no genome is anchored", async () => {
    const navigation = await openCatalogue();
    const track = useTrackDisplayStore();
    fetchLocus.mockResolvedValueOnce(success(detail("77", KP, LISTED)));
    await navigation.navigateTo("77");
    await nextTick();
    expect(track.drawnArrangement?.rank).toBe(1);
  });

  it("⛔ draws the anchored GENOME's arrangement over the group's commonest", async () => {
    const navigation = await openCatalogue();
    const track = useTrackDisplayStore();
    fetchLocus.mockResolvedValueOnce(success(detail("77", KP, LISTED, [2])));
    await navigation.navigateTo("77");
    await nextTick();
    expect(track.drawnArrangement?.rank).toBe(2);
  });

  it("⛔ draws the GROUP's commonest where a genome IS anchored but carries no arrangement here", async () => {
    // The case the switcher's "… is shown instead" sentence describes: it must name the group's commonest, not
    // "the most common neighbourhood", because this is what the track draws.
    const navigation = await openCatalogue();
    const track = useTrackDisplayStore();
    useAnchorGenomeStore().setAnchor("SAMN1");
    await nextTick();
    const anchoredNowhere = detail("77", KP, LISTED);
    fetchLocus.mockResolvedValueOnce(
      success({ ...anchoredNowhere, anchor: { ...anchoredNowhere.anchor, is_anchored: true, kind: "catalogue" } }),
    );
    await navigation.navigateTo("77");
    await nextTick();
    expect(track.drawnArrangement?.rank).toBe(1);
  });

  it("draws rank 1 where the group has none of its genomes here", async () => {
    const navigation = await openCatalogue();
    const track = useTrackDisplayStore();
    const none = [arrangement(1, 0), arrangement(0, 0)];
    fetchLocus.mockResolvedValueOnce(success(detail("77", { ...KP, locus_genome_count: 0 }, none)));
    await navigation.navigateTo("77");
    await nextTick();
    expect(track.drawnArrangement?.rank).toBe(0);
  });

  it("⭐ re-derives the drawn arrangement when the group changes on the SAME locus", async () => {
    const navigation = await openCatalogue();
    const track = useTrackDisplayStore();
    fetchLocus.mockResolvedValueOnce(success(detail("77", null, LISTED.map((a) => ({ ...a, group_genome_count: null })))));
    await navigation.navigateTo("77");
    await nextTick();
    expect(track.drawnArrangement?.rank).toBe(0);

    fetchLocus.mockResolvedValueOnce(success(detail("77", KP, LISTED)));
    useGroupAnchorStore().setGroup("kp");
    await vi.waitFor(() => expect(navigation.drawable?.group_anchor?.key).toBe("kp"));
    await nextTick();
    expect(track.drawnArrangement?.rank).toBe(1);
  });
});

describe("the menu rides on the shell", () => {
  function shell(groupAxis: GroupAxisMenu | null): SpeciesCatalogueResponse {
    return {
      species: { key: "klebsiella", scientific_name: "Klebsiella" },
      pangenome: { catalogue_key: CATALOGUE, genome_count: 5_138 },
      group_axis: groupAxis,
    } as unknown as SpeciesCatalogueResponse;
  }

  it("⭐ loading a catalogue sets the axis, the groups and the taxon name the labels are cut by", async () => {
    fetchSpeciesCatalogue.mockResolvedValueOnce(success(shell(MENU)));
    await useSpeciesCatalogueStore().selectCatalogue(CATALOGUE);
    const group = useGroupAnchorStore();
    expect(group.axis).toBe("species");
    expect(group.groups.map((entry) => entry.key)).toEqual(["kp", "kv"]);
    expect(group.shortLabel("Klebsiella variicola")).toBe("K. variicola");
  });

  it("⛔ a shell with no axis leaves NO control, and nor does a shell that failed", async () => {
    fetchSpeciesCatalogue.mockResolvedValueOnce(success(shell(null)));
    await useSpeciesCatalogueStore().selectCatalogue(asCatalogueKey("pa-9k"));
    expect(useGroupAnchorStore().isAvailable).toBe(false);

    fetchSpeciesCatalogue.mockResolvedValueOnce(failure("server", "boom", 500));
    await useSpeciesCatalogueStore().selectCatalogue(CATALOGUE);
    expect(useGroupAnchorStore().isAvailable).toBe(false);
  });
});
