/**
 * The GROUP anchor: one group of the catalogue's genomes — a species of a genus catalogue today — that
 * the neighbourhood buttons are ordered and shaded for.
 *
 * ⭐ **Beside the genome anchor, never instead of it.** The genome decides which arrangement is DRAWN;
 * the group decides the buttons' ORDER and their FILL. The two are independent requests on one locus
 * fetch (`anchor=` / `group=`) and independent parts of its cache key, so each lives in its own store and
 * setting one never releases the other — unlike the catalogue and placed genome anchors, which are one
 * anchor and must release each other.
 *
 * ⭐ **Session state, deliberately not in the URL** — the same rule as the genome anchor
 * (`anchorGenomeStore`): an anchor change is not a place, and a history entry per choice would turn Back
 * into an undo. A catalogue switch clears it, because the groups belong to the catalogue.
 *
 * ⚠ **Built around the AXIS.** Nothing here knows the groups are species: the shell names the axis and
 * its groups, and `lib/groupAnchorDisplay` turns the axis into a legend. A species page anchoring on
 * sublineage later is a different shell, not a different store.
 *
 * ⛔ The control is REMOVED, not disabled, while the shell names no axis (`isAvailable` false) — a
 * select that can only ever answer "all genomes" is a choice that does not exist.
 */

import { defineStore } from "pinia";
import { computed, ref, shallowRef } from "vue";

import type { GenomeGroup, GroupAxis, GroupAxisMenu } from "@/api/types";
import { groupAxisLegend, shortGroupLabel } from "@/lib/groupAnchorDisplay";

export const useGroupAnchorStore = defineStore("groupAnchor", () => {
  /** The axis the loaded catalogue anchors on, or `null` for none — and then there is no control. */
  const axis = ref<GroupAxis | null>(null);
  /** The shell's groups, in ITS order (`display_order`). Never re-sorted here. */
  const groups = shallowRef<readonly GenomeGroup[]>([]);
  /**
   * The catalogue's own taxon name (`Klebsiella`), so a group label can be cut to `K. pneumoniae`. Only
   * ever used for display.
   */
  const taxonName = ref<string | null>(null);
  /** The anchored group's KEY — what `?group=` sends — or `null` for "all genomes". */
  const groupKey = ref<string | null>(null);

  const isAvailable = computed(() => axis.value !== null && groups.value.length > 0);
  const selected = computed<GenomeGroup | null>(
    () => groups.value.find((group) => group.key === groupKey.value) ?? null,
  );
  const legend = computed(() => (axis.value === null ? null : groupAxisLegend(axis.value)));

  /** A group label as every place on the page prints it — `K. pneumoniae` on the *Klebsiella* page. */
  function shortLabel(label: string): string {
    return shortGroupLabel(label, taxonName.value);
  }

  /**
   * Called when a catalogue's shell lands: which axis it anchors on, and its groups.
   *
   * ⚠ A selection the new menu does not hold is released — a group key is private to its catalogue, and
   * keeping one the menu cannot show would send a `?group=` the control cannot display or undo.
   */
  function setMenu(menu: GroupAxisMenu | null, nextTaxonName: string | null): void {
    axis.value = menu?.axis ?? null;
    groups.value = menu?.groups ?? [];
    taxonName.value = nextTaxonName;
    if (!groups.value.some((group) => group.key === groupKey.value)) groupKey.value = null;
  }

  /**
   * Absolute, like every setter on the anchor stores: say what it becomes.
   *
   * ⚠ `""` — the select's "all genomes" — is "no group", never a group named the empty string; and a key
   * the menu does not hold is refused (left as it was) rather than sent to the server as a guess.
   */
  function setGroup(nextKey: string | null): void {
    if (!nextKey) {
      groupKey.value = null;
      return;
    }
    if (groups.value.some((group) => group.key === nextKey)) groupKey.value = nextKey;
  }

  /** A catalogue switch: the axis, the menu and the selection all belonged to the catalogue left behind. */
  function clear(): void {
    axis.value = null;
    groups.value = [];
    taxonName.value = null;
    groupKey.value = null;
  }

  return {
    axis,
    groups,
    taxonName,
    groupKey,
    isAvailable,
    selected,
    legend,
    shortLabel,
    setMenu,
    setGroup,
    clear,
  };
});
