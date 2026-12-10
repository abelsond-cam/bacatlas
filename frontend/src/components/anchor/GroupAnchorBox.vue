<script setup lang="ts">
/**
 * Anchor the neighbourhood buttons to one GROUP of the catalogue's genomes — "Anchor to species:" on a
 * genus page (David, 2026-12-10).
 *
 * ⭐ **What it does, and what it does not.** Choosing *K. pneumoniae* re-orders the arrangement buttons
 * so that species' commonest comes first, and fills each with the share of its genomes that are
 * *K. pneumoniae*. It does NOT choose which arrangement is drawn when a genome is anchored: the genome
 * decides that, and the two coexist (`groupAnchorStore`).
 *
 * ⭐ **The top row of the "Anchor to:" gutter, and named by its AXIS** — "Anchor to species:" today,
 * "Anchor to sublineage:" / "Anchor to ST:" on a species page and "Anchor to genus:" on a family page
 * later, through this same control. Nothing here assumes the groups are species.
 *
 * ⚠ A plain `<select>`, not the genome box's type-to-search: a genus has 14 species, not 71,435 genomes,
 * and a list that fits on screen is read rather than searched. The FIRST option is "all genomes" — the off
 * switch, first for the reason the genome box puts "most common arrangement" first: an off switch a
 * reader has to hunt for is one they conclude does not exist.
 *
 * ⛔ **REMOVED, not disabled, when the shell names no axis** — a control that can only ever answer "all
 * genomes" offers a choice that does not exist.
 */
import { storeToRefs } from "pinia";

import { groupOptionText } from "@/lib/groupAnchorDisplay";
import { useGroupAnchorStore } from "@/stores/groupAnchorStore";

const group = useGroupAnchorStore();
const { groups, groupKey, isAvailable, legend, taxonName, axis } = storeToRefs(group);

function onChange(event: Event): void {
  group.setGroup((event.target as HTMLSelectElement).value || null);
}
</script>

<template>
  <label v-if="isAvailable" class="group-anchor" :class="{ on: groupKey !== null }">
    <span class="legend arr-gutter-head">{{ legend }}</span>
    <select
      id="group-anchor"
      :value="groupKey ?? ''"
      :aria-label="`Order the neighbourhoods by one ${axis}`"
      @change="onChange"
    >
      <option value="">all genomes</option>
      <option v-for="entry in groups" :key="entry.key" :value="entry.key" :title="entry.label">
        {{ groupOptionText(entry.label, entry.genome_count, taxonName) }}
      </option>
    </select>
  </label>
</template>
