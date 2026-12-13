<script setup lang="ts">
/**
 * ⭐ How long 1,000 bases is on the track as drawn (David, 2026-12-13): a bracket at the right end of
 * the panel's heading row, as wide as 1,000 bases at the locus's own scale, with "1,000 bases" written
 * UNDER it so it reads as a scale bar (David, 2026-12-13: "put 1,000 bases (leave 333 aa off) and put it
 * underneath the bar"). The amino-acid length is in the tip only.
 *
 * The track is no longer at one fixed scale. Each locus is fitted so its widest listed neighbourhood
 * fits the page (`lib/trackScale.ts`), so two loci draw a 1 kb gene at different widths, and without
 * this bar a reader comparing them would read a zoom as a length.
 *
 * ⛔ The width is INLINE, like every width on the track: jsdom loads no stylesheet, and a width in
 * CSS is one no test can see. It is rounded exactly as a gene's width is, so the bar and a 1,000-base
 * gene drawn beside it are the same number of pixels.
 */
import { computed } from "vue";

const props = defineProps<{
  /** The scale the track is drawn at, from `trackDisplayStore.bpPerPx`. */
  bpPerPx: number;
}>();

/** The length the bar stands for. 1,000 bases is 333 amino acids, to the nearest whole residue (the tip says so). */
const BAR_BASES = 1000;

const widthPx = computed(() => Math.round(BAR_BASES / props.bpPerPx));

const tip = computed(
  () =>
    `The bar is 1,000 bases (333 amino acids). This locus is drawn at ${props.bpPerPx.toFixed(1)} bases ` +
    "per pixel, chosen so the widest neighbourhood listed here fits the page. Every neighbourhood at this " +
    "locus is drawn at the same scale.",
);
</script>

<template>
  <div
    class="track-scale"
    role="img"
    :aria-label="`Scale: the bar is 1,000 bases, at ${bpPerPx.toFixed(1)} bases per pixel`"
    :data-tip="tip"
  >
    <span class="track-scale-rule" :style="{ width: `${widthPx}px` }" />
    <span class="track-scale-text">1,000 bases</span>
  </div>
</template>
