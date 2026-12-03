<script setup lang="ts">
/**
 * Anchor the page to one genome: the track draws ITS neighbourhood at every locus instead of the
 * commonest one, and the Sequence tab shows its bases.
 *
 * ⭐ **One anchor, MOUNTED TWICE** — the switcher's gutter and the top of the Sequence tab. Both
 * instances read one store and there is nothing to keep in step.
 *
 * ⭐ **ONE box, typed into, whatever kind of genome it is** (David, 2026-12-02: *"You should be able
 * to type in one place regardless of it being ATB or refseq and auto-resolve the types"*). The box
 * lists nothing until the reader types: at 71,435 genomes a list to scroll is *"completely
 * unusable"*. Each keystroke asks the server for the genomes whose ID contains what was typed, and
 * every row says which kind it is (AllTheBacteria, RefSeq, GenBank) — the reader never picks a list
 * first. This replaces the 2026-10-24 group tabs, which made a reader choose the population before
 * they could search it.
 *
 * ⭐ **And by NAME** (David, the same day: *"lab members only know them by the canonical names"*).
 * The server matches what is typed against each genome's BioSample strain / isolate names too —
 * "MGH78578" finds GCF_000016305.1 — and every row shows its names beside its ID, so a reader sees
 * WHY a row matched. Once chosen, the box goes on saying the name it was found by beside its ID
 * ("GCF_000016305.1 · MGH 78578" — David, 2026-12-03: *"most pp are using the MGH name"*).
 *
 * ⭐ **The search idiom** — input → a list of buttons, ArrowUp/Down/Enter, `mousedown` prevented so
 * blur cannot beat the click, a short close delay on blur. The cursor runs from −1, the "most common
 * arrangement" row, which is ALWAYS first: it is the off switch, and an off switch a reader has to
 * hunt for is one they conclude does not exist.
 *
 * ⛔ **REMOVED, not disabled, when the catalogue cannot answer an anchor** — a control that cannot
 * tell "this genome is not here" from "the page has no idea" must not be offered.
 */
import { storeToRefs } from "pinia";
import { computed, onBeforeUnmount, ref, watch } from "vue";

import { fetchGenomes } from "@/api/client";
import type { Failure } from "@/api/result";
import type { CatalogueKey, GenomeListResponse, GenomeRow } from "@/api/types";
import {
  anchoredGenomeLabel,
  genomeIdLabel,
  genomeKindLabel,
  genomeNamesLabel,
  namesMatchedFirst,
  NO_MATCH_SENTENCE,
  TYPE_TO_SEARCH_SENTENCE,
} from "@/lib/genomeIdentifiers";
import { useAnchorGenomeStore } from "@/stores/anchorGenomeStore";

const props = defineProps<{
  catalogueKey: CatalogueKey | null;
  /** Which mounting this is — it only decides the element ids, never the state. */
  placement: "track" | "sequence";
}>();

/** How many genomes one answer lists before saying it was cut. */
const LIST_LIMIT = 200;
const CLOSE_AFTER_BLUR_MS = 120;
/** ⚠ A short pause before asking, so a typed ID is one request rather than one per character. */
const SEARCH_AFTER_TYPING_MS = 120;

const anchor = useAnchorGenomeStore();
const { sampleId: anchoredSampleId, names: anchoredNames, isAvailable, kind } = storeToRefs(anchor);

/**
 * ⛔ **This box shows only a CATALOGUE anchor.** A genome placed on the model afterwards belongs to
 * the other box — showing its accession here would put it behind the ⚓, which means "one of the
 * modelled genomes", about a genome that is not one.
 */
const sampleId = computed(() => (kind.value === "catalogue" ? anchoredSampleId.value : null));
const isAnchored = computed(() => sampleId.value !== null);
/** What the box shows for the anchored genome — the accession, without an assembly-file stem, and the name it was
 *  found by. */
const anchoredLabel = computed(() =>
  sampleId.value === null ? "" : anchoredGenomeLabel(sampleId.value, anchoredNames.value),
);
/** The box's title: the full ID (the file stem, where there is one) and every name. */
const anchoredTitle = computed(() =>
  sampleId.value === null ? undefined : [sampleId.value, ...anchoredNames.value].join(" · "),
);

const ids = computed(() =>
  props.placement === "track"
    ? { wrap: "anchor-wrap", box: "anchor-genome", results: "anchor-results" }
    : { wrap: "seq-anchor-wrap", box: "seq-anchor-genome", results: "seq-anchor-results" },
);

const box = ref<HTMLInputElement | null>(null);
const text = ref(anchoredLabel.value);
const isOpen = ref(false);
const answer = ref<GenomeListResponse | null>(null);
const failed = ref<Failure | null>(null);
/** −1 is the "most common arrangement" row. */
const cursor = ref(-1);
let issued = 0;
let pending: ReturnType<typeof setTimeout> | null = null;

// ⭐ Either box setting the anchor rewrites BOTH — they read the same store.
watch(anchoredLabel, (next) => {
  text.value = next;
});

/**
 * What the reader is asking for. ⚠ An unedited box holds the CURRENT anchor's label, and that is
 * not a question: it is read as nothing typed yet.
 */
const typed = computed(() => (text.value === anchoredLabel.value ? "" : text.value.trim()));

/** The answer, but only while it answers what is typed NOW — never a late answer to an earlier query. */
const current = computed(() =>
  answer.value !== null && answer.value.query === typed.value ? answer.value : null,
);
/** What the keys act on: the current answer's rows, and nothing while an answer is on its way. */
const hits = computed(() => current.value?.genomes ?? []);
/**
 * What is DRAWN: the last answer's rows stay up while the next is on its way, so the list does not
 * blink empty on every keystroke. ⚠ A click on one still anchors a genome that is in the catalogue;
 * only the keys wait for the current answer (`hits`).
 */
const listed = computed(() => (typed.value === "" ? [] : (answer.value?.genomes ?? [])));
const noMatch = computed(() => current.value !== null && current.value.genomes.length === 0);

function cancelPending(): void {
  if (pending !== null) clearTimeout(pending);
  pending = null;
}

async function search(query: string): Promise<void> {
  const species = props.catalogueKey;
  if (species === null) return;
  const token = ++issued;
  const result = await fetchGenomes(species, query, { limit: LIST_LIMIT });
  if (token !== issued) return;
  if (result.ok) {
    answer.value = result.value;
    failed.value = null;
  } else {
    answer.value = null;
    failed.value = result;
  }
}

/**
 * Ask for what is typed: at once, or after the typing pause. ⛔ Nothing typed asks NOTHING — the
 * box lists no genomes until the reader types, so an empty box never fetches the first 200.
 */
function ask(delay: number): void {
  cancelPending();
  const query = typed.value;
  if (query === "") {
    answer.value = null;
    failed.value = null;
    return;
  }
  if (delay <= 0) {
    void search(query);
    return;
  }
  pending = setTimeout(() => {
    pending = null;
    void search(query);
  }, delay);
}

function open(): void {
  isOpen.value = true;
  cursor.value = -1;
  ask(0);
}

function close(): void {
  cancelPending();
  isOpen.value = false;
  cursor.value = -1;
}

/** ⚠ The names are ordered by what is typed NOW, read before the anchor changes the box's text. */
function choose(genome: GenomeRow | null): void {
  anchor.setAnchor(genome?.sample_id ?? null, "catalogue", genome ? namesMatchedFirst(genome.names, typed.value) : []);
  text.value = anchoredLabel.value;
  close();
  box.value?.blur();
}

function onInput(): void {
  isOpen.value = true;
  cursor.value = -1;
  ask(SEARCH_AFTER_TYPING_MS);
}

function onKeydown(event: KeyboardEvent): void {
  if (event.key === "Escape") {
    close();
    box.value?.blur();
    return;
  }
  const rows = hits.value;
  // ⛔ No hits, or an answer to an earlier query: every key below does nothing. Otherwise Enter on
  // "No matching genome assembly ID" hit the −1 row and CLEARED the reader's anchor — the one thing
  // they were not asking for.
  if (rows.length === 0) return;
  if (event.key === "ArrowDown") {
    cursor.value = cursor.value + 1 >= rows.length ? -1 : cursor.value + 1;
    event.preventDefault();
  } else if (event.key === "ArrowUp") {
    cursor.value = cursor.value <= -1 ? rows.length - 1 : cursor.value - 1;
    event.preventDefault();
  } else if (event.key === "Enter") {
    choose(cursor.value < 0 ? null : (rows[cursor.value] ?? null));
    event.preventDefault();
  }
}

function onBlur(): void {
  setTimeout(() => {
    close();
    // A half-typed query that was never chosen is not an anchor; put back the one that is.
    text.value = anchoredLabel.value;
  }, CLOSE_AFTER_BLUR_MS);
}

onBeforeUnmount(cancelPending);
</script>

<template>
  <div v-if="isAvailable" :id="ids.wrap" class="arr-anchor" :class="{ on: isAnchored, 'seq-anchor': placement === 'sequence' }">
    <label class="arr-anchor-box" :for="ids.box">
      <input
        :id="ids.box"
        ref="box"
        v-model="text"
        type="search"
        autocomplete="off"
        spellcheck="false"
        placeholder="A genome in BacAtlas"
        :title="anchoredTitle"
        :aria-label="placement === 'track' ? 'Anchor the neighbourhood to one genome' : 'Anchor the sequence to one genome'"
        @focus="open"
        @input="onInput"
        @keydown="onKeydown"
        @blur="onBlur"
      />
      <!-- ⚠ U+2693 U+FE0E — the variation selector asks for the TEXT anchor. The bare character can
           draw as a colour emoji, which ignores `color`, and the grey state would never be grey. -->
      <span class="arr-anchor-mark" aria-hidden="true">⚓︎</span>
      <span class="arr-anchor-caret" aria-hidden="true">▾</span>
    </label>
    <!-- ⚠ Clicks stop HERE: the document-level closer dismisses the popover on any outside click,
         and would take this list with it before a click on a row could land. -->
    <div :id="ids.results" class="results anchor-results" @click.stop>
      <template v-if="isOpen">
        <div role="listbox" aria-label="Genomes in this catalogue">
          <button
            type="button"
            class="anchor-hit clear"
            role="option"
            :aria-selected="cursor === -1 ? 'true' : 'false'"
            @mousedown.prevent
            @click="choose(null)"
          >
            most common arrangement
          </button>
          <button
            v-for="(genome, index) in listed"
            :key="genome.sample_id"
            type="button"
            class="anchor-hit"
            role="option"
            :title="[genome.sample_id, ...(genome.names ?? [])].join(' · ')"
            :aria-selected="current !== null && index === cursor ? 'true' : 'false'"
            @mousedown.prevent
            @click="choose(genome)"
          >
            <span class="anchor-id">{{ genomeIdLabel(genome.sample_id) }}</span>
            <span v-if="genome.names?.length" class="anchor-names">{{ genomeNamesLabel(genome.names, typed) }}</span>
            <span class="anchor-kind">{{ genomeKindLabel(genome.sample_id, genome.source_group) }}</span>
            <!-- ⚠ `locus_count` — loci where this genome has a GENE. Per LOCUS. -->
            <span class="anchor-n">{{ genome.locus_count.toLocaleString() }} loci</span>
          </button>
        </div>
        <div v-if="failed !== null" class="hit-none pop-error" role="alert">
          The genome list did not load — {{ failed.detail }}.
        </div>
        <div v-else-if="typed === ''" class="hit-none alt-desc anchor-hint">{{ TYPE_TO_SEARCH_SENTENCE }}</div>
        <div v-else-if="noMatch" class="hit-none anchor-none">{{ NO_MATCH_SENTENCE }}</div>
        <div v-else-if="current !== null && current.truncated" class="hit-none alt-desc">
          {{ current.genomes.length }} of {{ current.matched_genome_count.toLocaleString() }} matching
          genomes — type more of the ID to narrow it.
        </div>
      </template>
    </div>
  </div>
</template>
