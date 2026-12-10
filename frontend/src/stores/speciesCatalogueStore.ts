/**
 * Which species the page is showing, and everything about it that arrives before a locus.
 *
 * ⭐ **A species switch is a navigation, not a filter** (`app.js`, the species picker). One page holds
 * one catalogue: the loci, the anchor genomes and every cache key belong to it, and nothing carries
 * across. So choosing a species resets the navigation store rather than re-filtering it.
 *
 * ⚠ **Three loading states here too, never conflated** — the same rule as the locus view. A species
 * list that failed to load and a deployment with no published species are different claims, and the
 * picker must not make the same face at both.
 */

import { defineStore } from "pinia";
import { computed, ref, shallowRef } from "vue";

import { fetchCatalogues, fetchSpeciesCatalogue, fetchSpeciesList } from "@/api/client";
import type { Failure } from "@/api/result";
import { TAXONOMIC_RANKS } from "@/api/types";
import type {
  CatalogueEntry,
  CatalogueKey,
  SpeciesCatalogueResponse,
  SpeciesListResponse,
  TaxonomicRank,
} from "@/api/types";

import { useAnchorGenomeStore } from "./anchorGenomeStore";
import { useGroupAnchorStore } from "./groupAnchorStore";
import { useLocusNavigationStore } from "./locusNavigationStore";

export type CatalogueLoad<T> =
  | { readonly status: "idle" }
  | { readonly status: "pending" }
  | { readonly status: "ready"; readonly value: T }
  | { readonly status: "failed"; readonly failure: Failure };

export type SpeciesEntry = SpeciesListResponse["species"][number];

/**
 * One option of the taxonomic-level control: the level, and the catalogue choosing it navigates to —
 * that level's first microbe's default. `null` where the level offers nothing to go to.
 */
export interface LevelOption {
  readonly rank: TaxonomicRank;
  readonly catalogueKey: CatalogueKey | null;
}

export const useSpeciesCatalogueStore = defineStore("speciesCatalogue", () => {
  const navigation = useLocusNavigationStore();
  const anchor = useAnchorGenomeStore();
  const group = useGroupAnchorStore();

  const speciesList = shallowRef<CatalogueLoad<readonly SpeciesEntry[]>>({ status: "idle" });
  const catalogues = shallowRef<CatalogueLoad<readonly CatalogueEntry[]>>({ status: "idle" });
  const catalogue = shallowRef<CatalogueLoad<SpeciesCatalogueResponse>>({ status: "idle" });
  /**
   * ⛔ The CATALOGUE being shown — `ecoli-nuna5`, not `ecoli`.
   *
   * It was the species key while a species had one catalogue. Everything that ADDRESSES the
   * server keys on this; anything that asks "which organism is this" must use
   * `current.species.key` instead, because the two stopped being the same string.
   */
  const catalogueKey = ref<CatalogueKey | null>(null);

  /** The loaded catalogue, or `null` — for components that render nothing until it exists. */
  const current = computed<SpeciesCatalogueResponse | null>(() =>
    catalogue.value.status === "ready" ? catalogue.value.value : null,
  );

  /** Every catalogue on offer, or an empty list until they arrive. */
  const offeredCatalogues = computed<readonly CatalogueEntry[]>(() =>
    catalogues.value.status === "ready" ? catalogues.value.value : [],
  );

  /**
   * The catalogues of one species — what the model picker offers beside it.
   *
   * ⚠ Empty until the list loads, and of length one for a species with a single model. The strip
   * hides itself in that case rather than showing a control with nothing to choose.
   */
  const cataloguesForCurrentSpecies = computed<readonly CatalogueEntry[]>(() => {
    const species = current.value?.species.key;
    return species ? offeredCatalogues.value.filter((entry) => entry.species.key === species) : [];
  });

  async function loadCatalogues(): Promise<void> {
    catalogues.value = { status: "pending" };
    const result = await fetchCatalogues();
    catalogues.value = result.ok
      ? { status: "ready", value: result.value.catalogues }
      : { status: "failed", failure: result };
  }

  /** Only the species that serve something are offered as a destination. */
  const publishedSpecies = computed<readonly SpeciesEntry[]>(() =>
    speciesList.value.status === "ready"
      ? speciesList.value.value.filter((entry) => entry.published)
      : [],
  );

  /**
   * ⭐ **The taxonomic levels on offer — the distinct `taxonomic_rank` of the catalogues `GET /catalogues`
   * OFFERS**, broadest first (`TAXONOMIC_RANKS`' order, never arrival order). One level on a server
   * serving only species; `genus` and `species` once a genus catalogue is offered beside them.
   *
   * ⚠ From the catalogues, not from `/species`: a row there can be a species that only exists as a GROUP
   * of a genus catalogue and serves nothing of its own, and a level must never be offered with nothing in it.
   */
  const offeredLevels = computed<readonly TaxonomicRank[]>(() => {
    const present = new Set(offeredCatalogues.value.map((entry) => entry.species.taxonomic_rank));
    return TAXONOMIC_RANKS.filter((rank) => present.has(rank));
  });

  /**
   * ⭐ **The level of the catalogue being shown** — derived, never held: there is no level in the URL, so a
   * link to a genus catalogue opens at the genus level because the catalogue IS one.
   *
   * Read from the catalogue's own `/catalogues` row; a catalogue that is loaded but not offered (staged,
   * reachable by key) has no row there, and its species' `/species` row answers instead. `null` while
   * neither has arrived — and then the microbe list is not filtered at all, rather than emptied.
   */
  const currentLevel = computed<TaxonomicRank | null>(() => {
    const shown = offeredCatalogues.value.find((entry) => entry.key === catalogueKey.value);
    if (shown !== undefined) return shown.species.taxonomic_rank;
    const speciesKey = current.value?.species.key;
    const listed = publishedSpecies.value.find((entry) => entry.key === speciesKey);
    return listed?.taxonomic_rank ?? null;
  });

  /** The microbes the picker lists: the current level's only. Every one while the level is unknown. */
  const speciesAtCurrentLevel = computed<readonly SpeciesEntry[]>(() => {
    const level = currentLevel.value;
    return level === null
      ? publishedSpecies.value
      : publishedSpecies.value.filter((entry) => entry.taxonomic_rank === level);
  });

  /**
   * Where choosing a level goes: **that level's FIRST microbe, at its default catalogue** — the first the
   * microbe list would show once the level is chosen. ⚠ Falls back to the level's first OFFERED catalogue
   * (its default first) if no published `/species` row of that level names one, so a level the control
   * offers is never a dead option.
   */
  const levelOptions = computed<readonly LevelOption[]>(() =>
    offeredLevels.value.map((rank) => {
      const microbe = publishedSpecies.value.find(
        (entry) => entry.taxonomic_rank === rank && entry.catalogue_key !== null,
      );
      const atLevel = offeredCatalogues.value.filter((entry) => entry.species.taxonomic_rank === rank);
      const fallback = atLevel.find((entry) => entry.is_default) ?? atLevel[0];
      return { rank, catalogueKey: microbe?.catalogue_key ?? fallback?.key ?? null };
    }),
  );

  async function loadSpeciesList(): Promise<void> {
    speciesList.value = { status: "pending" };
    const result = await fetchSpeciesList();
    speciesList.value = result.ok
      ? { status: "ready", value: result.value.species }
      : { status: "failed", failure: result };
  }

  /**
   * Show one species. Resets the navigation (and with it the trail, the cache and the anchor)
   * BEFORE the catalogue arrives, so nothing from the previous species can be drawn under the new
   * one's name while the request is in flight.
   */
  async function selectCatalogue(nextKey: CatalogueKey): Promise<void> {
    // ⛔ The guard keys on the CATALOGUE, not the species. Keyed on the species it made switching
    // model within one species a silent no-op — the picker would move and the page would not.
    if (catalogueKey.value === nextKey && catalogue.value.status !== "failed") return;
    catalogueKey.value = nextKey;
    navigation.setCatalogue(nextKey);
    catalogue.value = { status: "pending" };
    const result = await fetchSpeciesCatalogue(nextKey);
    // ⚠ The reader may have picked another catalogue while this was in flight.
    if (catalogueKey.value !== nextKey) return;
    if (!result.ok) {
      catalogue.value = { status: "failed", failure: result };
      anchor.setAvailability(false);
      group.setMenu(null, null);
      return;
    }
    catalogue.value = { status: "ready", value: result.value };
    // A published pangenome always carries gene membership in the database, so an anchor can always
    // be answered — the published page withheld the box only on payloads that shipped no `arr.gid`.
    anchor.setAvailability(result.value.pangenome.genome_count > 0);
    // ⭐ The group menu rides on the shell. `null` (no axis) REMOVES the control. ⚠ `?? null` because a
    // shell from before shape 11 has no such key, and an absent axis is no axis — not a crash.
    group.setMenu(result.value.group_axis ?? null, result.value.species.scientific_name);
  }

  return {
    speciesList,
    catalogues,
    catalogue,
    catalogueKey,
    current,
    publishedSpecies,
    offeredCatalogues,
    cataloguesForCurrentSpecies,
    offeredLevels,
    currentLevel,
    speciesAtCurrentLevel,
    levelOptions,
    loadSpeciesList,
    loadCatalogues,
    selectCatalogue,
  };
});
