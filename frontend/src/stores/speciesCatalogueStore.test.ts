/**
 * ⭐ **The taxonomic levels** — which levels are offered, which one the page is at, which microbes the
 * picker lists, and where choosing a level goes. The strip only draws what this store derives
 * (`speciesStrip.test.ts`); the derivation is pinned here.
 */
import { createPinia, setActivePinia } from "pinia";
import { beforeEach, describe, expect, it, vi } from "vitest";

import { success } from "@/api/result";
import { asCatalogueKey } from "@/api/types";
import type { CatalogueEntry, SpeciesCatalogueResponse, TaxonomicRank } from "@/api/types";

import { type SpeciesEntry, useSpeciesCatalogueStore } from "./speciesCatalogueStore";

const api = vi.hoisted(() => ({
  fetchSpeciesList: vi.fn(),
  fetchCatalogues: vi.fn(),
  fetchSpeciesCatalogue: vi.fn(),
}));
vi.mock("@/api/client", async (importOriginal) => ({
  ...(await importOriginal<typeof import("@/api/client")>()),
  ...api,
}));

function species(key: string, name: string, rank: TaxonomicRank, catalogueKey: string | null, parent: string | null = null): SpeciesEntry {
  return {
    key,
    scientific_name: name,
    ncbi_taxonomy_id: null,
    taxonomic_rank: rank,
    parent_key: parent,
    published: catalogueKey !== null,
    genome_count: null,
    gene_count: null,
    locus_count: null,
    catalogue_key: catalogueKey === null ? null : asCatalogueKey(catalogueKey),
  };
}

function entry(key: string, speciesKey: string, name: string, rank: TaxonomicRank, isDefault = true): CatalogueEntry {
  return {
    key: asCatalogueKey(key),
    species: { key: speciesKey, scientific_name: name, taxonomic_rank: rank },
    group_axis: rank === "genus" ? "species" : null,
    cohort: { key, label: name, genome_count: 1 },
    model_label: "m",
    is_default: isDefault,
    genome_count: 1,
    gene_count: 1,
    locus_count: 1,
    run_id: "r",
  };
}

/** Beta, as David described it: the Klebsiella genus beside P. aeruginosa — the SPECIES listed first. */
const BETA_SPECIES = [
  species("pa", "Pseudomonas aeruginosa", "species", "pa-9k"),
  species("klebsiella", "Klebsiella", "genus", "klebsiella-5k"),
  // ⚠ A species that exists only as a GROUP of the genus catalogue: listed by `/species`, serving nothing.
  species("kv", "Klebsiella variicola", "species", null, "klebsiella"),
];
const BETA_CATALOGUES = [
  entry("pa-9k", "pa", "Pseudomonas aeruginosa", "species"),
  entry("klebsiella-5k", "klebsiella", "Klebsiella", "genus"),
];

async function loaded(speciesRows = BETA_SPECIES, catalogues = BETA_CATALOGUES) {
  api.fetchSpeciesList.mockResolvedValueOnce(success({ species: speciesRows }));
  api.fetchCatalogues.mockResolvedValueOnce(success({ catalogues }));
  const store = useSpeciesCatalogueStore();
  await Promise.all([store.loadSpeciesList(), store.loadCatalogues()]);
  return store;
}

async function showing(store: ReturnType<typeof useSpeciesCatalogueStore>, key: string, speciesKey: string) {
  api.fetchSpeciesCatalogue.mockResolvedValueOnce(
    success({
      species: { key: speciesKey, scientific_name: speciesKey },
      pangenome: { catalogue_key: key, genome_count: 1 },
      group_axis: null,
    } as unknown as SpeciesCatalogueResponse),
  );
  await store.selectCatalogue(asCatalogueKey(key));
}

beforeEach(() => {
  setActivePinia(createPinia());
  for (const mocked of Object.values(api)) mocked.mockReset();
});

describe("⭐ the levels on offer", () => {
  it("are the distinct ranks of the OFFERED catalogues, broadest first — not arrival order", async () => {
    const store = await loaded();
    expect(store.offeredLevels).toEqual(["genus", "species"]);
  });

  it("are one level on a server serving only species", async () => {
    const store = await loaded(BETA_SPECIES.slice(0, 1), BETA_CATALOGUES.slice(0, 1));
    expect(store.offeredLevels).toEqual(["species"]);
  });

  it("⛔ come from the catalogues, so a group-only species in `/species` offers no level of its own", async () => {
    const store = await loaded(BETA_SPECIES, BETA_CATALOGUES.slice(1));
    expect(store.offeredLevels).toEqual(["genus"]);
  });
});

describe("⭐ the current level is DERIVED from the catalogue shown", () => {
  it("is the genus on the genus catalogue, and its list holds only genus-level microbes", async () => {
    const store = await loaded();
    await showing(store, "klebsiella-5k", "klebsiella");
    expect(store.currentLevel).toBe("genus");
    expect(store.speciesAtCurrentLevel.map((row) => row.key)).toEqual(["klebsiella"]);
  });

  it("⛔ is species on P. aeruginosa, and the genus is NOT listed beside it", async () => {
    const store = await loaded();
    await showing(store, "pa-9k", "pa");
    expect(store.currentLevel).toBe("species");
    // `kv` is a species too but publishes nothing — `publishedSpecies` already drops it.
    expect(store.speciesAtCurrentLevel.map((row) => row.key)).toEqual(["pa"]);
  });

  it("⚠ falls back to the species row for a catalogue loaded but not offered (staged)", async () => {
    const store = await loaded();
    await showing(store, "klebsiella-staged", "klebsiella");
    expect(store.currentLevel).toBe("genus");
  });

  it("filters nothing while no level is known, rather than emptying the picker", async () => {
    const store = await loaded();
    expect(store.currentLevel).toBeNull();
    expect(store.speciesAtCurrentLevel.map((row) => row.key)).toEqual(["pa", "klebsiella"]);
  });
});

describe("⭐ choosing a level goes to that level's FIRST microbe, at its default catalogue", () => {
  it("names one catalogue per level", async () => {
    const store = await loaded();
    expect(store.levelOptions).toEqual([
      { rank: "genus", catalogueKey: "klebsiella-5k" },
      { rank: "species", catalogueKey: "pa-9k" },
    ]);
  });

  it("⚠ falls back to the level's default offered catalogue where no published row names one", async () => {
    const store = await loaded([species("pa", "Pseudomonas aeruginosa", "species", "pa-9k")], [
      ...BETA_CATALOGUES,
      entry("klebsiella-other", "klebsiella", "Klebsiella", "genus", false),
    ]);
    expect(store.levelOptions.find((option) => option.rank === "genus")?.catalogueKey).toBe("klebsiella-5k");
  });
});
