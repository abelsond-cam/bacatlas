/**
 * @vitest-environment jsdom
 */
/**
 * The anchor picker: ONE box, typed into, whatever kind of genome (David, 2026-12-02).
 *
 * ⭐ *"in that popup you have to scroll down the list (of 70,000 genomes). Completely unusable.
 * Instead, it should allow the user to type in an assembly and bring up the ones matching … and say
 * 'No matching genome assembly ID' if the typing doesn't match. You should be able to type in one
 * place regardless of it being ATB or refseq and auto-resolve the types."* The same day the box learned
 * names (MGH78578, KPNIH1), so the miss says "… or strain name".
 *
 * ⛔ So: nothing is listed until something is typed; one request covers every kind of genome (no
 * source-group filter is ever sent); each row says its kind; and a miss says exactly that sentence.
 *
 * ⚠ jsdom sees no layout — the row's legibility needs a screenshot beside the page.
 */
import { flushPromises, mount } from "@vue/test-utils";
import { createPinia, setActivePinia } from "pinia";
import { afterEach, beforeEach, describe, expect, it, vi } from "vitest";

import { failure, success } from "@/api/result";
import { asCatalogueKey, type GenomeSourceGroup } from "@/api/types";
import AnchorGenomeBox from "@/components/anchor/AnchorGenomeBox.vue";
import { foldGenomeName, NO_MATCH_SENTENCE, TYPE_TO_SEARCH_SENTENCE } from "@/lib/genomeIdentifiers";
import { useAnchorGenomeStore } from "@/stores/anchorGenomeStore";

const api = vi.hoisted(() => ({ fetchGenomes: vi.fn() }));
vi.mock("@/api/client", async (importOriginal) => ({
  ...(await importOriginal<typeof import("@/api/client")>()),
  ...api,
}));

const CATALOGUE = asCatalogueKey("kp-71k");

/** The catalogue: one of each kind, as the server keys them. */
const GENOMES: ReadonlyArray<[string, GenomeSourceGroup]> = [
  ["SAMN07312724", "atb"],
  ["SAMN07312725", "atb"],
  ["GCF_000016305.1_ASM1630v1_genomic", "ncbi_draft"],
  ["GCA_003855335.1_ASM385533v1_genomic", "ncbi_draft"],
];

function row(sampleId: string, group: GenomeSourceGroup, names: readonly string[] = []) {
  return {
    sample_id: sampleId,
    collection_genome_ordinal: 0,
    locus_count: 4866,
    arrangement_locus_count: 4800,
    source_group: group,
    names,
  };
}

/** The names each genome's BioSample gives it (the real ones, for the two David named). */
const NAMES: Readonly<Record<string, readonly string[]>> = {
  SAMN07312724: ["KPNIH1"],
  "GCF_000016305.1_ASM1630v1_genomic": ["ATCC 700721", "MGH 78578"],
};

const fold = foldGenomeName;

/** The listing endpoint: a case-insensitive substring over EVERY genome, echoing the query. */
function serving(options: { matched?: number } = {}) {
  api.fetchGenomes.mockImplementation(async (_catalogue: string, query: string) => {
    const key = fold(query);
    const hits = GENOMES.filter(
      ([id]) =>
        id.toUpperCase().includes(query.toUpperCase()) ||
        (key !== "" && (NAMES[id] ?? []).some((name) => fold(name).includes(key))),
    );
    return success({
      species_key: "kp",
      query,
      genome_count: 71435,
      matched_genome_count: options.matched ?? hits.length,
      truncated: (options.matched ?? hits.length) > hits.length,
      source_group: null,
      genomes: hits.map(([id, group]) => row(id, group, NAMES[id] ?? [])),
    });
  });
}

async function openBox() {
  const anchor = useAnchorGenomeStore();
  anchor.setAvailability(true);
  const box = mount(AnchorGenomeBox, {
    props: { catalogueKey: CATALOGUE, placement: "track" as const },
  });
  await box.find("input").trigger("focus");
  await flushPromises();
  return box;
}

/** Type, let the pause pass, and let the answer land. */
async function type(box: ReturnType<typeof mount>, value: string) {
  await box.find("input").setValue(value);
  await box.find("input").trigger("input");
  await vi.advanceTimersByTimeAsync(200);
  await flushPromises();
}

const genomeRows = (box: ReturnType<typeof mount>) => box.findAll(".anchor-hit:not(.clear)");

beforeEach(() => {
  setActivePinia(createPinia());
  api.fetchGenomes.mockReset();
  vi.useFakeTimers();
});

afterEach(() => {
  vi.useRealTimers();
});

describe("an empty box", () => {
  it("lists NO genomes — only the off switch, and what to type — and asks the server nothing", async () => {
    serving();
    const box = await openBox();

    expect(box.findAll(".anchor-hit").map((hit) => hit.text())).toEqual(["most common arrangement"]);
    expect(box.find(".anchor-hint").text()).toBe(TYPE_TO_SEARCH_SENTENCE);
    expect(api.fetchGenomes).not.toHaveBeenCalled();
  });
});

describe("typing", () => {
  it("asks ONCE after the pause, with no source-group filter, and lists every kind together", async () => {
    serving();
    const box = await openBox();

    await box.find("input").setValue("S");
    await box.find("input").trigger("input");
    await box.find("input").setValue("SA");
    await box.find("input").trigger("input");
    expect(api.fetchGenomes).not.toHaveBeenCalled();
    await vi.advanceTimersByTimeAsync(200);
    await flushPromises();

    expect(api.fetchGenomes).toHaveBeenCalledTimes(1);
    expect(api.fetchGenomes.mock.calls[0]?.[1]).toBe("SA");
    // ⛔ No group: one box answers for ATB, RefSeq and GenBank at once.
    expect(api.fetchGenomes.mock.calls[0]?.[2]).not.toHaveProperty("sourceGroup");
    expect(genomeRows(box).length).toBe(2);
  });

  it("says each row's KIND — ATB, RefSeq, GenBank — and shows the accession, not the file stem", async () => {
    serving();
    const box = await openBox();
    await type(box, "0");

    const rows = genomeRows(box).map((hit) => [hit.find(".anchor-id").text(), hit.find(".anchor-kind").text()]);
    expect(rows).toEqual([
      ["SAMN07312724", "ATB"],
      ["SAMN07312725", "ATB"],
      ["GCF_000016305.1", "RefSeq"],
      ["GCA_003855335.1", "GenBank"],
    ]);
    // ⚠ The stem is still there to be read, at the head of the row's title.
    expect(genomeRows(box)[2]!.attributes("title")).toMatch(/^GCF_000016305\.1_ASM1630v1_genomic( · |$)/);
  });

  it("⭐ finds a genome by the NAME a lab calls it, and the row shows the names", async () => {
    serving();
    const box = await openBox();
    await type(box, "mgh 78578");

    const rows = genomeRows(box);
    expect(rows.map((hit) => hit.find(".anchor-id").text())).toEqual(["GCF_000016305.1"]);
    // ⭐ The name that MATCHED first — the row shows why it is there.
    expect(rows[0]!.find(".anchor-names").text()).toBe("MGH 78578 · ATCC 700721");
    expect(rows[0]!.attributes("title")).toBe("GCF_000016305.1_ASM1630v1_genomic · ATCC 700721 · MGH 78578");
  });

  it("a genome with no name shows no names element", async () => {
    serving();
    const box = await openBox();
    await type(box, "SAMN0731272");

    const rows = genomeRows(box);
    expect(rows.map((hit) => hit.find(".anchor-names").exists())).toEqual([true, false]);
  });

  it(`says exactly "${NO_MATCH_SENTENCE}" when nothing matches`, async () => {
    serving();
    const box = await openBox();
    await type(box, "NTUH-K2044");

    expect(genomeRows(box).length).toBe(0);
    expect(box.find(".anchor-none").text()).toBe(NO_MATCH_SENTENCE);
    expect(box.find(".anchor-hint").exists()).toBe(false);
  });

  it("a cut list says how much it left out", async () => {
    serving({ matched: 66629 });
    const box = await openBox();
    await type(box, "SAMN");

    expect(box.text()).toContain("2 of 66,629 matching genomes — type more of the ID to narrow it.");
  });

  it("⛔ an answer that lands AFTER the box was cleared is not drawn", async () => {
    // The answer to "SAMN" is held back until the reader has deleted what they typed.
    let release: (() => void) | null = null;
    api.fetchGenomes.mockImplementation(
      (_catalogue: string, query: string) =>
        new Promise((resolve) => {
          release = () =>
            resolve(
              success({
                species_key: "kp", query, genome_count: 71435, matched_genome_count: 1, truncated: false,
                source_group: null, genomes: [row("SAMN07312724", "atb")],
              }),
            );
        }),
    );
    const box = await openBox();
    await type(box, "SAMN");
    await box.find("input").setValue("");
    await box.find("input").trigger("input");
    release!();
    await flushPromises();

    expect(genomeRows(box).length).toBe(0);
    expect(box.find(".anchor-hint").exists()).toBe(true);
  });

  it("reopening after a choice lists nothing again — the box holds the anchor, not a query", async () => {
    serving();
    const box = await openBox();
    await type(box, "SAMN");
    await genomeRows(box)[0]!.trigger("click");
    await vi.advanceTimersByTimeAsync(200);

    await box.find("input").trigger("focus");
    await flushPromises();

    expect(genomeRows(box).length).toBe(0);
    expect(box.find(".anchor-hint").exists()).toBe(true);
  });

  it("⛔ a list that did not load SAYS so, rather than saying nothing matched", async () => {
    api.fetchGenomes.mockResolvedValue(failure("server", "the server answered 500", 500));
    const box = await openBox();
    await type(box, "SAMN");

    expect(box.find(".pop-error").text()).toContain("did not load");
    expect(box.find(".anchor-none").exists()).toBe(false);
  });
});

describe("choosing", () => {
  const shown = (box: ReturnType<typeof mount>) => (box.find("input").element as HTMLInputElement).value;

  it("anchors the genome's full ID, and BOTH boxes show its accession and its first name", async () => {
    serving();
    const anchor = useAnchorGenomeStore();
    const box = await openBox();
    const other = mount(AnchorGenomeBox, { props: { catalogueKey: CATALOGUE, placement: "sequence" as const } });
    await type(box, "GCF");

    await genomeRows(box)[0]!.trigger("click");

    expect(anchor.sampleId).toBe("GCF_000016305.1_ASM1630v1_genomic");
    expect(anchor.kind).toBe("catalogue");
    // Found by its ID, so no name matched: the names keep the server's order.
    expect(shown(box)).toBe("GCF_000016305.1 · ATCC 700721");
    expect(shown(other)).toBe("GCF_000016305.1 · ATCC 700721");
  });

  it("⭐ found by its NAME and chosen, the box goes on saying that name beside the ID (David, 2026-12-03)", async () => {
    serving();
    const anchor = useAnchorGenomeStore();
    const box = await openBox();
    const other = mount(AnchorGenomeBox, { props: { catalogueKey: CATALOGUE, placement: "sequence" as const } });
    await type(box, "mgh78578");

    await genomeRows(box)[0]!.trigger("click");
    await vi.advanceTimersByTimeAsync(200);

    expect(anchor.sampleId).toBe("GCF_000016305.1_ASM1630v1_genomic");
    expect(shown(box)).toBe("GCF_000016305.1 · MGH 78578");
    expect(shown(other)).toBe("GCF_000016305.1 · MGH 78578");
    // ⚠ The full stem and every name are still there to be read, in the title.
    expect(box.find("input").attributes("title")).toBe("GCF_000016305.1_ASM1630v1_genomic · MGH 78578 · ATCC 700721");
    // The label is the anchor, not a question: reopening lists nothing.
    await box.find("input").trigger("focus");
    await flushPromises();
    expect(genomeRows(box).length).toBe(0);
    expect(box.find(".anchor-hint").exists()).toBe(true);
  });

  it("⭐ the keys anchor a name the same way, and a half-typed query put back on blur keeps the name", async () => {
    serving();
    const box = await openBox();
    await type(box, "kpnih");

    await box.find("input").trigger("keydown", { key: "ArrowDown" });
    await box.find("input").trigger("keydown", { key: "Enter" });
    expect(shown(box)).toBe("SAMN07312724 · KPNIH1");

    await box.find("input").trigger("focus");
    await type(box, "SAMN073");
    await box.find("input").trigger("blur");
    await vi.advanceTimersByTimeAsync(200);
    expect(shown(box)).toBe("SAMN07312724 · KPNIH1");
  });

  it("the off switch empties the box and drops the names", async () => {
    serving();
    const anchor = useAnchorGenomeStore();
    const box = await openBox();
    await type(box, "mgh78578");
    await genomeRows(box)[0]!.trigger("click");
    await vi.advanceTimersByTimeAsync(200);

    await box.find("input").trigger("focus");
    await box.find(".anchor-hit.clear").trigger("click");

    expect(anchor.sampleId).toBeNull();
    expect(anchor.names).toEqual([]);
    expect(shown(box)).toBe("");
  });

  it("ArrowDown + Enter anchors the highlighted genome", async () => {
    serving();
    const anchor = useAnchorGenomeStore();
    const box = await openBox();
    await type(box, "SAMN0731272");

    await box.find("input").trigger("keydown", { key: "ArrowDown" });
    await box.find("input").trigger("keydown", { key: "ArrowDown" });
    await box.find("input").trigger("keydown", { key: "Enter" });

    expect(anchor.sampleId).toBe("SAMN07312725");
  });

  it("⛔ Enter on a miss does NOT clear the reader's anchor", async () => {
    serving();
    const anchor = useAnchorGenomeStore();
    anchor.setAnchor("SAMN07312724");
    const box = await openBox();
    await type(box, "NOTHING");

    await box.find("input").trigger("keydown", { key: "Enter" });

    expect(anchor.sampleId).toBe("SAMN07312724");
  });

  it("⛔ the keys cannot anchor from an answer to what was typed BEFORE", async () => {
    serving();
    const anchor = useAnchorGenomeStore();
    anchor.setAnchor("GCA_003855335.1_ASM385533v1_genomic");
    const box = await openBox();
    await type(box, "SAMN");

    // The reader types on; the new answer never arrives, so the SAMN rows are still drawn.
    api.fetchGenomes.mockImplementation(() => new Promise(() => {}));
    await type(box, "GCF");
    expect(genomeRows(box).length).toBe(2);
    await box.find("input").trigger("keydown", { key: "ArrowDown" });
    await box.find("input").trigger("keydown", { key: "Enter" });

    expect(anchor.sampleId).toBe("GCA_003855335.1_ASM385533v1_genomic");
  });
});
