/**
 * ⭐ The GROUP anchor on the wire — `?group=<key>` on the locus and the arrangement-page requests — read off
 * the URL `fetch` was actually handed, not off the client's own arguments.
 */
import { afterEach, describe, expect, it, vi } from "vitest";

import { anchorQuery, fetchArrangementPage, fetchLocus, groupQuery } from "./client";
import { asCatalogueKey } from "./types";

const originalFetch = globalThis.fetch;
afterEach(() => {
  globalThis.fetch = originalFetch;
});

/** Every URL `fetch` is asked for, as `URLSearchParams` + path. */
function capture(): { readonly urls: URL[] } {
  const urls: URL[] = [];
  globalThis.fetch = vi.fn(async (input: RequestInfo | URL) => {
    urls.push(new URL(String(input), "http://page.test"));
    return { ok: true, status: 200, json: async () => ({}) } as Response;
  }) as typeof fetch;
  return { urls };
}

const CATALOGUE = asCatalogueKey("klebsiella-5k");

describe("⭐ the locus request", () => {
  it("sends `group` beside `anchor` — the two coexist", async () => {
    const { urls } = capture();
    await fetchLocus(CATALOGUE, "77", { ...anchorQuery("SAMN1", "catalogue"), ...groupQuery("kp") });
    expect(urls[0]!.pathname).toBe("/api/v1/catalogues/klebsiella-5k/loci/77");
    expect(urls[0]!.searchParams.get("anchor")).toBe("SAMN1");
    expect(urls[0]!.searchParams.get("group")).toBe("kp");
  });

  it("sends `group` beside a PLACED genome too", async () => {
    const { urls } = capture();
    await fetchLocus(CATALOGUE, "77", { ...anchorQuery("SAMN9", "projected"), ...groupQuery("kp") });
    expect(urls[0]!.searchParams.get("projected")).toBe("SAMN9");
    expect(urls[0]!.searchParams.get("group")).toBe("kp");
  });

  it("⛔ sends NO `group` at all for no group — not an empty one", async () => {
    const { urls } = capture();
    await fetchLocus(CATALOGUE, "77", { ...groupQuery(null) });
    await fetchLocus(CATALOGUE, "77", { ...groupQuery("") });
    expect(urls.map((url) => url.searchParams.has("group"))).toEqual([false, false]);
  });
});

describe("⭐ the arrangement page", () => {
  it("is walked in the group's order when one is given", async () => {
    const { urls } = capture();
    await fetchArrangementPage(CATALOGUE, "77", 20, undefined, "kp");
    expect(urls[0]!.pathname).toBe("/api/v1/catalogues/klebsiella-5k/loci/77/arrangements");
    expect(urls[0]!.searchParams.get("offset")).toBe("20");
    expect(urls[0]!.searchParams.get("group")).toBe("kp");
  });

  it("asks without `group` when none is given — the catalogue's rank order, unchanged", async () => {
    const { urls } = capture();
    await fetchArrangementPage(CATALOGUE, "77", 0);
    expect(urls[0]!.searchParams.has("group")).toBe(false);
  });
});
