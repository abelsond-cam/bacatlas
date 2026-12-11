/**
 * Where the reader is, how they got there, and what is on screen while a request is in flight.
 *
 * ⛔ **Three loading states, never conflated.** Each answers a different question and merging any
 * two of them produces a page that lies:
 * - `pending` — nothing to show. The track renders a **skeleton in its own shape**, so the page
 *   does not jump when the response lands.
 * - `refreshing` — the previous locus stays drawn, and dims only after {@link DIM_AFTER_MS}, so a
 *   cached or fast response never flashes.
 * - `failed` — and it must never look like an empty result. See `api/result.ts`.
 *
 * ⭐ **Walk direction is display state and fetches nothing.** The API response does not depend on
 * it, so flipping the frame is zero round trips — as it must be, because the reader flips it
 * mid-walk and a request there would make the track stutter for no new information.
 */

import { defineStore, storeToRefs } from "pinia";
import { computed, reactive, ref, watch } from "vue";

import { anchorQuery, fetchLocus, groupQuery } from "@/api/client";
import { LANES } from "@/api/request";
import type { Failure } from "@/api/result";
import type { CatalogueKey, LocusDetailResponse } from "@/api/types";
import {
  type LocusRoute,
  advanceTrail,
  formatLocusHash,
  parseLocusHash,
} from "@/lib/locusHashRoute";
import { FORWARD, REVERSED, type WalkDirection } from "@/lib/walkDirection";

import { useAnchorGenomeStore } from "./anchorGenomeStore";
import { useGroupAnchorStore } from "./groupAnchorStore";
import { locusCacheKey, useLocusDetailCacheStore } from "./locusDetailCacheStore";

/**
 * How long a refresh stays undimmed. ⚠ Not a design preference: below this a response that was
 * already cached, or that came back fast, would flash the track grey and back for no reason a
 * reader could name.
 */
export const DIM_AFTER_MS = 150;

/**
 * ⛔ `previous` on `failed` is a genuine absence — there was no earlier locus — and is NOT the same
 * as a failed request. It is what lets the page keep the last good track on screen beside the
 * error, instead of clearing to nothing and implying the catalogue is empty.
 */
export type LocusView =
  | { readonly status: "idle" }
  | { readonly status: "pending" }
  | { readonly status: "refreshing"; readonly previous: LocusDetailResponse; readonly isDimmed: boolean }
  | { readonly status: "ready"; readonly value: LocusDetailResponse }
  | { readonly status: "failed"; readonly failure: Failure; readonly previous: LocusDetailResponse | null };

export const useLocusNavigationStore = defineStore("locusNavigation", () => {
  const cache = useLocusDetailCacheStore();
  const anchor = useAnchorGenomeStore();
  const { sampleId: anchorSampleId, kind: anchorKind } = storeToRefs(anchor);
  const group = useGroupAnchorStore();
  const { groupKey } = storeToRefs(group);

  /**
   * ⛔ The CATALOGUE being navigated, `ecoli-nuna5` — not the species.
   *
   * Locus labels are MODEL-PRIVATE: `2811` is a different gene in nuna5 than in nuna4. Everything
   * keyed below — the detail cache, `knownMissing`, the in-flight generation guard — is therefore
   * keyed on the catalogue, or one model's answers would be served under another's.
   */
  const catalogueKey = ref<CatalogueKey | null>(null);
  const route = ref<LocusRoute | null>(null);
  const trail = ref<readonly string[]>([]);
  const view = ref<LocusView>({ status: "idle" });

  let dimTimer: ReturnType<typeof setTimeout> | null = null;

  /**
   * Names of loci this session has DRAWN, for the breadcrumb. The trail stores labels — a label is
   * the only durable identifier — and a crumb reading `·2811` tells a reader nothing, so each drawn
   * locus leaves its name here. Only drawn loci: a trail entry is always one the reader has seen.
   */
  const displayNames = reactive(new Map<string, string>());

  /**
   * Bumped by every navigation, so an `openHash` probe can tell that the reader moved on while it
   * was in flight. ⛔ Without it a slow 404 on `#200r` landed AFTER the reader had clicked on to 400
   * and yanked them back to 200 — pushing a history entry and wiping their Forward history.
   */
  let generation = 0;
  /**
   * Whole-string labels the server has said do not exist (`species label`), so Back onto a reversed
   * entry does not re-ask. A 404 is never cached by the locus cache, which holds only answers.
   */
  const knownMissing = new Set<string>();
  /**
   * A hash whose `r` could not be resolved because the probe itself FAILED (network, 5xx). `retry`
   * re-reads it: retrying the committed forward label instead would 404 and claim the locus the link
   * named does not exist.
   */
  let unresolvedHash: string | null = null;

  /**
   * The locus currently drawable, whatever the status. ⚠ Deliberately NOT called "the locus": a
   * component that renders this while `status === 'failed'` is showing the *previous* one, and the
   * error panel beside it is what makes that honest.
   */
  const drawable = computed<LocusDetailResponse | null>(() => {
    const current = view.value;
    if (current.status === "ready") return current.value;
    if (current.status === "refreshing") return current.previous;
    if (current.status === "failed") return current.previous;
    return null;
  });

  /** The reader's direction of travel. Display state; changing it fetches nothing. */
  const walkDirection = computed<WalkDirection>(() => route.value?.direction ?? FORWARD);

  const hash = computed(() => (route.value ? formatLocusHash(route.value) : ""));

  watch(
    () => drawable.value?.locus ?? null,
    (locus) => {
      if (locus !== null) displayNames.set(locus.label, locus.display_name);
    },
  );

  /**
   * ⭐ An anchor change re-asks for the locus on screen. Given an anchor the API includes the
   * arrangement that genome carries even past the display cap, so the response genuinely differs —
   * which is also why the cache key includes the anchor. The published `setAnchor` re-derived and
   * redrew in place; here that is one re-navigation to the same route, which leaves the trail alone
   * because `advanceTrail` never pushes the label it already ends on.
   */
  // ⚠ Watches the KIND as well as the accession. Switching the same BioSample from a modelled
  // anchor to a placed one changes which relation the response describes, and watching the id alone
  // would leave the previous answer on screen.
  watch([anchorSampleId, anchorKind], ([nextId, nextKind], [previousId, previousKind]) => {
    if ((nextId === previousId && nextKind === previousKind) || route.value === null) return;
    if (catalogueKey.value === null) return;
    void navigateTo(route.value.label, route.value.direction);
  });

  /**
   * ⚠ Set by `openHash` when the server said its GROUP is unknown and it drops the group to ask again. The
   * watcher below would otherwise re-navigate to the route still on screen — and that navigation, landing while
   * the re-asked probe is out, bumps `generation` and makes the probe read as superseded: the reader would stay
   * on the old locus. One-shot, and set only when the group really changes, so the watcher fires exactly once.
   */
  let groupDroppedByOpenHash = false;

  /**
   * ⭐ A GROUP change re-asks for the locus on screen too, and for the stronger reason: `?group=` changes
   * which arrangements are LISTED (the group's commonest, not the catalogue's) and gives each its count.
   * Same mechanism as the genome anchor — one re-navigation to the same route, trail untouched.
   */
  watch(groupKey, (next, previous) => {
    // ⚠ Consumed FIRST, whatever else holds: `openHash` set it because it re-asks for the hash itself.
    if (groupDroppedByOpenHash) {
      groupDroppedByOpenHash = false;
      return;
    }
    if (next === previous || route.value === null || catalogueKey.value === null) return;
    void navigateTo(route.value.label, route.value.direction);
  });

  /** The genome anchor and the group, as one fetch's options — the two are independent parameters. */
  function locusOptions(): ReturnType<typeof anchorQuery> & ReturnType<typeof groupQuery> {
    return { ...anchorQuery(anchorSampleId.value, anchorKind.value), ...groupQuery(groupKey.value) };
  }

  function cancelDimTimer(): void {
    if (dimTimer !== null) {
      clearTimeout(dimTimer);
      dimTimer = null;
    }
  }

  function setCatalogue(nextKey: CatalogueKey): void {
    // ⚠ Keyed on the catalogue. Keyed on the species, switching model within one species
    // returned here and left the trail, the cache and `knownMissing` holding the other model's
    // answers under labels that mean something else.
    if (catalogueKey.value === nextKey) return;
    // Switching species is a full navigation to a different catalogue: every cache key changes,
    // the trail refers to loci that no longer exist, and the anchor's BioSample set is disjoint.
    catalogueKey.value = nextKey;
    route.value = null;
    trail.value = [];
    displayNames.clear();
    knownMissing.clear();
    unresolvedHash = null;
    generation += 1;
    view.value = { status: "idle" };
    cache.clear();
    anchor.clearAnchor();
    // ⚠ The group too: its keys are private to the catalogue being left. The new shell sets the menu.
    group.clear();
    LANES.navigation.cancel();
    cancelDimTimer();
  }

  /**
   * ⛔ **Absolute, never a toggle** — and there is no toggle action on this store for the same
   * reason `lib/walkDirection` exports none. Fetches nothing.
   */
  function setWalkDirection(direction: WalkDirection): void {
    if (route.value === null || route.value.direction === direction) return;
    route.value = { label: route.value.label, direction };
  }

  /** Go to a locus. `direction` is absolute — compute it with `walkDirectionAfterStep`. */
  async function navigateTo(locusLabel: string, direction: WalkDirection = FORWARD): Promise<void> {
    const addressed = catalogueKey.value;
    if (addressed === null) throw new Error("navigateTo before setCatalogue");

    generation += 1;
    unresolvedHash = null;
    route.value = { label: locusLabel, direction };
    // ⛔ Retreat rather than growth — Back fires `hashchange`, which lands here exactly as a click
    // does, and pushing unconditionally made the breadcrumb GROW when the reader went backwards.
    trail.value = advanceTrail(trail.value, locusLabel);

    const key = locusCacheKey(addressed, locusLabel, anchorSampleId.value, anchorKind.value, groupKey.value);
    const cached = cache.get(key);
    if (cached !== undefined) {
      // ⭐ Zero fetch, and zero flash: no pending, no refreshing, no dim timer.
      cancelDimTimer();
      LANES.navigation.cancel();
      view.value = { status: "ready", value: cached };
      return;
    }

    const previous = drawable.value;
    cancelDimTimer();
    if (previous !== null) {
      view.value = { status: "refreshing", previous, isDimmed: false };
      dimTimer = setTimeout(() => {
        const current = view.value;
        if (current.status === "refreshing") {
          view.value = { status: "refreshing", previous: current.previous, isDimmed: true };
        }
      }, DIM_AFTER_MS);
    } else {
      view.value = { status: "pending" };
    }

    const outcome = await LANES.navigation.run((signal) =>
      fetchLocus(addressed, locusLabel, { signal, ...locusOptions() }),
    );
    // ⭐ Superseded: the reader walked on before this landed. Change NOTHING — not the view, not
    // the timer. Rendering an error here, or clearing the track, would both be wrong.
    if (outcome.superseded) return;

    cancelDimTimer();
    if (outcome.result.ok) {
      cache.put(key, outcome.result.value);
      view.value = { status: "ready", value: outcome.result.value };
    } else {
      view.value = { status: "failed", failure: outcome.result, previous };
      // ⚠ A locus that does not exist is not a step the reader took: leave no crumb for it, or the
      // breadcrumb offers a dead `·99999` button for as long as it stays on screen.
      if (outcome.result.kind === "not_found" && trail.value[trail.value.length - 1] === locusLabel) {
        trail.value = trail.value.slice(0, -1);
      }
    }
  }

  /**
   * Apply a URL hash — the browser's Back button and a deep link both arrive here.
   *
   * `isKnownLabel` is supplied by the caller because only it knows the catalogue. An unknown hash
   * returns `false` and the caller decides what to say; this store does not guess a locus.
   */
  async function applyHash(
    rawHash: string,
    isKnownLabel: (label: string) => boolean,
  ): Promise<boolean> {
    const parsed = parseLocusHash(rawHash, isKnownLabel);
    if (parsed === null) return false;
    if (route.value?.label === parsed.label && route.value.direction === parsed.direction) {
      return true;
    }
    await navigateTo(parsed.label, parsed.direction);
    return true;
  }

  /**
   * Apply a URL hash against a catalogue the client does NOT hold — the server is the label set.
   *
   * ⛔ **The whole string is tried as a label first**, exactly as `parseLocusHash` does against a
   * resident catalogue (`app.js:3765-3767`): a trailing `r` is the direction marker only if the whole
   * string is NOT a locus and what remains IS. Stripping first would silently redirect a locus whose
   * label genuinely ends in `r` to a different one, drawn backwards.
   *
   * ⚠ The probe costs a request only for a hash ending in `r`, and its answer is cached, so the
   * navigation that follows is free. A 404 on the whole string is the only thing that licenses
   * reading the `r` as a direction; a network failure does not, and is reported as itself — and
   * nor does a 404 that names the reader's GROUP as the thing missing (`missing: "group"`), which
   * drops the group and asks again.
   *
   * Returns `false` for an empty or malformed hash, so the caller can fall back to the landing locus.
   */
  async function openHash(rawHash: string): Promise<boolean> {
    const addressed = catalogueKey.value;
    if (addressed === null) throw new Error("openHash before setCatalogue");
    let text: string;
    try {
      text = decodeURIComponent(rawHash.replace(/^#/, ""));
    } catch {
      return false;
    }
    if (!text) return false;
    // Already there — unless "there" failed, which is exactly when the reader is asking again.
    if (route.value?.label === text && route.value.direction === FORWARD && view.value.status !== "failed") {
      return true;
    }

    const stem = text.endsWith("r") ? text.slice(0, -1) : "";
    let probeFailed = false;
    if (stem) {
      const key = locusCacheKey(addressed, text, anchorSampleId.value, anchorKind.value, groupKey.value);
      // ⚠ A SECOND key over the same identifier, and it must carry the catalogue for the same reason
      // the cache key does: a 404 for nuna4's `200r` must not suppress the probe for nuna5's.
      const missingKey = `${addressed} ${text}`;
      if (knownMissing.has(missingKey)) {
        return openReversed(stem);
      }
      if (!cache.has(key)) {
        const started = generation;
        const whole = await fetchLocus(addressed, text, locusOptions());
        // ⛔ Superseded: the reader navigated while the probe was out. Change NOTHING.
        if (generation !== started || catalogueKey.value !== addressed) return true;
        if (whole.ok) cache.put(key, whole.value);
        else if (whole.kind === "not_found" && whole.missing === "group" && groupKey.value !== null) {
          // ⛔ The 404 is the GROUP's, not the label's: the probe carried `?group=` and the catalogue does not
          // hold that group (a menu older than the server's). Reading it as "not a locus" would walk to the stem,
          // REVERSED — a different locus, drawn backwards. Drop the group, keep the menu, and ask again.
          groupDroppedByOpenHash = true;
          group.setGroup(null);
          return openHash(rawHash);
        } else if (whole.kind === "not_found") {
          knownMissing.add(missingKey);
          return openReversed(stem);
        } else probeFailed = true;
      }
    }
    await navigateTo(text, FORWARD);
    // ⚠ Set AFTER the navigation, which clears it — and only if nothing newer has happened since.
    if (probeFailed && route.value?.label === text) unresolvedHash = rawHash;
    return true;
  }

  async function openReversed(stem: string): Promise<boolean> {
    if (route.value?.label === stem && route.value.direction === REVERSED) return true;
    await navigateTo(stem, REVERSED);
    return true;
  }

  /** Re-run the request for the locus already in `route`, after a failure. */
  async function retry(): Promise<void> {
    const current = route.value;
    if (current === null) return;
    if (unresolvedHash !== null) {
      // The link's `r` was never resolved — resolve it now rather than assume it was a label.
      const hash = unresolvedHash;
      unresolvedHash = null;
      await openHash(hash);
      return;
    }
    await navigateTo(current.label, current.direction);
  }

  return {
    catalogueKey,
    route,
    trail,
    displayNames,
    view,
    drawable,
    walkDirection,
    hash,
    setCatalogue,
    setWalkDirection,
    navigateTo,
    applyHash,
    openHash,
    retry,
  };
});
