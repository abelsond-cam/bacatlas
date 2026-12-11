"""`/api/v1/species…` — the catalogue, one locus, its arrangements, its function tab, and search.

⭐ **Every response is immutable for a build**, because writes are ours alone and offline. So each
carries `ETag: "{pangenome_id}"` and a long `Cache-Control`, and the cache is a pure function of its
key with nothing that can invalidate it — the single largest payoff of the read-only scope.

⛔ **`locus_label` is the only locus identifier that appears in a URL.** It is the existing page's
hash, so every link a reader has saved keeps working, and it is durable across a re-export while the
surrogate id and the catalogue ordinal are not. The integer id appears only inside responses.

⚠ **A failed request and an empty result must never render the same.** The rule generalises from
`app.js:4604` — *"a sequence panel that fails silently is one a reader will read as 'this genome has
nothing here', which is a different claim and a false one"* — so a 404 says which of the species, the
pangenome or the locus was missing, and never returns an empty body with a 200.
"""

from __future__ import annotations

from hashlib import blake2b

from flask import Blueprint, current_app, jsonify, request
from sqlalchemy import select

from bacatlas_backend.models.genome import Genome
from bacatlas_backend.models.locus import Locus
from bacatlas_backend.models.locus_similarity import pair_estimator, unmeasured_views
from bacatlas_backend.sequence_source.provider_factory import SEQUENCE_PROVIDER_KEY
from bacatlas_backend.serialisers.locus_serialiser import (
    serialise_annotation_entry,
    serialise_arrangement,
    serialise_gene_sequence,
    serialise_locus_detail,
)
from bacatlas_backend.serialisers.projected_genome_serialiser import serialise_projected_genome
from bacatlas_backend.services.audit_residual_service import load_audit_residuals
from bacatlas_backend.services.function_inference_service import load_inference
from bacatlas_backend.services.gene_sequence_service import (
    SequenceUnavailable,
    load_gene_sequences,
)
from bacatlas_backend.services.genome_group_service import (
    GroupNotFound,
    group_fingerprint,
    group_listing_fingerprint,
    resolve_group,
)
from bacatlas_backend.services.genome_listing_service import (
    GenomeSourceGroup,
    clamp_genome_limit,
    count_genome_source_groups,
    list_genomes,
)
from bacatlas_backend.services.locus_detail_service import (
    LocusNotFound,
    load_arrangement_page_view,
    load_function_block,
    load_locus_detail,
)
from bacatlas_backend.services.locus_search_service import DEFAULT_RESULT_LIMIT, search_loci
from bacatlas_backend.services.projected_genome_service import (
    list_projected_genomes,
    resolve_projected_genome,
)
from bacatlas_backend.services.reference_name_service import reference_names
from bacatlas_backend.services.served_annotation_service import load_predictions, predictions_data_version
from bacatlas_backend.services.species_catalogue_service import (
    SpeciesNotPublished,
    list_catalogues,
    list_published_species,
    load_catalogue,
    load_species_catalogue,
    resolve_catalogue,
    resolve_published_pangenome,
)

species_blueprint = Blueprint("species", __name__)

#: One day.
#:
#: ⛔ **The justification that used to sit here — "a response cannot go stale without a deploy that
#: changes the ETag" — WAS FALSE, and it cost a deploy.** Nothing made a deploy change the ETag:
#: the tag is the pangenome id, and the 2026-10-25 release added `genome_source_groups` to the
#: shell without the pangenome moving. Every browser that had loaded the site within the previous
#: 24 h replayed the old body, and `max-age` meant it never asked. The new bundle then read a
#: day-old response, found no census, and correctly rendered no anchor tabs — a page silently one
#: deploy behind, with nothing wrong in any log.
#:
#: Two things make the sentence true now. `RESPONSE_SHAPE_VERSION` below puts a deploy into the
#: validator, and the frontend appends its build stamp to every request
#: (`frontend/src/api/request.ts`), which changes the URI itself — that is the half that helps a
#: browser whose cache entry is already warm, because a validator only matters once something
#: revalidates.
CACHE_CONTROL = "public, max-age=86400"

#: ⛔ **BUMP THIS WHENEVER A CACHED RESPONSE'S SHAPE CHANGES** — a field added, removed or
#: renamed in anything `_immutable` returns. It is in the ETag, so bumping it invalidates every
#: cached catalogue response at once.
#:
#: ⚠ It is hand-maintained and therefore forgettable, and this comment is not a substitute for
#: remembering. It is the *second* line of defence, not the first: the frontend's per-deploy build
#: stamp already makes each release's requests a distinct URI, which is what actually protects a
#: reader. This protects everything else — a script, a curl, a proxy — that does not send one.
#:
#: 2 — `genome_source_groups` added to the species/catalogue shell (2026-10-25).
#: 3 — `stored_gc_percent` REMOVED from the gene-sequence response with its column (2026-10-26).
#:     ⚠ A removal needs this as much as an addition does: `get_gene_sequence` returns `_immutable`,
#:     so a warm client would otherwise replay a day-old body carrying a field the server no longer
#:     has, and nothing anywhere would error.
#: 4 — THE COHORT BECOMES THE PICKER'S AXIS (2026-10-27). Six field moves in one release:
#:     `/catalogues` loses `model` and gains `cohort` + `model_label`; the shell's `pangenome` loses
#:     `exclusivity_form` and gains `model_label` + `cohort`; and the shell loses its top-level
#:     `model`, `steps` and `provenance_rows`. Enumerated rather than summarised, because the two
#:     entries above name their exact field and a reader diffing a cached body needs the list.
#: 5 — `protein_length_aa`, `gene_symbol`, `product` and `locus_tag` REMOVED from the gene-sequence
#:     response (2026-11-13), as the gene layer moved to one row per genome and nothing rendered them.
#: 6 — `estimator` (`"mean"` | `"median"`) ADDED to each of the shell's `similarity_baselines`
#:     (2026-11-14), so the similarity card names the statistic it shows: a lean build's numbers are means.
#: 7 — `unmeasured_views` (`["weak", "own"]` on a lean build, `[]` on a full audit) ADDED to each baseline
#:     (2026-11-14), so the card hides a view the build did not compute instead of saying "Not measurable".
#: 8 — THE FUNCTION TAB'S LADDER IS REPLACED BY annotation-transfer v0.1 (2026-11-14). On the function
#:     response: `predictions` ADDED (`state`, the version and its label, the serve cut, and the calls for
#:     this locus, each with its own `estimated_accuracy` and donor); `calibration` REMOVED;
#:     `inference.representation` REMOVED; and each `inference.vocabularies[]` entry loses `walk` and
#:     `candidate`, keeping `annotation_kind` and `own`. Enumerated, as 4 is, because a reader diffing a
#:     cached body needs the list. ⚠ The block's fields moved twice more before this version left the
#:     branch (`no_predictions_reason` → `state`; each donor gained `catalogue_published`); 8 was never
#:     served, so no client holds an earlier draft.
#: 9 — THE CARD STATES THE AUDIT'S NUMBERS, NOT ITS VERDICTS (David, 2026-11-26). On the locus response:
#:     `pfam.concordance_class` REMOVED; `pfam.dominant_domains`, `pfam.dominant_domain_gene_count`,
#:     `pfam.other_architecture_gene_count` and `pfam.architecture_shared` ADDED; `evidence.mmseqs_group_share`,
#:     `evidence.esm_member_similarity_p05` and `evidence.esm_member_similarity_median` ADDED. On the shell:
#:     `residual_locus_counts` ADDED, and `audit_headline` serves the 2026-11-26 keys (a data-keyed map, but
#:     the footer reads it by key). On the residual lists: `grouped_on_context_alone` → `esm_only`,
#:     `pfam_conflicts` → `pfam_architecture_not_shared`, and each row gains `pfam_dominant_domain_gene_count`
#:     and `esm_member_similarity_p05`. Enumerated, as 4 and 8 are.
#: 10 — `names` ADDED to each row of the genome listing (2026-12-02): the strain and isolate names the anchor box now
#:     matches and shows (David: lab members know MGH78578 and KPNIH1 by name, not by accession).
#: 11 — A GENUS CATALOGUE ANCHORS ON ITS SPECIES (David, 2026-12-10). `/species`: each entry ADDS `taxonomic_rank`
#:     and `parent_key`. `/catalogues`: each `species` ADDS `taxonomic_rank`, each entry ADDS `group_axis`. The shell
#:     ADDS `group_axis` (`null` | `{axis, groups: [{key, label, genome_count}]}`). The locus response ADDS
#:     `group_anchor` (`null` | `{axis, key, label, catalogue_genome_count, locus_genome_count}`) and each listed
#:     arrangement `group_genome_count` (`null` without `?group=`); the arrangement page's rows ADD it too.
#:     Enumerated, as 4, 8 and 9 are.
RESPONSE_SHAPE_VERSION = 11

#: Arrangements per page past the display cut.
ARRANGEMENT_PAGE_LIMIT = 50


def _immutable(payload, pangenome_id: int | None, *, data_version: str | None = None):
    """Attach the caching headers every response of a built catalogue is entitled to.

    ⛔ **The two LIST routes used to get no validator at all.** `/species` and `/catalogues` pass
    `pangenome_id=None` — they are about every catalogue, so no single id identifies them — and the
    old guard simply skipped the header. They were served `max-age=86400` with nothing to
    revalidate against: strictly worse than the 2026-10-25 incident this mechanism was built for,
    where the stale response at least had a tag.

    ⭐ **They now carry a CONTENT DIGEST, and a shape version alone would have been wrong.** Their
    bodies change when a catalogue is ingested, published or hidden, or when a cohort is relabelled
    — all database edits, with no deploy and no shape change. A `"list-v4"` tag would not move for
    any of them, and re-keying the cohorts is exactly what the next stage does. The digest moves
    whenever any byte does, which is both shape-correct and data-correct, and it is what
    `backend/README.md` already described.

    ⚠ **This is defence in depth and changes no behaviour today.** Nothing in the stack answers
    `304`: Flask does not call `make_conditional`, there is no `after_request`, and nginx does not
    cache. Inside `max-age` a browser does not revalidate at all. The tag matters to an
    intermediary, to `curl`, and to the day conditional handling is switched on — at which point a
    shape-only tag on these two routes would have pinned a permanently stale picker.
    """
    response = jsonify(payload)
    response.headers["Cache-Control"] = CACHE_CONTROL
    if pangenome_id is not None:
        # ⛔ The shape version is IN the tag: the body changes when the pangenome changes OR when a
        # release changes what the response carries, and only the first of those used to be here.
        # ⚠ `data_version` is for a response whose body can change WITHOUT the pangenome id moving: the
        # served predictions are loaded into an existing catalogue by their own stage, so the catalogue's
        # load fingerprint (`Pangenome.served_annotation_fingerprint`: state, version and the file's
        # sha256) joins the tag, with each donor catalogue's published state
        # (`served_annotation_service.predictions_data_version`). The version alone did not move when a
        # corrected file was reloaded under it (review of 9cfa481;
        # `a-validator-must-track-shape-not-just-data`). ⛔ What it does NOT do:
        # reach a browser inside `max-age`, which never asks — see `CACHE_CONTROL`.
        suffix = f"-{data_version}" if data_version else ""
        response.headers["ETag"] = f'"{pangenome_id}-v{RESPONSE_SHAPE_VERSION}{suffix}"'
    else:
        digest = blake2b(response.get_data(), digest_size=8).hexdigest()
        response.headers["ETag"] = f'"{digest}-v{RESPONSE_SHAPE_VERSION}"'
    return response


def _session():
    return current_app.extensions["bacatlas_database"].session()


def _not_found(message: str, *, missing: str | None = None):
    """⚠ A named 404, never an empty 200 — see the module docstring.

    ⭐ ``missing`` says WHAT was not found where a client must act on it rather than print it: `"group"` for a
    `?group=` the catalogue does not hold. The page probes a hash ending in `r` with the reader's group, and reads a
    404 on the whole string as *"not a locus, so the `r` is a direction"* — an unknown GROUP is a different answer,
    and the sentence alone could only be told apart by parsing it. Absent on every other 404.
    """
    body = {"error": "not_found", "detail": message}
    if missing is not None:
        body["missing"] = missing
    return jsonify(body), 404


@species_blueprint.get("/species")
def get_species():
    """Every species and the pangenome it serves. Replaces `published.tsv`."""
    with _session() as session:
        rows = list_published_species(session)
        return _immutable(
            {
                "species": [
                    {
                        "key": species.species_key,
                        "scientific_name": species.scientific_name,
                        "ncbi_taxonomy_id": species.ncbi_taxonomy_id,
                        # ⭐ `family` | `genus` | `species` | `subspecies` — the page's level control reads it.
                        "taxonomic_rank": species.taxonomic_rank,
                        # ⭐ The taxon one rank up, by key (`kp` → `klebsiella`); `null` where none is recorded.
                        "parent_key": parent_key,
                        # ⚠ A species with nothing published is LISTED, with `null`. Filtering it
                        # out would read as though the species did not exist.
                        "published": pangenome is not None,
                        "genome_count": pangenome.genome_count if pangenome else None,
                        "gene_count": pangenome.gene_count if pangenome else None,
                        "locus_count": pangenome.locus_count if pangenome else None,
                        # ⭐ The species' DEFAULT catalogue — what a bare species request resolves
                        # to, and the key a page should address once it has followed one. The full
                        # menu is `GET /catalogues`.
                        # ⚠ This replaced a field called `model_label` that was a hardcoded `None`.
                        # A name that describes something other than its content is worse than an
                        # absent field, and nothing read it.
                        "catalogue_key": pangenome.catalogue_key if pangenome else None,
                    }
                    for species, pangenome, parent_key in (
                        (row.species, row.pangenome, row.parent_key) for row in rows
                    )
                ]
            },
            None,
        )


@species_blueprint.get("/catalogues")
def get_catalogues():
    """Every catalogue on offer — what the COHORT picker is built from.

    ⭐ A species appears once per catalogue it holds. `is_default` marks the one a bare species
    request resolves to; `key` is what a URL should carry to pin this catalogue.

    ⛔ **THE AXIS IS THE COHORT, NOT THE MODEL (David, 2026-10-27).** The option a reader picks names
    the genomes — `Kp AMR — 100 genomes` — and the model is one free-text `model_label` the footer
    prints, *"not explained in any more detail than that. Just allows cross reference."* The old
    `model: {key, label, step_count, exclusivity_form}` block is gone; the only part of it anything
    rendered was `step_count`, in the picker's own option text.

    ⚠ **`cohort.genome_count` is the ROSTER's N, not `pangenome.genome_count`**, and they are
    different facts: the roster is the prevalence denominator, *passed, never inferred*, while the
    pangenome's is what that run modelled. The option text is composed from the cohort's, because
    the cohort is what the option names. Both ship; `test_the_two_genome_counts_agree_on_every_
    offered_catalogue` asserts they have not diverged rather than assuming they cannot.

    ⚠ Listed from `pangenome.is_published`, which means *offer this one*, NOT
    `default_pangenome_id`. A catalogue that is loaded but not offered is reachable by key and absent
    from the menu — which is how a catalogue is staged before anyone is shown it.
    """
    with _session() as session:
        rows = list_catalogues(session)
        return _immutable(
            {
                "catalogues": [
                    {
                        "key": row.pangenome.catalogue_key,
                        "species": {
                            "key": row.species.species_key,
                            "scientific_name": row.species.scientific_name,
                            # ⭐ The LEVEL this catalogue is filed under: the level control offers the distinct
                            # ranks of the catalogues listed here, and the microbe list only that level's.
                            "taxonomic_rank": row.species.taxonomic_rank,
                        },
                        "cohort": {
                            "key": row.cohort.collection_key,
                            "label": row.cohort.collection_label,
                            "genome_count": row.cohort.genome_count,
                        },
                        "model_label": row.pangenome.model_label,
                        "is_default": row.species.default_pangenome_id
                        == row.pangenome.pangenome_id,
                        "genome_count": row.pangenome.genome_count,
                        "gene_count": row.pangenome.gene_count,
                        "locus_count": row.pangenome.locus_count,
                        "run_id": row.pangenome.run_id,
                        # ⭐ The axis the catalogue's page anchors on (`species` on a genus catalogue), or `null`.
                        "group_axis": row.pangenome.group_axis,
                    }
                    for row in rows
                ]
            },
            None,
        )


@species_blueprint.get("/catalogues/<species_key>")
@species_blueprint.get("/species/<species_key>")
def get_species_catalogue(species_key: str):
    """The census, the model provenance and the landing locus — everything before a locus."""
    with _session() as session:
        try:
            # A hyphen means a catalogue key and pins the model; a bare species follows its default.
            # Same rule as `_resolve_pangenome`, and the two must not drift apart.
            catalogue = (
                load_catalogue(session, species_key)
                if "-" in species_key
                else load_species_catalogue(session, species_key)
            )
        except SpeciesNotPublished as error:
            return _not_found(str(error))
        pangenome = catalogue.pangenome
        return _immutable(
            {
                "species": {
                    "key": catalogue.species.species_key,
                    "scientific_name": catalogue.species.scientific_name,
                },
                "pangenome": {
                    # ⭐ The key this catalogue is addressed by. Without it a page that followed a
                    # bare species cannot name what it was given, so it cannot pin the address to
                    # the clustering the reader is actually looking at — and it cannot be
                    # reconstructed from (species, model) either, because that pair is not unique
                    # and `catalogue_key_for` admits deliberate keys like `ecoli-sensitive`.
                    "catalogue_key": pangenome.catalogue_key,
                    "run_id": pangenome.run_id,
                    "genome_count": pangenome.genome_count,
                    "gene_count": pangenome.gene_count,
                    "locus_count": pangenome.locus_count,
                    # ⛔ `built_at` is NULL on all four loaded catalogues — nothing in `ingest`
                    # writes it — so the footer printed "built —" and the page could not answer
                    # "is this current?", which is the whole complaint it exists to settle.
                    # `ingested_at` IS populated (2026-09-25 for the nuna4 pair) and is the honest
                    # answer to "how old is the catalogue THIS stack is serving": when it was loaded.
                    # Both ship; the footer prefers whichever it has.
                    "built_at": pangenome.built_at,
                    "ingested_at": (
                        pangenome.ingested_at.isoformat() if pangenome.ingested_at else None
                    ),
                    "git_sha": pangenome.git_sha,
                    # ⭐ **The model, as ONE string, and the COHORT it was run over** — the two
                    # facts the footer and the picker now need. `exclusivity_form` was here and is
                    # gone with the model axis; nothing ever rendered it (`types.ts` declared it,
                    # no component read it), and the columns behind it go in the same stage.
                    "model_label": pangenome.model_label,
                    "cohort": {
                        "key": catalogue.cohort.collection_key,
                        "label": catalogue.cohort.collection_label,
                        "genome_count": catalogue.cohort.genome_count,
                    },
                    # ⚠ An absent section is NAMED. The page prints these rather than showing an
                    # empty panel, so an omission is never mistaken for a measured zero.
                    "omitted_sections": pangenome.omitted_sections or {},
                    # ⭐ **How many genomes sit in each anchor source group.** Here and not on the
                    # picker's own route because it needs a GROUP BY, and the picker is budgeted at
                    # one statement and asserted to contain none — it fires on every keystroke. The
                    # shell is the one route permitted to aggregate over the catalogue, is fetched
                    # once and is cacheable. ⛔ Zeros are PRESENT: an absent key cannot be told from
                    # one the server forgot to compute, and "this catalogue holds no complete NCBI
                    # genomes" is the true answer on every catalogue loaded today.
                    "genome_source_groups": {
                        group.value: count
                        for group, count in count_genome_source_groups(session, pangenome).items()
                    },
                },
                # ⛔ **`model`, `steps` and `provenance_rows` ARE GONE FROM THE WIRE (2026-10-27).**
                # `model` and `steps` were read by no component on either side — declared in
                # `types.ts` and consumed nowhere, and the frozen pages render their provenance
                # server-side from nuna's `render_page`, so they never saw these at all. The nine
                # decoded `provenance_rows` were the footer's `<dl>`; the footer now prints the
                # model label, the run id and the build stamps, which is what David asked for.
                #
                # ⭐ **`pangenome.provenance_rows` is still STORED, and that is deliberate.** The
                # payload-rebuild oracle diffs `meta`, and `meta.provenance` is in it — so the
                # column is what keeps the manifest chain checkable even though nothing renders it.
                # Not serving a stored column and not storing it are different decisions.
                "prevalence_census": catalogue.prevalence_census,
                # ⭐ The same bands counted by GENE. Divided by `genome_count` this is the page's
                # "per genome" line, and its three parts sum to the whole by construction.
                "prevalence_gene_census": catalogue.prevalence_gene_census,
                "audit_headline": catalogue.audit_headline,
                # ⭐ How long each footer residual list is, counted inside the census statement from the
                # SAME two clauses the list endpoint selects with — so a closed list's summary cannot
                # promise a count its rows do not hold. ⚠ Both are 0 on a catalogue audited before
                # 2026-11-26, whose new columns are NULL: such a catalogue lists nothing, and says so.
                "residual_locus_counts": catalogue.residual_locus_counts,
                # ⛔ `map_projections` was REPLACED, not renamed. It carried a UMAP over every
                # locus's MEDOID, that fit's extent and scale, a whole-catalogue sprite descriptor,
                # and a null baseline sampled over random pairs of MEDOIDS. All of it described a
                # construction that reduced a locus to one member.
                "similarity_baselines": [
                    {
                        "representation": baseline.representation.value,
                        "form": baseline.similarity_form,
                        # ⛔ The random GENE-pair floor, and NOT the retired medoid null: on the
                        # published ecoli catalogue those sit at 0.0587 and 0.0651, close enough to
                        # look interchangeable and not be. Without it a cosine has no scale — ESM's
                        # floor is ~0.742 and Bacformer's ~0.059, so the same 0.41 reads oppositely.
                        "floor_median": baseline.floor_median,
                        # ⭐ Its spread, so the card can draw a box rather than a bare tick: a median
                        # alone cannot say whether 0.41 sits far outside random or inside its
                        # shoulder. `null` where the run's audit JSON was not beside its CSV.
                        "floor_p25": baseline.floor_p25,
                        "floor_p75": baseline.floor_p75,
                        "floor_p99": baseline.floor_p99,
                        # ⭐ The other half of "p12 of 12,104 loci".
                        "measurable_locus_count": baseline.measurable_locus_count,
                        "neighbour_knn_k": baseline.neighbour_knn_k,
                        # ⛔ What the within- and nearest-locus numbers ARE: a median over every pair
                        # (the full audit) or the exact mean over every pair of embedded members (the
                        # lean producer). The card's sentence is chosen by this, never assumed.
                        "estimator": pair_estimator(pangenome.omitted_sections, baseline.representation.value),
                        "unmeasured_views": unmeasured_views(
                            pangenome.omitted_sections, baseline.representation.value
                        ),
                    }
                    for baseline in catalogue.similarity_baselines
                ],
                "landing_locus": catalogue.landing_locus_label,
                "example_loci": catalogue.example_locus_labels,
                "example_locus_rows": catalogue.example_locus_rows,
                # ⭐ The "Anchor to …:" row's data (David, 2026-12-10): the axis and its groups in display order, or
                # `null` — and then the page REMOVES the control rather than disabling it. Here because the shell
                # is the one route allowed to read a catalogue-wide list; the members stay in the database.
                "group_axis": (
                    None
                    if pangenome.group_axis is None
                    else {
                        "axis": pangenome.group_axis,
                        "groups": [
                            {"key": group.key, "label": group.label, "genome_count": group.genome_count}
                            for group in catalogue.groups
                        ],
                    }
                ),
            },
            pangenome.pangenome_id,
            # ⚠ NO served fingerprint here, deliberately: the served stage writes nothing this body carries
            # (since 2026-11-14 it no longer touches `omitted_sections`, which this route serialises). A
            # served field added to this body must add `data_version=pangenome.served_annotation_fingerprint()`.
            # ⛔ The GROUPS are a different matter: `--stage genome-groups` rewrites `group_axis` above without
            # moving the pangenome id, so a grouped catalogue's tag carries their fingerprint. Its shell tag then
            # differs from its genome listing's — correctly, because the listing carries no group data. An
            # ungrouped catalogue's shell and listing still share one tag (`test_genome_listing_endpoint`).
            data_version=(
                None
                if pangenome.group_axis is None
                else group_listing_fingerprint(pangenome.group_axis, catalogue.groups)
            ),
        )


@species_blueprint.get("/catalogues/<species_key>/audit/residual-loci")
@species_blueprint.get("/species/<species_key>/audit/residual-loci")
def get_audit_residual_loci(species_key: str):
    """Two lists of measured facts (David, 2026-11-26), each clickable.

    The loci grouped by neither MMseqs nor a shared Pfam architecture, and the loci where at most 95 %
    of genes share one Pfam architecture. Fetched when the footer's list is opened. ⚠ The two lists are
    NOT disjoint: a locus can be both, and it then appears in both. Their counts ride on the shell
    (`residual_locus_counts`), from the same two clauses (`audit_residual_service`).
    """
    with _session() as session:
        try:
            pangenome = _resolve_pangenome(session, species_key)
        except SpeciesNotPublished as error:
            return _not_found(str(error))
        residuals = load_audit_residuals(session, pangenome_id=pangenome.pangenome_id)

        def rows(entries):
            return [
                {
                    "label": entry.label,
                    "display_name": entry.display_name,
                    "prevalence_band": entry.prevalence_band,
                    "gene_count": entry.gene_count,
                    "uniref50_family_count": entry.uniref50_family_count,
                    "pfam_architecture_count": entry.pfam_architecture_count,
                    # ⭐ The fact each list is about, so a row states its own reason: genes on the
                    # commonest Pfam domain set (of `gene_count`, ALL genes), and the ESM number the
                    # card quotes for a locus grouped by neither MMseqs nor a shared architecture.
                    "pfam_dominant_domain_gene_count": entry.pfam_dominant_domain_gene_count,
                    "esm_member_similarity_p05": entry.esm_member_similarity_p05,
                    "syntenic_a5": entry.syntenic_a5,
                    # ⚠ DISTANCES, as stored. The footer has always shown similarities; the client
                    # converts, exactly as it does for the locus card, so there is one conversion.
                    # ⛔ SIMILARITIES now, not distances: the client used to convert with
                    # `1 − d` and there is nothing left to convert. The numbers behind them are a
                    # median over every within-locus gene pair and the highest such median against
                    # another locus, not a member's distance to one gene.
                    "esm_within_similarity": entry.esm_within_similarity,
                    "esm_nearest_similarity": entry.esm_nearest_similarity,
                }
                for entry in entries
            ]

        return _immutable(
            {
                "esm_only": rows(residuals.esm_only),
                "pfam_architecture_not_shared": rows(residuals.pfam_architecture_not_shared),
            },
            pangenome.pangenome_id,
        )


def _resolve_catalogue_genome(session, pangenome, sample_id: str) -> int | None:
    """A genome of THIS pangenome's collection, by sample id — or `None`. One statement.

    ⛔⛔ **The collection, not the species.** The database holds 122 ecoli and 158 kp genomes against
    100-genome pangenomes, so a species-scoped lookup still resolved 22 + 58 genomes this catalogue
    never modelled. Anchored, one read as *"anchored — this genome has no gene at this locus"*; on the
    Sequence tab as `genes: []`, *"has no gene here"* — a claim about a genome this pangenome says
    nothing about at all. (First unscoped, then species-scoped in `acb8ea4`, which still left these.)
    """
    from bacatlas_backend.models.genome_collection import GenomeCollectionMembership

    return session.execute(
        select(Genome.genome_id)
        .join(GenomeCollectionMembership, GenomeCollectionMembership.genome_id == Genome.genome_id)
        .where(
            Genome.sample_id == sample_id,
            GenomeCollectionMembership.genome_collection_id == pangenome.genome_collection_id,
        )
    ).scalar_one_or_none()


def _resolve_requested_group(session, pangenome):
    """The group `?group=` names, `None` when none is asked for — or `GroupNotFound`, which the route makes a 404.

    ⚠ An empty `?group=` is no group, as an empty `?anchor=` is no anchor: the control's "all genomes" option.
    """
    group_key = request.args.get("group")
    if not group_key:
        return None
    return resolve_group(session, pangenome, group_key)


def _resolve_pangenome(session, species_key: str):
    """The catalogue this request addresses — a catalogue key if it is one, else a species' default.

    ⭐ **Both forms share one path segment, and they cannot collide.** `ecoli-nuna5` names a
    catalogue exactly; `ecoli` names a species and gets whatever that species currently serves.
    Catalogue keys always contain a hyphen and species keys never do — which is the same property
    that makes the keys prefix-free, doing a second job here.

    ⚠ The difference is not cosmetic: a request naming a catalogue is PINNED and keeps meaning the
    same clustering after the default moves, which is the whole point of putting the model in the
    URL. A request naming a species deliberately follows the default.

    ⛔ One statement either way. See `resolve_published_pangenome` for what this used to cost every
    route.
    """
    if "-" in species_key:
        return resolve_catalogue(session, species_key)
    return resolve_published_pangenome(session, species_key)


# ⛔ `GET /species/<key>/map/<rep>/scatter.png` was DELETED on 2026-09-24 with the whole-catalogue
# sprite it served. It was the only endpoint here that did not return JSON.
#
# ⚠ Worth keeping if a catalogue-wide picture ever returns: its ETag was the CONTENT digest and not the
# pangenome id, because an image is cached hard and for a long time by browsers and proxies we do not
# control, so a re-render under the same id had to be able to invalidate it.


@species_blueprint.get("/catalogues/<species_key>/loci/<path:locus_label>")
@species_blueprint.get("/species/<species_key>/loci/<path:locus_label>")
def get_locus(species_key: str, locus_label: str):
    """⭐ The hot path. One round trip, and the popover is then offline.

    `anchor` names a genome by `sample_id`; given one, the arrangement that genome carries is
    included even if it sits past the display cap.
    """
    with _session() as session:
        try:
            pangenome = _resolve_pangenome(session, species_key)
        except SpeciesNotPublished as error:
            return _not_found(str(error))

        anchor_genome_id = None
        anchor = request.args.get("anchor")
        projected = request.args.get("projected")
        # ⛔ One genome is anchored at a time, and the two are DIFFERENT relations to this
        # pangenome — a member and a genome placed beside it. Serving both would have to pick one
        # silently, so it is a named 400 instead.
        if anchor and projected:
            return (
                jsonify(
                    error="anchor and projected are mutually exclusive: a genome is either one of "
                    "this pangenome's modelled genomes or one placed onto it afterwards, and the "
                    "page anchors to one genome at a time"
                ),
                400,
            )
        if anchor:
            anchor_genome_id = _resolve_catalogue_genome(session, pangenome, anchor)
            if anchor_genome_id is None:
                return _not_found(f"no genome {anchor!r} in the {species_key!r} catalogue")

        projected_genome_id = None
        if projected:
            projected_genome_id = resolve_projected_genome(session, pangenome.pangenome_id, projected)
            # ⚠ A genome that EXISTS but was never projected is a 404 that says which, rather than
            # an empty 200 — the database holds 22 ecoli and 58 kp genomes in neither the collection
            # nor any projection, and a blank answer for one reads as "it has nothing here".
            if projected_genome_id is None:
                return _not_found(
                    f"no genome {projected!r} placed on the {species_key!r} catalogue — it is not one "
                    "of the genomes projected onto this pangenome"
                )

        # ⭐ The GROUP anchor (`?group=`): independent of the genome anchor above, and both may be given — the
        # genome decides which arrangement is drawn, the group decides the order and the fill. ⛔ A named 404 for
        # a catalogue with no axis or a key its axis does not hold, never a silent ungrouped 200.
        try:
            group = _resolve_requested_group(session, pangenome)
        except GroupNotFound as error:
            return _not_found(str(error), missing="group")

        try:
            detail = load_locus_detail(
                session,
                pangenome_id=pangenome.pangenome_id,
                node_label=locus_label,
                anchor_genome_id=anchor_genome_id,
                projected_genome_id=projected_genome_id,
                group=group,
            )
        except LocusNotFound as error:
            return _not_found(str(error))

        payload = serialise_locus_detail(detail, reference_names(session))
        payload["resolved_neighbour_count"] = detail.resolved_neighbour_count
        # ⛔ A grouped body changes when `--stage genome-groups` re-runs, which moves no pangenome id.
        return _immutable(
            payload, pangenome.pangenome_id, data_version=group_fingerprint(group) if group is not None else None
        )


@species_blueprint.get("/catalogues/<species_key>/loci/<path:locus_label>/arrangements")
@species_blueprint.get("/species/<species_key>/loci/<path:locus_label>/arrangements")
def get_locus_arrangements(species_key: str, locus_label: str):
    """Arrangements past the display cut — the full scroller, paged."""
    with _session() as session:
        try:
            pangenome = _resolve_pangenome(session, species_key)
        except SpeciesNotPublished as error:
            return _not_found(str(error))
        try:
            group = _resolve_requested_group(session, pangenome)
        except GroupNotFound as error:
            return _not_found(str(error), missing="group")
        offset = max(0, request.args.get("offset", default=0, type=int))
        # ⭐ With a group, the page is cut from GROUP order — the order the locus response lists in — and each row
        # carries its `group_genome_count`. One statement more, for every arrangement's count.
        # ⛔ The page resolves ITS OWN rows' neighbours (`load_arrangement_page_view`). It used to borrow the locus
        # view's with no arrangement listed, so every named slot of every page row read "outside_catalogue".
        try:
            page = load_arrangement_page_view(
                session,
                pangenome_id=pangenome.pangenome_id,
                node_label=locus_label,
                offset=offset,
                limit=ARRANGEMENT_PAGE_LIMIT,
                group=group,
            )
        except LocusNotFound as error:
            return _not_found(str(error))
        return _immutable(
            {
                "arrangements": [
                    serialise_arrangement(arrangement, page.neighbour_display_rows, page.group_genome_counts)
                    for arrangement in page.arrangements
                ],
                "offset": offset,
                "total": page.locus.total_arrangement_count,
            },
            pangenome.pangenome_id,
            data_version=group_fingerprint(group) if group is not None else None,
        )


@species_blueprint.get("/catalogues/<species_key>/loci/<path:locus_label>/function")
@species_blueprint.get("/species/<species_key>/loci/<path:locus_label>/function")
def get_locus_function(species_key: str, locus_label: str):
    """The Function tab — fetched on tab open, not on every walk.

    ⭐⭐ **Its predictions are annotation-transfer's** (`predictions` — v0.1, or v0.2 from 2026-11-23, named
    by `annotation_model_label`), which REPLACED the 5-nearest-loci ladder on 2026-11-14 (David): one donor
    per claim, served only at a calibrated accuracy of 0.80 or more, each call carrying its OWN number and
    no band. `predictions.state` says where the catalogue stands (`not_loaded`, `none_produced`, `loaded`,
    or `unknown_model` for a version this build does not register); a locus the model declined gets an
    empty `calls` beside the version that declined it. Each donor says whether its catalogue is published
    on this site (`catalogue_published`), which is when the page may link to it. ⛔ The ladder's
    `calibration` block and the walk's
    `walk`/`candidate` went with it; the measurement itself survives in
    `instruments/annotation_transfer.py`, which other code reads.

    ⛔ **It no longer carries `go_verdicts`, and that is a retirement rather than an omission**
    (David, 2026-10-05). The verdict was `worst_relation` — Pfam's domain-architecture comparator —
    applied to GO slim classes with no ontology: `goslim_metagenomics` keeps `membrane`, `plasma
    membrane` and `outer membrane` as siblings, and the three namespace ROOTS besides, so two genes
    making compatible statements at different depths scored `disjoint`. 11 of the 43 `disjoint`
    verdicts in the two catalogues involve a root — a term that is an ancestor of everything.
    ⚠ The columns, the enum and the ingest stay: `instruments/payload_serialiser.py` writes the
    verdict into the STATIC payload the published pages read, and `test_catalogue_parity` pins the
    two to each other. This route simply stops serving it.

    ⭐ And its **propagation** base rate, which rides INSIDE `inference` on each vocabulary's `own`
    call, because it qualifies one node's call (how often that call covers the members not carrying
    it) rather than the catalogue as a whole.
    """
    with _session() as session:
        try:
            pangenome = _resolve_pangenome(session, species_key)
        except SpeciesNotPublished as error:
            return _not_found(str(error))
        try:
            detail = load_locus_detail(
                session,
                pangenome_id=pangenome.pangenome_id,
                node_label=locus_label,
                arrangement_limit=0,
            )
        except LocusNotFound as error:
            return _not_found(str(error))
        locus = detail.locus
        grouped = load_function_block(session, locus_id=locus.locus_id)
        names = reference_names(session)
        predictions = load_predictions(session, pangenome=pangenome, locus=locus)
        return _immutable(
            {
                "inference": load_inference(
                    session, pangenome_id=pangenome.pangenome_id, locus=locus
                ),
                # ⛔ Separate from `annotations` and `inference`, never merged into either: those are
                # what this node's genes SAY, this is what the annotation model PREDICTS, and a reader
                # cannot be left to tell them apart by context.
                "predictions": predictions,
                "annotations": {
                    kind: [serialise_annotation_entry(entry, names) for entry in entries]
                    for kind, entries in grouped.items()
                },
                # ⛔ Coverage BEFORE every verdict, and against the LOCUS size — a share against the
                # annotated subset would read 100 % where one gene in forty carries a label.
                "coverage": {
                    "gene_count": locus.member_gene_count,
                    "cog_annotated_gene_count": locus.cog_annotated_member_count,
                    # ⛔ A COUNT, never a relation: COG ids are single-valued per gene, so two in one
                    # locus is an ordinary consequence of grouping above family level.
                    "cog_distinct_id_count": locus.cog_distinct_id_count,
                    "modal_cog_categories": locus.modal_cog_categories,
                    "ec_annotated_gene_count": locus.ec_annotated_member_count,
                    "kegg_annotated_gene_count": locus.kegg_annotated_member_count,
                    "go_annotated_gene_count": {
                        "molecular_function": locus.go_annotated_member_count_molecular_function,
                        "biological_process": locus.go_annotated_member_count_biological_process,
                        "cellular_component": locus.go_annotated_member_count_cellular_component,
                    },
                },
            },
            pangenome.pangenome_id,
            # ⛔ The load fingerprint AND every donor catalogue's published state: each changes this body
            # without moving the pangenome id (`predictions_data_version`).
            data_version=predictions_data_version(pangenome, predictions),
        )


@species_blueprint.get("/catalogues/<species_key>/genomes/<sample_id>/loci/<path:locus_label>/sequence")
@species_blueprint.get("/species/<species_key>/genomes/<sample_id>/loci/<path:locus_label>/sequence")
def get_gene_sequence(species_key: str, sample_id: str, locus_label: str):
    """⭐ The Sequence tab — a gene's DNA, its flanks and its protein, sliced from the original GFF.

    ⚠ **~5 kB out, where the published page pulled 1.3 MB in.** It had to: GitHub Pages applies
    `Range` to the compressed stream, so the browser fetched whole `.nseq` files and decoded DNA
    itself. A server slices the file Bakta wrote, and the custom format is retired rather than ported.

    ⛔ **Three different answers, and they must never look alike.** A genome with no gene at this
    locus is an ANSWER (`genes: []`); a gene whose bases could not be read is a FAILURE with a named
    reason; a locus or genome that does not exist is a 404. The published page's own rule, at
    `app.js:4604`: *"a sequence panel that fails silently is one a reader will read as 'this genome
    has nothing here', which is a different claim and a false one."*
    """
    with _session() as session:
        try:
            pangenome = _resolve_pangenome(session, species_key)
        except SpeciesNotPublished as error:
            return _not_found(str(error))

        genome_id = _resolve_catalogue_genome(session, pangenome, sample_id)
        if genome_id is None:
            return _not_found(f"no genome {sample_id!r} in the {species_key!r} catalogue")
        locus_id = session.execute(
            select(Locus.locus_id).where(
                Locus.pangenome_id == pangenome.pangenome_id, Locus.node_label == locus_label
            )
        ).scalar_one_or_none()
        if locus_id is None:
            return _not_found(f"no locus {locus_label!r} in {species_key}")

        # ⭐ One provider per application (`build_sequence_provider`), because it holds the
        # parsed-genome cache. ⚠ "No store configured" is now the provider's own named failure
        # rather than a branch here: it reports WHICH of the three ways it happened, which a
        # `KeyError` on one root key could not.
        sequence_provider = current_app.extensions[SEQUENCE_PROVIDER_KEY]

        try:
            rows = load_gene_sequences(
                session,
                pangenome_id=pangenome.pangenome_id,
                node_label=locus_label,
                sample_id=sample_id,
                sequence_provider=sequence_provider,
            )
        except SequenceUnavailable as error:
            # ⛔ 503, not 404 and not an empty list: the gene is there and we could not read it.
            # ⚠ `Retry-After` ONLY when the failure is transient. Sending it for a genome ATB does
            # not have invites a client to poll forever for something that will never arrive.
            headers = {"Retry-After": "5"} if error.is_retryable else {}
            return jsonify({"error": "sequence_unavailable", "detail": str(error)}), 503, headers

        return _immutable(
            {
                "genome": {"sample_id": sample_id},
                "locus": {"label": locus_label},
                # ⭐ A LIST, because rho > 1 puts one genome in a locus twice — and an empty one is
                # the answer "this genome has no gene here", not a failure.
                "genes": [serialise_gene_sequence(row) for row in rows],
            },
            pangenome.pangenome_id,
        )


@species_blueprint.get("/catalogues/<species_key>/search")
@species_blueprint.get("/species/<species_key>/search")
def get_search(species_key: str):
    """Substring search, with the same semantics the page has today. Replaces the 3.0 MB `HAY`."""
    with _session() as session:
        try:
            pangenome = _resolve_pangenome(session, species_key)
        except SpeciesNotPublished as error:
            return _not_found(str(error))
        limit = min(request.args.get("limit", default=DEFAULT_RESULT_LIMIT, type=int), 100)
        result = search_loci(
            session,
            pangenome_id=pangenome.pangenome_id,
            query=request.args.get("q", default="", type=str),
            limit=limit,
        )
        return _immutable(
            {
                "query": result.query,
                # ⚠ Which mode answered. A 1–2 character query searches less of the haystack, and a
                # reader is entitled to know that rather than to conclude the catalogue is empty.
                "mode": result.mode,
                "truncated": result.truncated,
                "hits": [
                    {
                        "label": hit.node_label,
                        "display_name": hit.display_name,
                        "best_product": hit.best_product,
                        "gene_count": hit.member_gene_count,
                        "genome_count": hit.member_genome_count,
                        "prevalence_band": hit.prevalence_band,
                        "rank_band": hit.rank_band,
                    }
                    for hit in result.hits
                ],
            },
            pangenome.pangenome_id,
        )


@species_blueprint.get("/catalogues/<species_key>/genomes")
@species_blueprint.get("/species/<species_key>/genomes")
def get_genomes(species_key: str):
    """The anchor control's list — `meta.genomes` + `anchorSearch` + `GENOME_N`, as one query.

    `q` is a case-insensitive literal substring of the accession (empty matches every genome) and
    `limit` defaults to 100, held to [1, 1000]. ⭐ Two statements whatever either asks for: one to
    resolve the species, one for the genomes — their counts are READ from what ingest stored, never
    aggregated here.

    ⚠ **The ETag stays `"{pangenome_id}"` although `q` and `limit` change the body.** An entity tag
    distinguishes representations of ONE resource (RFC 9110 §8.8.3), and the query string is part of
    the target URI — so `?q=SAMEA2` and `?q=SAMEA3` are two resources, each cached and revalidated
    under its own URI, and for any one URI the body changes only when the pangenome does. Folding `q`
    into the tag would add nothing a cache uses; a cache keyed on the path alone would be broken by
    `max-age` long before any ETag was consulted. `/search` relies on the same reading.
    """
    with _session() as session:
        try:
            pangenome = _resolve_pangenome(session, species_key)
        except SpeciesNotPublished as error:
            return _not_found(str(error))
        requested_group = request.args.get("source_group", type=str)
        try:
            source_group = GenomeSourceGroup(requested_group) if requested_group else None
        except ValueError:
            # ⚠ A named 400, not a silent "all genomes". A typo'd filter that quietly widens the
            # list would show a reader complete-genome rows under an "AllTheBacteria" heading.
            return (
                jsonify(
                    {
                        "error": "unknown_source_group",
                        "detail": f"{requested_group!r} is not a genome source group (have: "
                        f"{', '.join(group.value for group in GenomeSourceGroup)})",
                    }
                ),
                400,
            )
        listing = list_genomes(
            session,
            pangenome,
            query=request.args.get("q", default="", type=str),
            limit=clamp_genome_limit(request.args.get("limit", type=int)),
            source_group=source_group,
        )
        return _immutable(
            {
                "species_key": species_key,
                "query": listing.query,
                "genome_count": listing.genome_count,
                # ⛔ Before the limit. A list cut at the limit must not read as the whole answer.
                "matched_genome_count": listing.matched_genome_count,
                "truncated": listing.truncated,
                # ⚠ Echoed back so a late answer to a superseded filter can be discarded, exactly
                # as `query` already is — the picker switches group and keystrokes race.
                "source_group": source_group.value if source_group else None,
                "genomes": [
                    {
                        "sample_id": genome.sample_id,
                        "collection_genome_ordinal": genome.collection_genome_ordinal,
                        # ⛔ TWO counts, and they are different facts: loci where the genome has a
                        # gene, and loci where it sits in an arrangement — the second is what the
                        # published dropdown printed. They differ for every probe genome.
                        "locus_count": genome.locus_count,
                        "arrangement_locus_count": genome.arrangement_locus_count,
                        # ⭐ Derived, never stored — see `GenomeSourceGroup`. Sent per row so the
                        # list can label a genome even when no filter is applied.
                        "source_group": genome.source_group.value,
                        # ⭐ The names a lab calls it by (its BioSample's strain, isolate, …); `[]` where none.
                        "names": list(genome.names),
                    }
                    for genome in listing.genomes
                ],
            },
            pangenome.pangenome_id,
        )


@species_blueprint.get("/catalogues/<species_key>/projected-genomes")
@species_blueprint.get("/species/<species_key>/projected-genomes")
def get_projected_genomes(species_key: str):
    """⭐ Genomes placed on this catalogue after the model was built — never members of it.

    ⛔ **Every count on this page stays the modelled 100.** These rows are an addition drawn beside
    the model: prevalence, bands, the census, the marginals, arrangement genome counts and the
    genome picker are unchanged by anything here, and the `no-count-change` test asserts it.

    ⚠ The response carries the RULE and both neighbour numbers, because a placement means nothing
    without them: the nearest modelled gene decided the locus, `neighbours_reported` of the nearest
    checked it, and `neighbours_searched` were kept so a wider check can be tried without searching
    again.
    """
    with _session() as session:
        try:
            pangenome = _resolve_pangenome(session, species_key)
        except SpeciesNotPublished as error:
            return _not_found(str(error))

        rows = list_projected_genomes(session, pangenome.pangenome_id)
        payload = {
            "species_key": species_key,
            "genomes": [serialise_projected_genome(row) for row in rows],
            # ⛔ The sentence the page must repeat wherever these genomes appear.
            "caveat": (
                "placed after the model was built: each gene sits on the locus of its nearest "
                "modelled gene, which approximates what the model would have done and is not the "
                "model's own clustering"
            ),
        }
        return _immutable(payload, pangenome.pangenome_id)
