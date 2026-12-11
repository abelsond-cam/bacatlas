"""What each HTTP ROUTE costs — measured at the route, not at the service behind it.

⛔⛔ **Why this file exists.** Every cost test before it measured a SERVICE (`load_locus_detail`,
`search_loci`, `load_gene_sequences`), and every one passed, while every route that is not the shell
was resolving its species through `load_species_catalogue` — the whole shell, including a GROUP BY
over every locus of the species — to learn one integer. A locus click cost ~17 statements against a
budget of 9, and search paid a whole-catalogue aggregation on every keystroke. Nothing could see it,
because the thing measured was not the thing served.

So each budget here is the service's own logical minimum PLUS ONE statement to resolve the species,
derived rather than recorded, and one property is asserted for every route at once: **only the shell
may aggregate over the catalogue.**
"""

from __future__ import annotations

import os

import pytest
from sqlalchemy import create_engine

from bacatlas_backend.application_factory import create_application
from bacatlas_backend.configuration import Configuration
from bacatlas_backend.instruments.annotation_transfer import SUPPORTED_KINDS
from bacatlas_backend.instruments.sql_cost_oracle import SqlCostOracle
from bacatlas_backend.services.function_inference_service import clear_propagation_cache
from bacatlas_backend.services.reference_name_service import (
    clear_gene_ontology_fold_cache,
    clear_reference_name_cache,
)

#: Resolving `species_key` → its published pangenome: one statement, on every route.
SPECIES_RESOLUTION = 1

#: `test_api_endpoints.test_a_locus_view_issues_ONE_statement_PER_TABLE_and_no_more` derives this:
#: NINE tables plus one neighbour-resolution statement. ⚠ It was 9 until 2026-09-24, when the medoid
#: geometry's single table became two — the per-locus similarities and the ranked nearest loci, which
#: have different cardinalities and so are deliberately not joined into one statement.
LOCUS_VIEW_MINIMUM = 10

#: The Function tab on a WARM process: the locus view's own statements plus the species resolution,
#: the function block, the own-call block and the predictions. ⭐ Measured 2026-11-14 after
#: annotation-transfer v0.1 replaced the ladder: 14 on ecoli 2811 / 208 / 243 / 102 and kp 722, 13 on kp
#: 13160. The walk's neighbour read went and the predictions' one statement came, so the warm budget is
#: unmoved.
FUNCTION_TAB_WARM = 14

#: ⭐ What a COLD process adds, each a process-cached reference read paid once — DERIVED, not sampled
#: (review of 9cfa481: a budget of 19 taken from three loci was beaten by 22 at ecoli 208):
#: * the EC and KEGG name tables (`reference_names`);
REFERENCE_NAME_READS = 2
#: * one `pangenome_propagation_rate` read per vocabulary the locus has its own call in — at most all four;
PROPAGATION_READS = len(SUPPORTED_KINDS)
#: * the GO fold (`gene_ontology_term` + `gene_ontology_slim_ancestor`), read where a GO prediction is named.
GO_FOLD_READS = 2

#: The worst case: every one of them at once. ⛔ It was 28 while the tab carried the agreement ladder
#: (`compute_calibration`, a catalogue-wide read of claims and edges — 23 s per worker on kp-71k before
#: 2026-11-14, 5.75 s after). That read is GONE; every statement left is bounded by one locus or is one of
#: the reference reads above. ecoli 208, 243 and 102 reach it exactly: 22 cold, 14 warm.
FUNCTION_TAB_COLD = FUNCTION_TAB_WARM + REFERENCE_NAME_READS + PROPAGATION_READS + GO_FOLD_READS

#: ⭐ What anchoring a GROUP adds to a locus click (`?group=`, David 2026-12-10) — DERIVED, and deliberately two:
#: * the group row (`pangenome_genome_group` by its unique key) — its label, counts and members;
#: * every arrangement's `(rank, member_genome_ids)` at the locus, intersected with the group in Python — the
#:   group's commonest few are chosen from ALL of them, so they cannot be read from the capped listing.
#: ⛔ Neither is an aggregation: `test_ONLY_the_shell_aggregates_over_the_catalogue` holds for the grouped routes too.
#: ⚠ The listing statement is unchanged in number — it names the chosen ranks instead of `rank < 8`.
GROUP_ANCHOR = 2

#: ⭐ The arrangement page ("Show more"), DERIVED: the locus row, the page, and the names of every locus its
#: slots point at — one statement over the page's catalogue ordinals. Plus the species resolution.
#: ⛔ It was 11 on ecoli-probe100 (10 on kp, which has one Pfam statement fewer) until 2026-12-11, because the route
#: built the WHOLE locus view with no arrangement listed to borrow its neighbour names — and with nothing listed the
#: fan-out resolved no ordinal, so every named slot of every page row read `outside_catalogue`. Fixing that made it
#: cheaper, not dearer: the annotations, families, occupants and similarities it paid for went unused.
ARRANGEMENT_PAGE = SPECIES_RESOLUTION + 3

#: ⚠ A genome PROJECTED onto the ecoli catalogue, if one is loaded. The projection is an optional
#: addition to a published catalogue, so these two tests skip rather than fail where none exists —
#: a database without a projection is a valid database.
PROJECTED_SAMPLE_ID = os.environ.get("BACATLAS_PROJECTED_SAMPLE_ID", "SAMN05374479")


@pytest.fixture(scope="module")
def application():
    url = os.environ.get("BACATLAS_DATABASE_URL")
    if not url:
        pytest.skip("BACATLAS_DATABASE_URL is not set — route costs are measured on a loaded database")
    create_engine(url, future=True)
    return create_application(
        Configuration(
            database_url=url,
            artifact_roots={"gff": __import__("pathlib").Path(os.environ["BACATLAS_ROOT_GFF"])}
            if os.environ.get("BACATLAS_ROOT_GFF")
            else {},
        )
    )


def _measure(application, path, **query):
    client = application.test_client()
    with SqlCostOracle(application.extensions["bacatlas_database"].engine) as report:
        response = client.get(path, query_string=query)
    assert response.status_code == 200, (path, response.status_code, response.get_data(as_text=True)[:300])
    return report


def _measure_warm(application, path, **query):
    """⛔ The route measured on a WARM process: one throwaway request first.

    A cold process pays the EC and KEGG name tables once (`reference_names`, `REFERENCE_NAME_READS`). Measuring the
    ungrouped click cold and the grouped one warm let a grouped click carry two extra statements unseen — run alone,
    `test_genome_groups`' equivalent read 10 == 12.
    """
    _measure(application, path, **query)
    return _measure(application, path, **query)


def _catalogue_aggregations(report):
    """Statements that aggregate over `locus` — the census's signature."""
    return [
        record.summary()
        for record in report.statements
        if "GROUP BY" in record.sql.upper() and "FROM locus" in record.sql
    ]


def test_a_locus_CLICK_costs_the_locus_view_plus_one(application):
    # ⚠ WARM: as this module's first test it was the cold one, and read 13 against 11 whenever the module ran alone.
    report = _measure_warm(application, "/api/v1/species/ecoli/loci/2811")
    report.assert_at_most(LOCUS_VIEW_MINIMUM + SPECIES_RESOLUTION, what="one locus click, at the route")


def test_an_ANCHORED_locus_click_adds_exactly_the_genome_lookup(application):
    report = _measure_warm(application, "/api/v1/species/ecoli/loci/2811", anchor="SAMEA103923484")
    report.assert_at_most(
        LOCUS_VIEW_MINIMUM + SPECIES_RESOLUTION + 1, what="one anchored locus click, at the route"
    )


def test_a_PROJECTED_locus_click_adds_the_genome_lookup_and_its_placements(application):
    """⚠ Two statements more than an unanchored click, and they are DIFFERENT statements from the
    anchor's: a projected genome is in no `member_genome_ids`, so it is resolved from
    `projected_genome` and its genes at this locus are read from `projected_gene_placement`. Both
    are index scans on `(pangenome_id, …)` — the point of the budget is that neither grows with the
    catalogue."""
    report = _measure(
        application, "/api/v1/species/ecoli/loci/2811", projected=PROJECTED_SAMPLE_ID
    )
    report.assert_at_most(
        LOCUS_VIEW_MINIMUM + SPECIES_RESOLUTION + 2, what="one projected locus click, at the route"
    )


@pytest.fixture(scope="module")
def grouped(application):
    """A catalogue with a group axis, one of its groups, and its locus with the MOST arrangements — or a skip.

    ⚠ A database without a grouped catalogue is valid (the axis is loaded by its own stage), so this skips and the
    census names it; `test_genome_groups` holds the same budget on the schema probe, where it always runs.
    """
    from sqlalchemy import text

    with application.extensions["bacatlas_database"].engine.connect() as connection:
        row = connection.execute(
            text(
                "SELECT p.catalogue_key, g.group_key, "
                "  (SELECT l.node_label FROM locus l WHERE l.pangenome_id = p.pangenome_id "
                "   ORDER BY l.total_arrangement_count DESC, l.node_label LIMIT 1) AS label "
                "FROM pangenome p JOIN pangenome_genome_group g "
                "  ON g.pangenome_id = p.pangenome_id AND g.axis = p.group_axis "
                "ORDER BY p.catalogue_key, g.display_order LIMIT 1"
            )
        ).one_or_none()
    if row is None:
        pytest.skip("no catalogue here anchors on a group axis; run `ingest --stage genome-groups`")
    return row


def test_a_GROUPED_locus_click_adds_exactly_the_group_and_its_counts(application, grouped):
    """⚠ Against the SAME locus unanchored, both measured WARM, so the two counts differ by the group alone — and by
    EXACTLY `GROUP_ANCHOR`: an `at_most` here would let one statement more than the derivation pass. The absolute
    bound alone is loose wherever a locus skips a statement (no Pfam to name, no adjacent pair to bridge)."""
    path = f"/api/v1/catalogues/{grouped.catalogue_key}/loci/{grouped.label}"
    plain = _measure_warm(application, path)
    report = _measure_warm(application, path, group=grouped.group_key)
    assert report.statement_count == plain.statement_count + GROUP_ANCHOR, "\n".join(
        record.summary() for record in report.statements
    )
    report.assert_at_most(
        LOCUS_VIEW_MINIMUM + SPECIES_RESOLUTION + GROUP_ANCHOR, what="one GROUPED locus click, at the route"
    )
    assert _catalogue_aggregations(report) == []
    assert not [record.summary() for record in report.statements if "unnest" in record.sql.lower()]


def test_an_arrangement_PAGE_is_the_locus_row_the_page_and_its_names(application):
    """⛔ EXACTLY `ARRANGEMENT_PAGE` on a locus whose page has named slots — so the names statement is really issued.

    A page with no slot pointing at a catalogue locus would skip it and pass `at_most` with one statement to spare.
    """
    path = "/api/v1/species/ecoli/loci/2811/arrangements"
    report = _measure_warm(application, path)
    body = application.test_client().get(path).get_json()
    assert any(slot["locus"] is not None for row in body["arrangements"] for slot in row["slots"])
    assert report.statement_count == ARRANGEMENT_PAGE, "\n".join(record.summary() for record in report.statements)
    assert _catalogue_aggregations(report) == []


def test_a_GROUPED_arrangement_page_adds_the_same_two(application, grouped):
    path = f"/api/v1/catalogues/{grouped.catalogue_key}/loci/{grouped.label}/arrangements"
    plain = _measure_warm(application, path)
    report = _measure_warm(application, path, group=grouped.group_key)
    assert plain.statement_count == ARRANGEMENT_PAGE, "\n".join(record.summary() for record in plain.statements)
    assert report.statement_count == ARRANGEMENT_PAGE + GROUP_ANCHOR, "\n".join(
        record.summary() for record in report.statements
    )
    assert _catalogue_aggregations(report) == []
    assert not [record.summary() for record in report.statements if "unnest" in record.sql.lower()]


def test_the_projected_genome_LIST_is_two_statements(application):
    """One to resolve the species, one to list. It is O(projected genomes), never O(catalogue)."""
    report = _measure(application, "/api/v1/species/ecoli/projected-genomes")
    report.assert_at_most(1 + SPECIES_RESOLUTION, what="the projected-genome list, at the route")


def test_a_search_KEYSTROKE_is_two_statements(application):
    report = _measure(application, "/api/v1/species/ecoli/search", q="ligase")
    report.assert_at_most(1 + SPECIES_RESOLUTION, what="one search keystroke, at the route")


def test_the_residual_lists_are_two_statements(application):
    report = _measure(application, "/api/v1/species/kp/audit/residual-loci")
    report.assert_at_most(1 + SPECIES_RESOLUTION, what="the footer's residual lists, at the route")


#: ⭐ The Sequence tab: the species resolution, the genome-in-collection lookup and the locus lookup —
#: each a NAMED 404 when it misses — then the view's ONE statement: `genome` ⋈ its two gene-layer
#: blocks ⋈ the locus, carrying the genome's contig map. The blocks are decoded in Python, so the
#: count is O(1) in the catalogue; `test_gene_sequence_endpoint` holds the same budget on the probe
#: database, where it actually runs on every machine.
SEQUENCE_TAB = SPECIES_RESOLUTION + 2 + 1


def test_the_SEQUENCE_tab_is_four_statements(application):
    if not os.environ.get("BACATLAS_ROOT_GFF"):
        pytest.skip("BACATLAS_ROOT_GFF is not set — the sequence route slices the original GFFs")
    report = _measure(application, "/api/v1/species/ecoli/genomes/SAMEA103923484/loci/2811/sequence")
    report.assert_at_most(SEQUENCE_TAB, what="the Sequence tab, at the route")


@pytest.mark.parametrize(
    "query",
    [
        {"limit": 1},
        {"limit": 1000},
        {"q": "samea22", "limit": 1000},
        {"q": "NOT-A-GENOME"},
        # ⭐ A NAME query (2026-12-02): the names ride on each row as a correlated ARRAY and match by EXISTS, so a
        # name search is the same one statement — no join that multiplies rows, no GROUP BY.
        {"q": "eco 00", "limit": 1000},
    ],
)
def test_an_anchor_picker_KEYSTROKE_is_two_statements_whatever_the_limit(application, query):
    """⛔ The per-genome counts are READ. Aggregated here they would be ~412 M rows per keystroke.

    One statement for the genomes — their matched count rides on every row via a window, so it does
    not grow with the limit, the collection or the query — plus the species resolution. The genome's
    names ride on the same statement.
    """
    report = _measure(application, "/api/v1/species/ecoli/genomes", **query)
    report.assert_at_most(1 + SPECIES_RESOLUTION, what="one anchor-picker keystroke, at the route")
    # ⛔ And no aggregation over a membership table at all: the counts come from their own table.
    assert not [
        record.summary()
        for record in report.statements
        if "GROUP BY" in record.sql.upper()
        or "unnest" in record.sql.lower()
    ]


@pytest.mark.parametrize(
    "path",
    [
        "/api/v1/species/ecoli/loci/2811",
        "/api/v1/species/ecoli/loci/2811/function",
        "/api/v1/species/ecoli/loci/2811/arrangements",
        "/api/v1/species/ecoli/search?q=ligase",
        "/api/v1/species/kp/audit/residual-loci",
        "/api/v1/species/ecoli/genomes?q=samea22",
        "/api/v1/species/ecoli/projected-genomes",
    ],
)
def test_ONLY_the_shell_aggregates_over_the_catalogue(application, path):
    """⛔ The property the whole file exists for, over every per-locus and per-keystroke route."""
    route, _, query = path.partition("?")
    report = _measure(application, route, **dict(pair.split("=") for pair in query.split("&") if pair))
    assert _catalogue_aggregations(report) == []


def test_and_the_shell_DOES_aggregate_so_the_property_above_is_not_vacuous(application):
    report = _measure(application, "/api/v1/species/ecoli")
    assert len(_catalogue_aggregations(report)) == 1


#: ⭐ The loci are chosen for what they cost: 2811 and 722 have own calls and no predictions; 13160 has GO
#: predictions and no own call; ⛔ 208, 243 and 102 have own calls in all four vocabularies AND a GO
#: prediction — the worst case the budget is derived from, and the reason 19 was not a bound.
@pytest.mark.parametrize(
    "species,label",
    [("ecoli", "2811"), ("kp", "722"), ("kp", "13160"), ("ecoli", "208"), ("ecoli", "243"), ("ecoli", "102")],
)
def test_the_FUNCTION_tab_is_bounded_cold_and_warm(application, species, label):
    """⭐⭐ **The Function tab reads NO gene row at all — cold or warm.**

    It used to pay `within_node_propagation`'s propagation base rate over every annotated gene of the
    catalogue, measured at **0.22-1.94 s** per (catalogue, vocabulary), so a cold tab paid 4.2-5.2 s
    wall. It is now a primary-key read of at most five rows from `pangenome_propagation_rate`, and
    `_annotated_counts` reads four stored `locus` columns. ⛔ The per-gene tables are DROPPED (D8),
    so a gene-row read is no longer something to detect: it would raise `UndefinedTable` and
    `_measure`'s 200 assertion fails. What remains to bound is the statement count.

    ⚠ Clears every cache the route reads through, so the cold half is really cold whatever order the
    suite runs in. ⭐ kp 13160 carries annotation-transfer predictions on the probe (two GO calls), so
    the cold case includes naming them through the GO fold; the last three are the worst case.
    """
    clear_propagation_cache()
    clear_gene_ontology_fold_cache()
    clear_reference_name_cache()
    cold = _measure(application, f"/api/v1/species/{species}/loci/{label}/function")
    warm = _measure(application, f"/api/v1/species/{species}/loci/{label}/function")
    warm.assert_at_most(FUNCTION_TAB_WARM, what="a warm Function tab, at the route")
    # ⚠ And the cold tab is no longer dramatically more expensive than the warm one: the only thing
    # the caches now save is a handful of bounded reads, not a catalogue scan.
    cold.assert_at_most(FUNCTION_TAB_COLD, what="a COLD Function tab, at the route")
