"""`genome_name` — a genome found by the names a lab calls it by (David, 2026-12-02).

⭐ *"MGH78578 = GCF_000016305.1 and KPNIH1 = SAMN07312724 are two 'isolate' strains that are commonly used in the lab.
But the lab members only know them by the canonical names."* The names are the genomes' BioSample `strain` / `isolate`
values (`ATCC 700721; MGH 78578`, `KPNIH1`), loaded by `--stage genome-names`, and the anchor box's listing matches a
query against their folded keys.

⚠ On the schema probe: the loaded test catalogues are 200 BioSample-keyed probe genomes, which hold no NCBI stem and
neither name — the two cases David named could not fail there.
"""

from __future__ import annotations

import pytest
from sqlalchemy import func, select

from bacatlas_backend.ingest.ingest_command_line import main as ingest_main
from bacatlas_backend.ingest.ingest_genome_names import GenomeNamesRefused, load_genome_names, resolve_genomes
from bacatlas_backend.models.enumerations import SampleIdentifierKind
from bacatlas_backend.models.genome import Genome
from bacatlas_backend.models.genome_name import GenomeName, fold_genome_name
from bacatlas_backend.services.genome_listing_service import list_genomes
from tests.test_genome_search_ranking import _catalogue

BIOSAMPLE = SampleIdentifierKind.BIOSAMPLE
STEM = SampleIdentifierKind.ASSEMBLY_STEM

MGH = "GCF_900016305.1_ASM1630v1_genomic"
KPNIH = "SAMN97312724"


@pytest.mark.parametrize(
    ("value", "key"),
    [
        ("ATCC 700721; MGH 78578", "atcc700721mgh78578"),
        ("MGH 78578", "mgh78578"),
        ("mgh-78578", "mgh78578"),
        ("KPNIH1", "kpnih1"),
        ("  Kp52.145 ", "kp52145"),
        ("%", ""),
        ("—", ""),
    ],
)
def test_the_fold(value, key):
    assert fold_genome_name(value) == key


def _write(tmp_path, name, rows, header=("sample_id", "field", "name", "biosample")):
    path = tmp_path / name
    lines = ["\t".join(header)] + ["\t".join(row) for row in rows]
    path.write_text("\n".join(lines) + "\n")
    return path


def _with_genomes(session, seeded):
    pangenome = _catalogue(
        session,
        seeded,
        [(KPNIH, BIOSAMPLE), (MGH, STEM), ("SAMN97399999", BIOSAMPLE), ("SAMN97388888", BIOSAMPLE)],
    )
    # ⚠ The stem's bare accession, as the genome layer writes it, so a file may name the genome either way.
    session.execute(
        Genome.__table__.update().where(Genome.sample_id == MGH).values(bare_accession="GCF_900016305.1")
    )
    return pangenome


def _names(session):
    rows = session.execute(
        select(Genome.sample_id, GenomeName.name, GenomeName.name_key, GenomeName.field)
        .join(Genome, Genome.genome_id == GenomeName.genome_id)
        .order_by(GenomeName.genome_name_id)
    ).all()
    return [tuple(row) for row in rows]


# ── the load ────────────────────────────────────────────────────────────────────────────────────
def test_the_load_resolves_a_BioSample_a_stem_and_a_BARE_accession(session, seeded, tmp_path):
    _with_genomes(session, seeded)
    path = _write(
        tmp_path,
        "names.tsv",
        [
            (KPNIH, "strain", "KPNIH1", KPNIH),
            # the stem as the database holds it …
            (MGH, "strain", "ATCC 700721; MGH 78578", "SAMN02603941"),
            # … and the bare accession, which the loader resolves through `bare_accession`
            ("GCF_900016305.1", "culture_collection", "ATCC:700721", "SAMN02603941"),
        ],
    )

    report = load_genome_names(session, [path])

    assert _names(session) == [
        (KPNIH, "KPNIH1", "kpnih1", "strain"),
        (MGH, "ATCC 700721; MGH 78578", "atcc700721mgh78578", "strain"),
        (MGH, "ATCC:700721", "atcc700721", "culture_collection"),
    ]
    assert (report.genomes_in_files, report.genomes_resolved, report.genomes_named) == (3, 3, 2)
    assert report.unresolved == []


def test_a_name_said_twice_is_ONE_name_and_the_first_spelling_wins(session, seeded, tmp_path):
    _with_genomes(session, seeded)
    path = _write(
        tmp_path,
        "names.tsv",
        [(KPNIH, "strain", "KPNIH1", KPNIH), (KPNIH, "isolate", "KPNIH-1", KPNIH), (KPNIH, "isolate", "%", KPNIH)],
    )

    report = load_genome_names(session, [path])

    assert _names(session) == [(KPNIH, "KPNIH1", "kpnih1", "strain")]
    assert (report.duplicates_merged, report.folded_to_nothing) == (1, 1)


def test_the_load_REPLACES_the_table_with_exactly_these_files(session, seeded, tmp_path):
    _with_genomes(session, seeded)
    load_genome_names(session, [_write(tmp_path, "a.tsv", [(KPNIH, "strain", "KPNIH1", KPNIH)])])

    report = load_genome_names(session, [_write(tmp_path, "b.tsv", [(MGH, "strain", "MGH 78578", "")])])

    assert _names(session) == [(MGH, "MGH 78578", "mgh78578", "strain")]
    assert report.rows_replaced == 1


@pytest.mark.parametrize(
    ("rows", "header", "says"),
    [
        ([(KPNIH, "strain", "KPNIH1")], ("sample_id", "field", "value"), "no column"),
        ([(KPNIH, "", "KPNIH1")], ("sample_id", "field", "name"), "blank ['field']"),
        ([("", "strain", "KPNIH1")], ("sample_id", "field", "name"), "blank ['sample_id']"),
        ([(KPNIH, "strain", "  ")], ("sample_id", "field", "name"), "blank ['name']"),
    ],
)
def test_a_malformed_file_is_refused_WHOLE(session, seeded, tmp_path, rows, header, says):
    _with_genomes(session, seeded)
    before = session.execute(select(func.count()).select_from(GenomeName)).scalar_one()
    with pytest.raises(GenomeNamesRefused, match=says.replace("[", r"\[").replace("]", r"\]")):
        load_genome_names(session, [_write(tmp_path, "bad.tsv", rows, header=header)])
    assert session.execute(select(func.count()).select_from(GenomeName)).scalar_one() == before


def test_files_for_ANOTHER_database_are_refused(session, seeded, tmp_path):
    """⛔ The files are built from the served rosters; a large miss is the wrong file or the wrong database."""
    _with_genomes(session, seeded)
    rows = [(KPNIH, "strain", "KPNIH1", KPNIH)] + [(f"SAMN9888{i:04d}", "strain", f"X{i}", "") for i in range(5)]
    with pytest.raises(GenomeNamesRefused, match="5 of 6 genomes in the files are not in this database"):
        load_genome_names(session, [_write(tmp_path, "other.tsv", rows)])


# ── the CLI ─────────────────────────────────────────────────────────────────────────────────────
def test_the_stage_needs_its_files_and_names_no_catalogue(engine, capsys):
    url = engine.url.render_as_string(hide_password=False)
    assert ingest_main(["--database-url", url, "--stage", "genome-names"]) == 2
    assert "needs --genome-names" in capsys.readouterr().err


def test_the_stage_REFUSES_unresolvable_files_with_exit_1(engine, tmp_path, capsys):
    url = engine.url.render_as_string(hide_password=False)
    path = _write(tmp_path, "nowhere.tsv", [("SAMN98880001", "strain", "NOWHERE", "")])
    assert ingest_main(["--database-url", url, "--stage", "genome-names", "--genome-names", str(path)]) == 1
    assert "REFUSED" in capsys.readouterr().err


# ── the search ──────────────────────────────────────────────────────────────────────────────────
@pytest.fixture
def named(session, seeded, tmp_path):
    pangenome = _with_genomes(session, seeded)
    load_genome_names(
        session,
        [
            _write(
                tmp_path,
                "names.tsv",
                [
                    (KPNIH, "strain", "KPNIH1", KPNIH),
                    (MGH, "strain", "ATCC 700721; MGH 78578", "SAMN02603941"),
                    ("SAMN97399999", "isolate", "KP-97312724-like", ""),
                ],
            )
        ],
    )
    return pangenome


@pytest.mark.parametrize("query", ["MGH78578", "mgh 78578", "MGH-78578", "78578", "ATCC 700721"])
def test_a_genome_is_found_by_its_strain_name_however_it_is_typed(session, named, query):
    listing = list_genomes(session, named, query=query, limit=10)

    assert [genome.sample_id for genome in listing.genomes] == [MGH]
    assert listing.genomes[0].names == ("ATCC 700721; MGH 78578",)
    assert listing.query == query


def test_KPNIH1_by_name_ranks_FIRST_ahead_of_a_name_that_only_contains_it(session, named):
    listing = list_genomes(session, named, query="KPNIH1", limit=10)

    assert [genome.sample_id for genome in listing.genomes] == [KPNIH]


def test_an_exact_name_ranks_with_an_exact_ID(session, named):
    """`97312724` is inside the ID `SAMN97312724` and inside the name `KP-97312724-like`: neither is exact, so
    collection order decides; but `kp97312724like` typed whole IS a name and leads."""
    contains = list_genomes(session, named, query="97312724", limit=10)
    assert [genome.sample_id for genome in contains.genomes] == [KPNIH, "SAMN97399999"]

    exact = list_genomes(session, named, query="KP-97312724-LIKE", limit=10)
    assert [genome.sample_id for genome in exact.genomes] == ["SAMN97399999"]


@pytest.mark.parametrize("query", ["%", "—", "-; "])
def test_a_query_with_no_letter_or_digit_searches_NO_name(session, named, query):
    """⛔ It folds to the empty string, which every key contains — it would list every named genome. No ID here
    contains these characters either, so nothing is listed. (`_` is in every stem, so it lists those by ID; a BLANK
    query is the other case: it lists everything.)"""
    listing = list_genomes(session, named, query=query, limit=10)
    assert listing.genomes == []


def test_every_row_carries_its_names_and_an_unnamed_genome_carries_none(session, named):
    listing = list_genomes(session, named, query="", limit=10)

    assert {genome.sample_id: genome.names for genome in listing.genomes} == {
        KPNIH: ("KPNIH1",),
        MGH: ("ATCC 700721; MGH 78578",),
        "SAMN97399999": ("KP-97312724-like",),
        "SAMN97388888": (),
    }


# ── what the review found unpinned (2026-12-02) ─────────────────────────────────────────────────────────────────
def test_an_EXACT_name_survives_the_limit_ahead_of_genomes_that_only_contain_it(session, seeded, tmp_path):
    """⛔ The rank decides which rows the LIMIT keeps: with names never ranked, or the limit cut in collection order,
    typing a strain's name at 71k genomes returned the first 200 that merely contained it — and lost the strain."""
    genomes = [(f"SAMN9760000{i}", BIOSAMPLE) for i in range(6)]
    pangenome = _catalogue(session, seeded, genomes)
    rows = [(f"SAMN9760000{i}", "strain", f"X{i}ABCQ{i}", "") for i in range(4)]  # contain the query
    rows.append(("SAMN97600004", "strain", "ABCQ-7", ""))  # starts with it
    rows.append(("SAMN97600005", "strain", "abc q", ""))  # IS it — and LAST in collection order
    load_genome_names(session, [_write(tmp_path, "rank.tsv", rows)])

    one = list_genomes(session, pangenome, query="ABCQ", limit=1)
    assert [g.sample_id for g in one.genomes] == ["SAMN97600005"]
    assert one.matched_genome_count == 6 and one.truncated

    two = list_genomes(session, pangenome, query="ABCQ", limit=2)
    assert [g.sample_id for g in two.genomes] == ["SAMN97600005", "SAMN97600004"]

    every = list_genomes(session, pangenome, query="abc-q", limit=10)
    expected = ["SAMN97600005", "SAMN97600004", *(f"SAMN9760000{i}" for i in range(4))]
    assert [g.sample_id for g in every.genomes] == expected


def test_a_genomes_names_come_back_in_LOAD_order(session, seeded, tmp_path):
    """The producer writes curated, strain, isolate, culture collection; the box shows the first two."""
    pangenome = _with_genomes(session, seeded)
    load_genome_names(
        session,
        [_write(tmp_path, "order.tsv", [
            (MGH, "curated", "MGH 78578", ""),
            (MGH, "strain", "ATCC 700721", ""),
            (MGH, "culture_collection", "ATCC:700721-B", ""),
        ])],
    )  # fmt: skip

    listing = list_genomes(session, pangenome, query="GCF_900016305", limit=5)

    assert listing.genomes[0].names == ("MGH 78578", "ATCC 700721", "ATCC:700721-B")


@pytest.mark.parametrize(("unresolved", "refused"), [(1, False), (2, True)])
def test_the_one_percent_line(session, seeded, tmp_path, unresolved, refused):
    """⛔ 1 genome of 100 absent loads (and is named in the report); 2 of 100 is the wrong file or database."""
    present = [(f"SAMN9770{i:04d}", BIOSAMPLE) for i in range(100 - unresolved)]
    _catalogue(session, seeded, present)
    rows = [(sample_id, "strain", f"N{index}", "") for index, (sample_id, _) in enumerate(present)]
    rows += [(f"SAMN9779{i:04d}", "strain", f"GONE{i}", "") for i in range(unresolved)]
    path = _write(tmp_path, "edge.tsv", rows)
    if refused:
        with pytest.raises(GenomeNamesRefused, match="2 of 100 genomes"):
            load_genome_names(session, [path])
    else:
        report = load_genome_names(session, [path])
        assert report.unresolved == ["SAMN97790000"] and report.names_written == 99


def test_a_bare_accession_two_genomes_share_resolves_to_NEITHER(session, seeded):
    """⚠ `bare_accession` is not unique: a key it cannot place on ONE genome is unresolved, never guessed."""
    _catalogue(session, seeded, [("GCF_900099999.1_A_genomic", STEM), ("GCF_900099999.1_B_genomic", STEM)])
    session.execute(
        Genome.__table__.update()
        .where(Genome.sample_id.in_(["GCF_900099999.1_A_genomic", "GCF_900099999.1_B_genomic"]))
        .values(bare_accession="GCF_900099999.1")
    )
    resolved = resolve_genomes(session, {"GCF_900099999.1", "GCF_900099999.1_A_genomic"})
    assert set(resolved) == {"GCF_900099999.1_A_genomic"}


def test_the_stage_SUCCEEDS_through_main_and_its_names_are_COMMITTED(engine, seeded, tmp_path, capsys):
    """⛔ Without the commit the stage printed a full report, exited 0 and kept nothing."""
    from sqlalchemy.orm import Session

    url = engine.url.render_as_string(hide_password=False)
    sample_id = seeded["genome"].sample_id
    path = _write(tmp_path, "one.tsv", [(sample_id, "strain", "COMMITTED-1", "")])
    try:
        assert ingest_main(["--database-url", url, "--stage", "genome-names", "--genome-names", str(path)]) == 0
        assert "1 names on 1 genomes" in capsys.readouterr().out
        with Session(engine) as fresh:  # a NEW session sees only what was committed
            names = fresh.execute(select(GenomeName.name)).scalars().all()
        assert names == ["COMMITTED-1"]
    finally:
        with Session(engine) as cleanup:
            cleanup.execute(GenomeName.__table__.delete())
            cleanup.commit()


def test_genome_names_is_REFUSED_beside_any_other_stage(engine, tmp_path, capsys):
    url = engine.url.render_as_string(hide_password=False)
    path = _write(tmp_path, "x.tsv", [("SAMN1", "strain", "X", "")])
    assert ingest_main(["--database-url", url, "--stage", "reference", "--genome-names", str(path)]) == 2
    assert "read only by --stage genome-names" in capsys.readouterr().err
