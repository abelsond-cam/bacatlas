"""The GROUP AXIS — `--stage genome-groups` and the "Anchor to species:" row it serves (David, 2026-12-10).

⭐ Built on the schema probe, so every machine with Postgres runs it: a 14-genome GENUS catalogue with two species
groups and one locus of 11 arrangements, designed so the group's order and the global order DIFFER — the group's
commonest arrangements sit past the display cap of 8 — and so the collection ORDINALS run opposite to the
`genome_id`s, which makes a stage that wrote ordinals into `member_genome_ids` produce counts that are visibly wrong
rather than coincidentally right.

⛔ Every count the API serves is compared with a count written here from the definitions, in SQL over the stored
arrays (`unnest` ∩), never with the service's own Python intersection.

The arrangements at locus `g1` (`g0..g13` are the 14 genomes; ALPHA = g8..g12, BETA = g0..g7 + g13):

    rank  members              alpha  beta
     0    g0..g7                 0     8
     1    g0..g6                 0     7
     2    g0..g5                 0     6
     3    g0..g4                 0     5
     4    g0..g3                 0     4
     5    g0..g2                 0     3
     6    g0 g1 g8               1     2
     7    g0 g1                  0     2
     8    g9 g10                 2     0
     9    g8 g11                 2     0
    10    g11                    1     0

g12 is present at `g1` and in NO arrangement (a gene with no recorded neighbourhood), so ALPHA's locus count is 5
while its arrangement counts sum to 6 — the two denominators the note line needs, kept apart.

⭐ Slots: every arrangement is contig ends (`-1`) except rank 0 — `g2` either side of `g1` — and rank 9, past the
display cap, with `g2` at −1 and catalogue ordinal 20 (no locus) at +1. Rank 0 is listed both with and without a
group, so the two listings bridge the same adjacent pair and their statement counts differ by the group alone; rank
9 is a slot only the arrangement PAGE carries without a group (`SLOT_CODES`).
"""

from __future__ import annotations

import pytest
from sqlalchemy import func, select, text, update
from sqlalchemy.orm import Session

from bacatlas_backend.application_factory import create_application
from bacatlas_backend.configuration import Configuration
from bacatlas_backend.ingest.ingest_command_line import main as ingest_main
from bacatlas_backend.ingest.ingest_genome_groups import GenomeGroupsRefused, load_genome_groups
from bacatlas_backend.instruments.sql_cost_oracle import SqlCostOracle
from bacatlas_backend.models.enumerations import RosterLineage, SampleIdentifierKind
from bacatlas_backend.models.genome import Genome
from bacatlas_backend.models.genome_collection import GenomeCollection, GenomeCollectionMembership
from bacatlas_backend.models.locus_arrangement import LocusArrangement
from bacatlas_backend.models.pangenome import Pangenome
from bacatlas_backend.models.pangenome_genome_group import PangenomeGenomeGroup
from bacatlas_backend.models.pathogen_species import PathogenSpecies
from tests.conftest import PROBE_URL, make_locus

GENUS_KEY = "probegenus"
CATALOGUE = "probegenus-g14"
RUN_ID = "probegenus_run_res0.1_seed0"
GENOMES = [f"SAMGRP{index:03d}" for index in range(14)]
ALPHA = {8, 9, 10, 11, 12}
BETA = set(range(14)) - ALPHA
LABELS = {"alpha": "Probegenus alpha", "beta": "Probegenus beta"}
ARRANGEMENTS = [
    list(range(8)), list(range(7)), list(range(6)), list(range(5)), list(range(4)), list(range(3)),
    [0, 1, 8], [0, 1], [9, 10], [8, 11], [11],
]  # fmt: skip
#: `code = 2 · catalogue_ordinal + same_strand`; `g2` is ordinal 1, and ordinal 20 is no locus of this catalogue.
#: ⛔ Only ranks 0 and 9 name anything — see the module docstring for why those two.
_CONTIG_ENDS = [-1] * 10
SLOT_CODES = {
    0: [-1, -1, -1, -1, 3, 2, -1, -1, -1, -1],
    9: [-1, -1, -1, -1, 3, 41, -1, -1, -1, -1],
}
#: Worked by hand from the table in the module docstring — the oracle the service is held to.
ALPHA_ORDER = [8, 9, 6, 10, 0, 1, 2, 3, 4, 5, 7]
BETA_ORDER = list(range(11))


def _group_of(index: int) -> str:
    return "alpha" if index in ALPHA else "beta"


def _tsv(path, rows, header="sample_id\tgroup_key\tgroup_label"):
    path.write_text(header + "\n" + "".join("\t".join(row) + "\n" for row in rows))
    return path


def _good_rows():
    return [(sample, _group_of(index), LABELS[_group_of(index)]) for index, sample in enumerate(GENOMES)]


@pytest.fixture(scope="module")
def catalogue(engine, _seed_ids):
    """A 14-genome GENUS catalogue with no groups yet, committed. Returns plain ids."""
    with Session(engine) as session:
        genus = PathogenSpecies(species_key=GENUS_KEY, scientific_name="Probegenus", taxonomic_rank="genus")
        session.add(genus)
        session.flush()
        collection = GenomeCollection(
            pathogen_species_id=genus.pathogen_species_id, collection_key="g14", collection_label="Probegenus genus",
            roster_lineage=RosterLineage.PROBE_BIOSAMPLE, genome_count=len(GENOMES),
        )  # fmt: skip
        genomes = [
            Genome(pathogen_species_id=genus.pathogen_species_id, sample_id=sample,
                   sample_id_kind=SampleIdentifierKind.BIOSAMPLE, strand_is_observed=True)
            for sample in GENOMES
        ]  # fmt: skip
        session.add_all([collection, *genomes])
        session.flush()
        ids = [genome.genome_id for genome in genomes]
        # ⛔ Ordinals run OPPOSITE to genome ids: a group written in ordinal space intersects the wrong genomes.
        session.add_all(
            GenomeCollectionMembership(
                genome_collection_id=collection.genome_collection_id, genome_id=genome_id,
                collection_genome_ordinal=len(ids) - 1 - index,
            )
            for index, genome_id in enumerate(ids)
        )  # fmt: skip
        pangenome = Pangenome(
            run_id=RUN_ID, catalogue_key=CATALOGUE, model_label="probegenus_model", ingest_generation=1,
            pathogen_species_id=genus.pathogen_species_id, genome_collection_id=collection.genome_collection_id,
            genome_count=len(GENOMES), gene_count=200, locus_count=2, is_published=True,
        )  # fmt: skip
        session.add(pangenome)
        session.flush()
        seeded = {"pangenome": pangenome, "species": genus, "genome": genomes[0]}
        present = [ids[index] for index in range(13)]
        locus = make_locus(
            seeded, ordinal=0, label="g1", member_gene_count=13, member_genome_count=13,
            present_genome_ids=present, total_arrangement_count=len(ARRANGEMENTS),
            arrangement_member_gene_count=sum(len(m) for m in ARRANGEMENTS), arrangement_member_genome_count=12,
        )  # fmt: skip
        other = make_locus(
            seeded, ordinal=1, label="g2", member_gene_count=8, member_genome_count=8,
            present_genome_ids=ids[:8], total_arrangement_count=1, arrangement_member_gene_count=8,
            arrangement_member_genome_count=8,
        )  # fmt: skip
        session.add_all([locus, other])
        session.flush()
        for rank, members in enumerate(ARRANGEMENTS):
            session.add(LocusArrangement(
                locus_id=locus.locus_id, pangenome_id=pangenome.pangenome_id, rank_within_locus=rank,
                member_gene_count=len(members), member_genome_count=len(members),
                is_recorded_reverse_complement=False, neighbour_slot_codes=SLOT_CODES.get(rank, _CONTIG_ENDS),
                member_genome_ids=sorted(ids[index] for index in members),
            ))  # fmt: skip
        session.add(LocusArrangement(
            locus_id=other.locus_id, pangenome_id=pangenome.pangenome_id, rank_within_locus=0, member_gene_count=8,
            member_genome_count=8, is_recorded_reverse_complement=False, neighbour_slot_codes=[-1] * 10,
            member_genome_ids=sorted(ids[:8]),
        ))  # fmt: skip
        session.commit()
        return {
            "genus_id": genus.pathogen_species_id,
            "pangenome_id": pangenome.pangenome_id,
            "genome_ids": ids,
            "locus_id": locus.locus_id,
        }


def _argv(path, *extra):
    return ["--database-url", PROBE_URL, "--stage", "genome-groups", "--set-key", "probegenus",
            "--model-label", "probegenus_model", "--run-id", RUN_ID, "--group-axis", "species",
            "--genome-groups", str(path), *extra]  # fmt: skip


@pytest.fixture(scope="module")
def loaded(catalogue, tmp_path_factory):
    """The stage run once, through `main`, on the good file — the state every API test reads."""
    import contextlib
    import io

    path = _tsv(tmp_path_factory.mktemp("groups") / "good.tsv", _good_rows())
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = ingest_main(_argv(path))
    return {"code": code, "out": out.getvalue(), "err": err.getvalue(), "path": path, **catalogue}


def _state(session, pangenome_id):
    """Everything the stage may write, as plain values — what a refusal must leave exactly as it was."""
    groups = session.execute(
        select(PangenomeGenomeGroup.axis, PangenomeGenomeGroup.group_key, PangenomeGenomeGroup.group_label,
               PangenomeGenomeGroup.genome_count, PangenomeGenomeGroup.member_genome_ids,
               PangenomeGenomeGroup.display_order)
        .where(PangenomeGenomeGroup.pangenome_id == pangenome_id).order_by(PangenomeGenomeGroup.display_order)
    ).all()  # fmt: skip
    axis = session.execute(select(Pangenome.group_axis).where(Pangenome.pangenome_id == pangenome_id)).scalar_one()
    taxa = session.execute(
        select(PathogenSpecies.species_key, PathogenSpecies.scientific_name, PathogenSpecies.taxonomic_rank,
               PathogenSpecies.parent_pathogen_species_id).order_by(PathogenSpecies.species_key)
    ).all()  # fmt: skip
    genomes = session.execute(
        select(Genome.sample_id, Genome.pathogen_species_id).order_by(Genome.sample_id)
    ).all()
    return [tuple(row) for row in groups], axis, [tuple(row) for row in taxa], [tuple(row) for row in genomes]


# ── the stage: what it writes ───────────────────────────────────────────────────────────────────
def test_the_stage_LOADS_through_main_and_reports_each_group(loaded):
    assert loaded["code"] == 0, loaded["err"]
    out = loaded["out"]
    assert "2 groups · 14 genomes (the collection holds 14)" in out
    assert "Probegenus beta" in out and "Probegenus alpha" in out
    assert "species rows: 2 created, 0 reused; parent set on 0" in out
    assert "genomes pointed at their species: 14 moved, 0 already there" in out


def test_the_groups_are_written_in_GENOME_ID_space_in_display_order(engine, loaded):
    """⛔ `member_genome_ids` is `genome_id`, sorted — the arrangement arrays' space, not the collection ordinal."""
    ids = loaded["genome_ids"]
    with Session(engine) as session:
        rows = session.execute(
            select(PangenomeGenomeGroup).where(PangenomeGenomeGroup.pangenome_id == loaded["pangenome_id"])
            .order_by(PangenomeGenomeGroup.display_order)
        ).scalars().all()  # fmt: skip
        axis = session.get(Pangenome, loaded["pangenome_id"]).group_axis
    assert axis == "species"
    assert [(row.group_key, row.group_label, row.genome_count, row.display_order) for row in rows] == [
        ("beta", "Probegenus beta", 9, 0),
        ("alpha", "Probegenus alpha", 5, 1),
    ]
    assert rows[0].member_genome_ids == sorted(ids[index] for index in BETA)
    assert rows[1].member_genome_ids == sorted(ids[index] for index in ALPHA)
    assert all(row.axis == "species" for row in rows)


def test_the_species_axis_makes_each_group_a_TAXON_and_points_each_genome_at_it(engine, loaded):
    with Session(engine) as session:
        taxa = {
            row.species_key: row
            for row in session.execute(
                select(PathogenSpecies).where(PathogenSpecies.species_key.in_(["alpha", "beta"]))
            ).scalars()
        }
        species_of = dict(
            session.execute(select(Genome.sample_id, Genome.pathogen_species_id).where(Genome.sample_id.in_(GENOMES)))
            .all()
        )  # fmt: skip
    assert set(taxa) == {"alpha", "beta"}
    for key, row in taxa.items():
        assert (row.scientific_name, row.taxonomic_rank, row.ncbi_taxonomy_id) == (LABELS[key], "species", None)
        assert row.parent_pathogen_species_id == loaded["genus_id"]
    assert len(species_of) == 14
    for index, sample in enumerate(GENOMES):
        assert species_of[sample] == taxa[_group_of(index)].pathogen_species_id, sample


def test_a_RERUN_replaces_the_rows_and_moves_nothing(engine, loaded, capsys):
    before = None
    with Session(engine) as session:
        before = _state(session, loaded["pangenome_id"])
    assert ingest_main(_argv(loaded["path"])) == 0
    out = capsys.readouterr().out
    assert "replaced 2 row(s)" in out
    assert "species rows: 0 created, 2 reused (alpha, beta)" in out
    assert "0 moved, 14 already there" in out
    with Session(engine) as session:
        assert _state(session, loaded["pangenome_id"]) == before


# ── the stage: what it REFUSES, having written nothing ─────────────────────────────────────────
def _refused(session, loaded, path, match, axis="species"):
    pangenome = session.get(Pangenome, loaded["pangenome_id"])
    before = _state(session, loaded["pangenome_id"])
    with pytest.raises(GenomeGroupsRefused, match=match):
        load_genome_groups(session, pangenome=pangenome, axis=axis, path=path)
    assert _state(session, loaded["pangenome_id"]) == before, "a refused file wrote something"


def test_REFUSES_a_header_that_is_not_exactly_the_three_columns(session, loaded, tmp_path):
    path = _tsv(tmp_path / "h.tsv", _good_rows(), header="sample_id\tgroup\tgroup_label")
    _refused(session, loaded, path, "must be exactly")


def test_REFUSES_a_collection_genome_the_file_does_not_name(session, loaded, tmp_path):
    path = _tsv(tmp_path / "m.tsv", _good_rows()[1:])
    _refused(session, loaded, path, r"1 of the collection's 14 genomes are not in the file: \['SAMGRP000'\]")


def test_REFUSES_a_file_genome_the_collection_does_not_hold(session, loaded, tmp_path):
    # ⚠ The seed's own genome EXISTS in the database — just not in this collection.
    path = _tsv(tmp_path / "s.tsv", [*_good_rows(), ("SAMEA0000001", "beta", LABELS["beta"])])
    _refused(session, loaded, path, r"1 of the file's 15 genomes are not in the 'probegenus-g14' collection")


def test_REFUSES_a_duplicate_sample_id(session, loaded, tmp_path):
    path = _tsv(tmp_path / "d.tsv", [*_good_rows(), (GENOMES[0], "beta", LABELS["beta"])])
    _refused(session, loaded, path, r"1 sample_id\(s\) appear more than once: \['SAMGRP000'\]")


@pytest.mark.parametrize("column", [1, 2])
def test_REFUSES_an_empty_key_or_label(session, loaded, tmp_path, column):
    rows = [list(row) for row in _good_rows()]
    rows[3][column] = ""
    path = _tsv(tmp_path / "e.tsv", [tuple(row) for row in rows])
    _refused(session, loaded, path, r"line 5: empty \['group_" + ("key" if column == 1 else "label"))


def test_REFUSES_one_key_with_two_labels(session, loaded, tmp_path):
    rows = _good_rows()
    rows[0] = (rows[0][0], "beta", "Probegenus BETA")
    path = _tsv(tmp_path / "l.tsv", rows)
    _refused(session, loaded, path, r"'beta' → \['Probegenus BETA', 'Probegenus beta'\]")


def test_REFUSES_one_label_on_two_NEW_keys_before_any_write(session, loaded, tmp_path):
    """⛔ Two keys no taxon row has yet, one label: the species axis would have CREATED two `pathogen_species` rows
    with one `scientific_name` (nothing makes it unique), each holding part of one organism's genomes.

    ⚠ The genomes are first pointed back at the genus, as the genome stage leaves them, so the file is otherwise
    loadable: without this refusal it WRITES — no other check here would catch it."""
    pangenome = session.get(Pangenome, loaded["pangenome_id"])
    session.execute(
        update(Genome).where(Genome.sample_id.in_(GENOMES)).values(pathogen_species_id=pangenome.pathogen_species_id)
    )
    session.flush()
    rows = [(sample, "gamma" if key == "alpha" else "delta", "Probegenus gamma") for sample, key, _ in _good_rows()]
    _refused(
        session, loaded, _tsv(tmp_path / "twokeys.tsv", rows),
        r"1 group_label\(s\) are carried by more than one group_key: 'Probegenus gamma' → \['delta', 'gamma'\]",
    )  # fmt: skip
    assert session.execute(
        select(func.count()).select_from(PathogenSpecies).where(PathogenSpecies.scientific_name == "Probegenus gamma")
    ).scalar_one() == 0


def test_REFUSES_one_label_on_two_keys_on_ANY_axis(session, loaded, tmp_path):
    """The same file on `sublineage` writes no taxon, but would offer two options the control prints identically."""
    rows = [(sample, "SL-1" if index % 2 else "SL-2", "SL1") for index, sample in enumerate(GENOMES)]
    _refused(session, loaded, _tsv(tmp_path / "sl2.tsv", rows), r"'SL1' → \['SL-1', 'SL-2'\]", axis="sublineage")


def test_REFUSES_an_existing_species_whose_NAME_differs(session, loaded, tmp_path):
    """The seed's `probe` species is *Escherichia coli*; a group keyed `probe` must not rename it."""
    rows = [(sample, "probe" if key == "beta" else key, "Probegenus probe" if key == "beta" else label)
            for sample, key, label in _good_rows()]  # fmt: skip
    _refused(session, loaded, _tsv(tmp_path / "n.tsv", rows), r"existing species 'probe' is 'Escherichia coli'")


def test_REFUSES_an_existing_species_whose_PARENT_is_another_taxon(session, loaded, seeded, tmp_path):
    session.add(PathogenSpecies(species_key="delta", scientific_name="Probegenus delta",
                                parent_pathogen_species_id=seeded["species"].pathogen_species_id))  # fmt: skip
    session.flush()
    rows = [(sample, "delta" if key == "alpha" else key, "Probegenus delta" if key == "alpha" else label)
            for sample, key, label in _good_rows()]  # fmt: skip
    _refused(session, loaded, _tsv(tmp_path / "p.tsv", rows), r"'delta' already belongs to 'probe'")


def test_REFUSES_a_genome_that_already_names_a_DIFFERENT_species(session, loaded, tmp_path):
    """⛔ First-insert-wins is no longer silent: SAMGRP000 is `beta` now, and a file calling it `gamma` is refused."""
    rows = _good_rows()
    rows[0] = (rows[0][0], "gamma", "Probegenus gamma")
    _refused(
        session, loaded, _tsv(tmp_path / "g.tsv", rows),
        r"1 genome\(s\) already name a different species than their group: SAMGRP000 \(already 'beta', group 'gamma'\)",
    )  # fmt: skip


def test_REFUSES_a_label_that_is_already_ANOTHER_keys_scientific_name(session, loaded, tmp_path):
    """One organism, two rows: `kpneumoniae` labelled *Klebsiella pneumoniae* beside the existing `kp`."""
    rows = [(sample, "ecolilike" if key == "beta" else key, "Escherichia coli" if key == "beta" else label)
            for sample, key, label in _good_rows()]  # fmt: skip
    _refused(session, loaded, _tsv(tmp_path / "x.tsv", rows), r"already the scientific name of \['probe'\]")


@pytest.mark.parametrize("key", ["k-pneumoniae", "has space", "x" * 33])
def test_REFUSES_a_key_that_cannot_be_a_species_key(session, loaded, tmp_path, key):
    rows = [(sample, key if k == "beta" else k, label) for sample, k, label in _good_rows()]
    _refused(session, loaded, _tsv(tmp_path / "k.tsv", rows), "cannot be a species key")


def test_REFUSES_the_catalogues_OWN_taxon_and_a_taxon_at_another_rank(session, loaded, tmp_path):
    rows = [(sample, GENUS_KEY if k == "beta" else k, "Probegenus" if k == "beta" else label)
            for sample, k, label in _good_rows()]  # fmt: skip
    _refused(session, loaded, _tsv(tmp_path / "o.tsv", rows), "is the catalogue's own taxon 'probegenus'")
    session.add(PathogenSpecies(species_key="othergenus", scientific_name="Othergenus", taxonomic_rank="genus"))
    session.flush()
    rows = [(sample, "othergenus" if k == "beta" else k, "Othergenus" if k == "beta" else label)
            for sample, k, label in _good_rows()]  # fmt: skip
    _refused(session, loaded, _tsv(tmp_path / "r.tsv", rows), "names an existing genus, not a species")


def test_a_NON_species_axis_touches_no_taxon_and_no_genome(session, loaded, tmp_path):
    """`sublineage` groups are not taxa: a key that would be refused as a species key is fine here."""
    pangenome = session.get(Pangenome, loaded["pangenome_id"])
    _, _, taxa_before, genomes_before = _state(session, loaded["pangenome_id"])
    rows = [(sample, "SL-17" if index % 2 else "SL-258", "SL17" if index % 2 else "SL258")
            for index, sample in enumerate(GENOMES)]  # fmt: skip
    report = load_genome_groups(session, pangenome=pangenome, axis="sublineage", path=_tsv(tmp_path / "sl.tsv", rows))
    groups, axis, taxa, genomes = _state(session, loaded["pangenome_id"])
    assert axis == "sublineage"
    assert {row[1] for row in groups if row[0] == "sublineage"} == {"SL-17", "SL-258"}
    # ⚠ The species axis's rows are KEPT: only this axis's rows are replaced.
    assert {row[1] for row in groups if row[0] == "species"} == {"alpha", "beta"}
    assert (taxa, genomes) == (taxa_before, genomes_before)
    assert "species rows" not in report.render()


# ── the stage at the CLI: exit codes, and flags no stage reads ─────────────────────────────────
@pytest.mark.parametrize(
    "argv, message",
    [
        (["--stage", "reference", "--genome-groups", "x.tsv"], "--genome-groups is read only by --stage genome-groups"),
        (["--stage", "pangenome", "--group-axis", "species"], "--group-axis is read only by --stage genome-groups"),
        (["--stage", "genome-names", "--genome-names", "n.tsv", "--genome-groups", "x.tsv"],
         "--genome-groups is read only by --stage genome-groups"),
    ],
)  # fmt: skip
def test_a_group_flag_beside_any_other_stage_is_REFUSED(engine, argv, message, capsys):
    assert ingest_main(["--database-url", PROBE_URL, *argv]) == 2
    assert message in capsys.readouterr().err


def test_the_stage_without_its_flags_or_its_file_or_its_catalogue_is_MISCONFIGURED(loaded, tmp_path, capsys):
    base = ["--database-url", PROBE_URL, "--stage", "genome-groups", "--set-key", "probegenus",
            "--model-label", "probegenus_model", "--run-id", RUN_ID]  # fmt: skip
    assert ingest_main(base) == 2
    assert "needs --group-axis AXIS and --genome-groups FILE" in capsys.readouterr().err
    assert ingest_main([*base, "--group-axis", "species", "--genome-groups", str(tmp_path / "absent.tsv")]) == 2
    assert "which is not a file" in capsys.readouterr().err
    argv = _argv(loaded["path"])
    argv[argv.index(RUN_ID)] = "no_such_run"
    assert ingest_main(argv) == 2
    assert "no pangenome with run_id no_such_run" in capsys.readouterr().err
    assert ingest_main(_argv(loaded["path"], "--species-key", "probe")) == 2
    assert "not of --species-key 'probe'" in capsys.readouterr().err
    with pytest.raises(SystemExit):  # argparse refuses an axis the page cannot label
        ingest_main([*base, "--group-axis", "clade", "--genome-groups", str(loaded["path"])])


def test_a_refusal_at_the_CLI_exits_1_and_COMMITS_nothing(engine, loaded, tmp_path, capsys):
    path = _tsv(tmp_path / "bad.tsv", _good_rows()[2:])
    with Session(engine) as session:
        before = _state(session, loaded["pangenome_id"])
    assert ingest_main(_argv(path)) == 1
    assert "GENOME GROUPS REFUSED" in capsys.readouterr().err
    with Session(engine) as session:
        assert _state(session, loaded["pangenome_id"]) == before


# ── the API ─────────────────────────────────────────────────────────────────────────────────────
@pytest.fixture(scope="module")
def application(loaded):
    application = create_application(Configuration(database_url=PROBE_URL))
    application.config["PROPAGATE_EXCEPTIONS"] = False
    return application


@pytest.fixture(scope="module")
def client(application):
    return application.test_client()


def _locus(client, label="g1", **query):
    response = client.get(f"/api/v1/catalogues/{CATALOGUE}/loci/{label}", query_string=query)
    assert response.status_code == 200, response.get_data(as_text=True)[:300]
    return response


def _independent_counts(engine, locus_id: int, group_key: str) -> dict[int, int]:
    """`{rank: |arrangement ∩ group|}` from the stored arrays, in SQL — written from the definition."""
    with engine.connect() as connection:
        rows = connection.execute(
            text(
                "SELECT a.rank_within_locus, (SELECT count(*) FROM ("
                "  SELECT unnest(a.member_genome_ids) INTERSECT SELECT unnest(g.member_genome_ids)) AS both_) "
                "FROM locus_arrangement a, pangenome_genome_group g "
                "WHERE a.locus_id = :locus AND g.group_key = :key AND g.axis = 'species' "
                "AND g.pangenome_id = a.pangenome_id"
            ),
            {"locus": locus_id, "key": group_key},
        ).all()
    return dict(rows)


@pytest.mark.parametrize("group_key, order", [("alpha", ALPHA_ORDER), ("beta", BETA_ORDER)])
def test_a_GROUP_lists_its_commonest_eight_in_GROUP_order_with_counts_matching_an_independent_count(
    engine, client, loaded, group_key, order
):
    body = _locus(client, group=group_key).get_json()
    listed = body["arrangements"]["listed"]
    expected = _independent_counts(engine, loaded["locus_id"], group_key)
    # ⛔ Coverage first: the comparison below is over 8 arrangements of 11, and says so.
    assert len(expected) == len(ARRANGEMENTS) == body["arrangements"]["total"]
    assert len(listed) == 8
    assert [arrangement["rank"] for arrangement in listed] == order[:8]
    assert {a["rank"]: a["group_genome_count"] for a in listed} == {rank: expected[rank] for rank in order[:8]}
    # The global fields are untouched by the group.
    assert all(a["genome_count"] == len(ARRANGEMENTS[a["rank"]]) for a in listed)
    assert body["arrangements"]["arrangements_not_listed"] == 3


def test_the_alpha_listing_reaches_PAST_the_display_cap(client):
    """The point of the feature: alpha's commonest are ranks 8 and 9, which the ungrouped page never lists."""
    plain = [a["rank"] for a in _locus(client).get_json()["arrangements"]["listed"]]
    grouped = [a["rank"] for a in _locus(client, group="alpha").get_json()["arrangements"]["listed"]]
    assert plain == list(range(8))
    assert {8, 9, 10} <= set(grouped) and not {4, 5, 7} & set(grouped)


def test_the_group_anchor_states_BOTH_denominators(engine, client, loaded):
    """⛔ The locus count is from `present_genome_ids` — g12 is present and in no arrangement — not a sum."""
    anchor = _locus(client, group="alpha").get_json()["group_anchor"]
    with engine.connect() as connection:
        present = connection.execute(
            text(
                "SELECT count(*) FROM (SELECT unnest(present_genome_ids) FROM locus WHERE locus_id = :l "
                "INTERSECT SELECT unnest(member_genome_ids) FROM pangenome_genome_group "
                "WHERE group_key = 'alpha' AND axis = 'species' AND pangenome_id = :p) AS both_"
            ),
            {"l": loaded["locus_id"], "p": loaded["pangenome_id"]},
        ).scalar_one()
    assert present == 5
    assert anchor == {
        "axis": "species", "key": "alpha", "label": "Probegenus alpha",
        "catalogue_genome_count": 5, "locus_genome_count": present,
    }  # fmt: skip
    assert sum(_independent_counts(engine, loaded["locus_id"], "alpha").values()) == 6, "the sum is NOT the count"
    other = _locus(client, label="g2", group="alpha").get_json()
    assert other["group_anchor"]["locus_genome_count"] == 0
    assert [a["group_genome_count"] for a in other["arrangements"]["listed"]] == [0]


def test_WITHOUT_a_group_the_response_is_as_before_apart_from_two_nulls(client):
    body = _locus(client).get_json()
    assert body["group_anchor"] is None
    assert [a["rank"] for a in body["arrangements"]["listed"]] == list(range(8))
    assert {a["group_genome_count"] for a in body["arrangements"]["listed"]} == {None}
    # ⚠ An empty `?group=` is the "all genomes" option: no group.
    assert _locus(client, group="").get_json() == body


def test_a_GENOME_anchor_beside_a_group_keeps_its_arrangements_and_its_sorted_ranks(client):
    """The genome decides what is drawn, the group the order: g11 sits in 9 and 10, past beta's eight."""
    body = _locus(client, group="beta", anchor=GENOMES[11]).get_json()
    ranks = [a["rank"] for a in body["arrangements"]["listed"]]
    assert ranks == [0, 1, 2, 3, 4, 5, 6, 7, 9, 10]
    assert body["anchor"]["arrangement_ranks"] == [9, 10]
    body = _locus(client, group="alpha", anchor=GENOMES[2]).get_json()
    assert [a["rank"] for a in body["arrangements"]["listed"]] == [8, 9, 6, 10, 0, 1, 2, 3, 4, 5]
    assert body["anchor"]["arrangement_ranks"] == [0, 1, 2, 3, 4, 5]
    # ⛔ g8 sits in 6 and 9, which alpha's order lists as 9 THEN 6: the ranks are still ascending, because the
    # page opens on the lowest.
    body = _locus(client, group="alpha", anchor=GENOMES[8]).get_json()
    assert [a["rank"] for a in body["arrangements"]["listed"]][:3] == [8, 9, 6]
    assert body["anchor"]["arrangement_ranks"] == [6, 9]


@pytest.mark.parametrize(
    "catalogue_key, group, detail",
    [
        (CATALOGUE, "gamma", "no species group 'gamma' in the 'probegenus-g14' catalogue"),
        ("probe-nuna4", "alpha", "the 'probe-nuna4' catalogue anchors on no group axis"),
    ],
)
def test_an_unknown_group_is_a_NAMED_404(client, catalogue_key, group, detail):
    for path in (f"/api/v1/catalogues/{catalogue_key}/loci/g1",
                 f"/api/v1/catalogues/{catalogue_key}/loci/g1/arrangements"):  # fmt: skip
        response = client.get(path, query_string={"group": group})
        assert response.status_code == 404
        assert response.get_json()["error"] == "not_found"
        assert detail in response.get_json()["detail"]
        # ⭐ Machine-readable, so the page's hash probe can tell "no such group" from "no such locus".
        assert response.get_json()["missing"] == "group"
    # ⛔ And ONLY the group's 404 says so: a missing locus under a real group is a locus 404.
    missing_locus = client.get(f"/api/v1/catalogues/{CATALOGUE}/loci/no-such-locus", query_string={"group": "alpha"})
    assert missing_locus.status_code == 404 and "missing" not in missing_locus.get_json()


@pytest.mark.parametrize("group_key, order", [("alpha", ALPHA_ORDER), (None, BETA_ORDER)])
def test_the_arrangement_PAGE_follows_the_same_order(engine, client, loaded, group_key, order):
    query = {"group": group_key} if group_key else {}
    url = f"/api/v1/catalogues/{CATALOGUE}/loci/g1/arrangements"
    first = client.get(url, query_string={**query, "offset": 0}).get_json()
    later = client.get(url, query_string={**query, "offset": 8}).get_json()
    assert [a["rank"] for a in first["arrangements"]] == order
    assert [a["rank"] for a in later["arrangements"]] == order[8:]
    if group_key:
        expected = _independent_counts(engine, loaded["locus_id"], group_key)
        assert {a["rank"]: a["group_genome_count"] for a in first["arrangements"]} == expected
    else:
        assert {a["group_genome_count"] for a in first["arrangements"]} == {None}


def _independent_slot_labels(engine, locus_id: int) -> dict[int, list[str | None]]:
    """`{rank: the ten slots' locus labels}` from the stored codes, in SQL — written from the definition: a code
    `>= 0` names catalogue ordinal `code / 2` of the SAME pangenome, and anything else names nothing."""
    with engine.connect() as connection:
        rows = connection.execute(
            text(
                "SELECT a.rank_within_locus, s.position, l.node_label FROM locus_arrangement a "
                "CROSS JOIN unnest(a.neighbour_slot_codes) WITH ORDINALITY AS s(code, position) "
                "LEFT JOIN locus l ON s.code >= 0 AND l.pangenome_id = a.pangenome_id "
                "  AND l.catalogue_ordinal = s.code / 2 "
                "WHERE a.locus_id = :locus ORDER BY a.rank_within_locus, s.position"
            ),
            {"locus": locus_id},
        ).all()
    labels: dict[int, list[str | None]] = {}
    for rank, _, label in rows:
        labels.setdefault(rank, []).append(label)
    return labels


@pytest.mark.parametrize("group_key", [None, "alpha"])
def test_a_PAGE_row_names_its_slots_as_the_stored_codes_say_and_as_its_listed_row_does(
    engine, client, loaded, group_key
):
    """⛔⛔ **"Show more" served every named slot as `outside_catalogue`.** The page borrowed the locus view's
    neighbour names with NO arrangement listed, so it resolved no ordinal at all: on origin/main rank 9's `g2`
    here arrived as `locus: null` — a real neighbour reported as one outside the catalogue — and the page's copy
    of rank 0 contradicted the listed one beside it."""
    query = {"group": group_key} if group_key else {}
    page = {
        row["rank"]: row
        for row in client.get(f"/api/v1/catalogues/{CATALOGUE}/loci/g1/arrangements", query_string=query)
        .get_json()["arrangements"]
    }  # fmt: skip
    expected = _independent_slot_labels(engine, loaded["locus_id"])
    # ⛔ Coverage first: every arrangement is on this one page, and two of them name something.
    assert sorted(page) == sorted(expected) == list(range(len(ARRANGEMENTS)))
    assert sum(label is not None for labels in expected.values() for label in labels) == 3
    for rank, row in page.items():
        assert [slot["locus"] for slot in row["slots"]] == expected[rank], rank
        for slot, code in zip(row["slots"], SLOT_CODES.get(rank, _CONTIG_ENDS), strict=True):
            reason = "contig_end" if code < 0 else (None if slot["locus"] is not None else "outside_catalogue")
            assert slot["absence_reason"] == reason, (rank, slot)
    assert page[9]["slots"][4] == {"signed_offset": -1, "locus": "g2", "absence_reason": None, "same_strand": True}
    assert page[9]["slots"][5]["absence_reason"] == "outside_catalogue", "ordinal 20 is no locus: that one IS outside"
    listed = {row["rank"]: row for row in _locus(client, **query).get_json()["arrangements"]["listed"]}
    for rank in set(listed) & set(page):
        assert page[rank] == listed[rank], f"the page's copy of #{rank + 1} disagrees with the listed one"


def test_the_SHELL_lists_the_axis_and_its_groups_and_tags_them(client):
    response = client.get(f"/api/v1/catalogues/{CATALOGUE}")
    assert response.get_json()["group_axis"] == {
        "axis": "species",
        "groups": [
            {"key": "beta", "label": "Probegenus beta", "genome_count": 9},
            {"key": "alpha", "label": "Probegenus alpha", "genome_count": 5},
        ],
    }
    # ⛔ The groups are loaded into an existing catalogue, so the tag carries their fingerprint.
    assert response.headers["ETag"].count("-") == 2 and '-g' in response.headers["ETag"]
    ungrouped = client.get("/api/v1/catalogues/probe-nuna4")
    assert ungrouped.get_json()["group_axis"] is None
    assert ungrouped.headers["ETag"].count("-") == 1


def test_a_grouped_locus_is_tagged_by_ITS_group(client):
    tags = {key: _locus(client, group=key).headers["ETag"] for key in ("alpha", "beta")}
    plain = _locus(client).headers["ETag"]
    assert len({*tags.values(), plain}) == 3
    assert all(tag.startswith(plain.rstrip('"')) for tag in tags.values())


def test_the_species_and_catalogue_lists_carry_RANK_and_PARENT(client):
    species = {entry["key"]: entry for entry in client.get("/api/v1/species").get_json()["species"]}
    assert (species[GENUS_KEY]["taxonomic_rank"], species[GENUS_KEY]["parent_key"]) == ("genus", None)
    for key in ("alpha", "beta"):
        assert (species[key]["taxonomic_rank"], species[key]["parent_key"]) == ("species", GENUS_KEY)
        assert species[key]["published"] is False
    catalogues = {entry["key"]: entry for entry in client.get("/api/v1/catalogues").get_json()["catalogues"]}
    assert catalogues[CATALOGUE]["species"]["taxonomic_rank"] == "genus"
    assert catalogues[CATALOGUE]["group_axis"] == "species"


def _measure_warm(application, path, **query):
    """The route's statements on a WARM process — one throwaway request first.

    ⛔ A cold process pays the EC and KEGG name tables once (`reference_names`). Measured cold-then-warm, the plain
    click carried those two and the grouped one did not, so `grouped == plain + 2` failed 10 == 12 whenever this
    test ran first — and in a full run, where something else had warmed the cache, the same comparison would have
    let two EXTRA grouped statements through as long as the plain one happened to be the cold one.
    """
    client = application.test_client()
    assert client.get(path, query_string=query).status_code == 200
    with SqlCostOracle(application.extensions["bacatlas_database"].engine) as report:
        assert client.get(path, query_string=query).status_code == 200
    return report


def test_a_group_costs_the_locus_route_EXACTLY_two_statements_and_no_aggregation(application):
    """The group row, and every arrangement's `(rank, member_genome_ids)` — nothing that grows with the group."""
    path = f"/api/v1/catalogues/{CATALOGUE}/loci/g1"
    plain, grouped = _measure_warm(application, path), _measure_warm(application, path, group="alpha")
    assert grouped.statement_count == plain.statement_count + 2, "\n".join(r.summary() for r in grouped.statements)
    assert not [r.summary() for r in grouped.statements if "GROUP BY" in r.sql.upper() or "unnest" in r.sql.lower()]


def test_the_arrangement_PAGE_costs_three_statements_and_a_group_EXACTLY_two_more(application):
    """⭐ The locus row, the page, and its slots' names — plus the species resolution; a group adds its row and its
    counts. ⛔ Exact, both: the page used to pay the whole locus view (10 statements here) and still name no slot."""
    path = f"/api/v1/catalogues/{CATALOGUE}/loci/g1/arrangements"
    plain, grouped = _measure_warm(application, path), _measure_warm(application, path, group="alpha")
    assert plain.statement_count == 1 + 3, "\n".join(r.summary() for r in plain.statements)
    assert grouped.statement_count == plain.statement_count + 2, "\n".join(r.summary() for r in grouped.statements)
    assert not [r.summary() for r in grouped.statements if "GROUP BY" in r.sql.upper() or "unnest" in r.sql.lower()]


def test_the_count_is_by_GENOME_and_the_member_arrays_are_never_ordinals(engine, loaded):
    """⛔ A guard on the fixture itself: if ordinals equalled ids the space test above could not fail."""
    with Session(engine) as session:
        pairs = session.execute(
            select(GenomeCollectionMembership.genome_id, GenomeCollectionMembership.collection_genome_ordinal)
            .join(Genome, Genome.genome_id == GenomeCollectionMembership.genome_id)
            .where(Genome.sample_id.in_(GENOMES))
        ).all()  # fmt: skip
        assert session.execute(select(func.count()).select_from(PangenomeGenomeGroup)).scalar_one() >= 2
    assert len(pairs) == 14 and sum(genome_id == ordinal for genome_id, ordinal in pairs) == 0


# ── the registry: the genus is a taxon, and its cohort is declared ─────────────────────────────
def test_the_registry_creates_KLEBSIELLA_as_a_genus_and_the_species_as_species(session):
    from bacatlas_backend.ingest.ingest_pathogen_species import ingest_pathogen_species

    ids = ingest_pathogen_species(session, ["klebsiella", "kp"])
    rows = {key: session.get(PathogenSpecies, ids[key]) for key in ("klebsiella", "kp")}
    assert (rows["klebsiella"].scientific_name, rows["klebsiella"].ncbi_taxonomy_id) == ("Klebsiella", 570)
    assert rows["klebsiella"].taxonomic_rank == "genus"
    assert (rows["kp"].taxonomic_rank, rows["kp"].ncbi_taxonomy_id) == ("species", 573)


def test_the_registry_REFUSES_a_row_whose_rank_disagrees_rather_than_re_ranking_it(session):
    from bacatlas_backend.ingest.ingest_pathogen_species import RegistryDisagrees, ingest_pathogen_species

    session.add(PathogenSpecies(species_key="klebsiella", scientific_name="Klebsiella", taxonomic_rank="species"))
    session.flush()
    with pytest.raises(RegistryDisagrees, match="klebsiella is 'species' in the database and 'genus'"):
        ingest_pathogen_species(session, ["klebsiella"])


def test_the_klebsiella_5k_cohort_is_DECLARED_with_all_five_keys():
    from bacatlas_backend.ingest.ingest_pangenome_run import catalogue_key_for
    from bacatlas_backend.ingest.published_cohorts import cohort_for

    cohort = cohort_for("klebsiella", "genus5k")
    assert (cohort.label, cohort.collection_key, cohort.catalogue_key) == ("Klebsiella genus", "5k", "klebsiella-5k")
    assert cohort.genome_count is None, "nothing has been ingested; a count here would be nuna's, not a database's"
    assert catalogue_key_for("klebsiella", cohort.collection_key) == cohort.catalogue_key


def test_a_catalogue_RELOAD_deletes_its_groups_and_clears_its_axis(session, loaded, capsys):
    """⛔ A reload may be over another roster; groups left behind would count genomes the catalogue no longer holds."""
    from bacatlas_backend.ingest.ingest_locus_catalogue import _delete_pangenome_layer

    pangenome_id = loaded["pangenome_id"]
    assert session.execute(
        select(func.count()).select_from(PangenomeGenomeGroup).where(PangenomeGenomeGroup.pangenome_id == pangenome_id)
    ).scalar_one() >= 2, "nothing to delete, so this test would pass vacuously"
    _delete_pangenome_layer(session, pangenome_id)
    assert session.execute(
        select(func.count()).select_from(PangenomeGenomeGroup).where(PangenomeGenomeGroup.pangenome_id == pangenome_id)
    ).scalar_one() == 0
    axis = session.execute(select(Pangenome.group_axis).where(Pangenome.pangenome_id == pangenome_id)).scalar_one()
    assert axis is None
    assert "re-run `--stage genome-groups`" in capsys.readouterr().out
