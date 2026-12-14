"""`--stage landing`: re-picks every catalogue's landing from stored rows, and refuses a ranking it cannot trust."""

from __future__ import annotations

import pytest
from sqlalchemy import select

from bacatlas_backend.ingest.ingest_command_line import main
from bacatlas_backend.ingest.repick_landing_locus import LandingRepickRefused, repick_landing_loci
from bacatlas_backend.models.locus import Locus
from bacatlas_backend.models.pangenome import Pangenome
from tests.conftest import make_locus

#: (label, symbol, member genomes, interest score). The 9-genome gyrA fragment ranks first; the gene's own
#: locus (71,425 genomes) ranks fourth; the landing must be it.
ROWS = [
    ("10", "gyrA", 9, 9.0),
    ("11", "rpoB", 71_000, 8.0),
    ("12", "fimA", 19, 7.0),
    ("13", "gyrA", 71_425, 6.0),
    ("14", None, 40, 5.0),
]


def _catalogue(session, seeded, rows=ROWS, *, landing_label="12", chips=("10", "11", "12", "13")):
    pangenome = seeded["pangenome"]
    loci = [
        make_locus(
            seeded, ordinal=i, label=label, bakta_gene_symbol=symbol, member_genome_count=genomes, interest_score=score
        )
        for i, (label, symbol, genomes, score) in enumerate(rows)
    ]
    session.add_all(loci)
    session.flush()
    by_label = {locus.node_label: locus.locus_id for locus in loci}
    pangenome.landing_locus_id = by_label[landing_label]
    pangenome.example_locus_ids = [by_label[label] for label in chips]
    session.flush()
    return pangenome, by_label


def test_the_stage_moves_the_landing_to_the_gyrA_held_by_the_most_genomes(session, seeded):
    pangenome, by_label = _catalogue(session, seeded)
    report = repick_landing_loci(session)
    session.expire_all()
    assert session.get(Pangenome, pangenome.pangenome_id).landing_locus_id == by_label["13"]
    (pick,) = report.picks
    assert (pick.before_label, pick.after_label) == ("12", "13")
    assert (pick.after_genomes, pick.landing_symbol_loci) == (71_425, 2)
    assert pick.changed
    assert "12 (fimA, 19 genomes) -> 13 (gyrA, 71,425 of 100 genomes)" in report.render()


def test_a_second_run_changes_nothing(session, seeded):
    _catalogue(session, seeded)
    repick_landing_loci(session)
    (pick,) = repick_landing_loci(session).picks
    assert not pick.changed and pick.after_label == "13"


def test_stored_chips_the_ranking_does_not_reproduce_are_refused_and_nothing_is_written(session, seeded):
    pangenome, by_label = _catalogue(session, seeded, chips=("11", "10", "12", "13"))  # not the ranking's order
    with pytest.raises(LandingRepickRefused, match="not the ingest's"):
        repick_landing_loci(session)
    session.expire_all()
    assert session.get(Pangenome, pangenome.pangenome_id).landing_locus_id == by_label["12"]


def test_a_catalogue_with_no_gyrA_opens_on_the_rankings_first(session, seeded):
    rows = [("20", "fimA", 19, 3.0), ("21", "rpoB", 99, 4.0), ("22", None, 5, 1.0)]
    pangenome, by_label = _catalogue(session, seeded, rows, landing_label="20", chips=("21", "20", "22"))
    (pick,) = repick_landing_loci(session).picks
    session.expire_all()
    assert session.get(Pangenome, pangenome.pangenome_id).landing_locus_id == by_label["21"]
    assert pick.landing_symbol_loci == 0
    assert "no gyrA locus: the ranking's first" in repick_landing_loci(session).render()


def test_the_command_line_runs_it_with_no_catalogue_named(engine, session, seeded, capsys):
    pangenome, by_label = _catalogue(session, seeded)
    session.commit()
    try:
        assert main(["--database-url", engine.url.render_as_string(hide_password=False), "--stage", "landing"]) == 0
        assert "-> 13 (gyrA" in capsys.readouterr().out
        session.expire_all()
        assert session.get(Pangenome, pangenome.pangenome_id).landing_locus_id == by_label["13"]
    finally:
        # ⚠ committed above, so the module's later tests would see these loci: take them back out
        session.expire_all()
        fresh = session.get(Pangenome, pangenome.pangenome_id)
        fresh.landing_locus_id = None
        fresh.example_locus_ids = None
        session.flush()
        for locus in session.execute(select(Locus).where(Locus.node_label.in_(list(by_label)))).scalars():
            session.delete(locus)
        session.commit()
