"""The anchor box's search: what a typed ID matches, and in what order (David, 2026-12-02).

⭐ The anchor box is TYPED into, not scrolled — at 71,435 genomes a list is *"completely unusable"*.
So the order of a query's matches is what the reader sees first: the genome whose ID IS the query,
then those whose ID STARTS with it, then the rest, each tier in collection order. And `GCA_` /
`GCF_` are the GenBank and RefSeq copies of ONE assembly, so naming either finds the other.

⚠ Built on the schema probe: the loaded probe cohort is 200 BioSample-keyed genomes, which holds no
NCBI assembly and no pair of IDs one of which starts another — neither rule could fail there.
"""

from __future__ import annotations

import pytest

from bacatlas_backend.models.enumerations import SampleIdentifierKind
from bacatlas_backend.models.genome import Genome
from bacatlas_backend.services.genome_listing_service import list_genomes, query_needles
from tests.test_genome_source_groups import _join_catalogue


@pytest.mark.parametrize(
    ("query", "needles"),
    [
        ("SAMN07312724", ("SAMN07312724",)),
        ("  samn0731  ", ("SAMN0731",)),
        ("GCF_000016305.1", ("GCA_000016305.1", "GCF_000016305.1")),
        ("gca_000016305", ("GCA_000016305", "GCF_000016305")),
        # ⚠ Only the NCBI prefix itself swaps: a query merely CONTAINING one is matched as typed.
        ("X_GCF_1", ("X_GCF_1",)),
        ("", ()),
        ("   ", ()),
    ],
)
def test_the_needles_a_query_becomes(query, needles):
    assert query_needles(query) == needles


def _catalogue(session, seeded, genomes):
    """Add `genomes` — (sample_id, kind) — to the seeded pangenome in the order given."""
    pangenome = seeded["pangenome"]
    for ordinal, (sample_id, kind) in enumerate(genomes):
        genome = Genome(
            pathogen_species_id=seeded["species"].pathogen_species_id,
            sample_id=sample_id,
            sample_id_kind=kind,
            is_complete_assembly=None,
            strand_is_observed=True,
        )
        session.add(genome)
        session.flush()
        _join_catalogue(session, pangenome, genome, ordinal=ordinal)
    return pangenome


BIOSAMPLE = SampleIdentifierKind.BIOSAMPLE
STEM = SampleIdentifierKind.ASSEMBLY_STEM


def test_the_ID_that_IS_the_query_comes_first_then_those_it_STARTS(session, seeded):
    pangenome = _catalogue(
        session,
        seeded,
        [
            ("SAMEA97SAMN973127", BIOSAMPLE),  # contains the query, mid-ID
            ("SAMN97312799", BIOSAMPLE),  # starts with it
            ("SAMN973127", BIOSAMPLE),  # IS it
            ("SAMN97312700", BIOSAMPLE),  # starts with it, later in the collection
        ],
    )

    listing = list_genomes(session, pangenome, query="samn973127", limit=10)

    assert [genome.sample_id for genome in listing.genomes] == [
        "SAMN973127",
        "SAMN97312799",
        "SAMN97312700",
        "SAMEA97SAMN973127",
    ]
    assert listing.matched_genome_count == 4


def test_an_empty_query_keeps_COLLECTION_order(session, seeded):
    pangenome = _catalogue(
        session, seeded, [("SAMN97400002", BIOSAMPLE), ("SAMN97400001", BIOSAMPLE)]
    )

    listing = list_genomes(session, pangenome, query="", limit=10)

    assert [genome.sample_id for genome in listing.genomes] == ["SAMN97400002", "SAMN97400001"]


@pytest.mark.parametrize("query", ["GCA_000016305.1", "gcf_000016305.1", "GCF_000016305"])
def test_GCA_and_GCF_name_ONE_assembly(session, seeded, query):
    pangenome = _catalogue(
        session,
        seeded,
        [
            ("SAMN97500001", BIOSAMPLE),
            ("GCF_000016305.1_ASM1630v1_genomic", STEM),
            ("GCF_000016306.1_ASM1630v1_genomic", STEM),
        ],
    )

    listing = list_genomes(session, pangenome, query=query, limit=10)

    assert [genome.sample_id for genome in listing.genomes] == ["GCF_000016305.1_ASM1630v1_genomic"]
    # ⚠ The query is echoed as typed (trimmed), not as the needle it became.
    assert listing.query == query


def test_a_number_alone_matches_inside_EITHER_kind_of_ID(session, seeded):
    """The digits a reader remembers find the genome whatever its prefix."""
    pangenome = _catalogue(
        session,
        seeded,
        [("SAMN97600016305", BIOSAMPLE), ("GCF_976000163.1_ASM1v1_genomic", STEM), ("SAMN97699999", BIOSAMPLE)],
    )

    listing = list_genomes(session, pangenome, query="9760001630", limit=10)

    assert [genome.sample_id for genome in listing.genomes] == ["SAMN97600016305"]
    listing = list_genomes(session, pangenome, query="976000163", limit=10)
    assert {genome.sample_id for genome in listing.genomes} == {
        "SAMN97600016305",
        "GCF_976000163.1_ASM1v1_genomic",
    }
