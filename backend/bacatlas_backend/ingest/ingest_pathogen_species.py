"""The taxon registry — four rows today, and the vocabulary that stops a load silently halving.

⭐ **A row is a taxon at a RANK** (David, 2026-12-10): `klebsiella` is the GENUS that owns the genus catalogue
`klebsiella-5k`; `ecoli`, `kp` and `pa` are species. The 13 other species of the genus are NOT here — they are
created by `--stage genome-groups` from the catalogue's own species table, with no NCBI taxonomy id, because an
id typed in here from memory is a wrong link with nothing to say so.

⛔ **THREE VOCABULARIES NAME THE SAME ORGANISM, AND NO TWO OF THEM AGREE.**

    the browser key    `ecoli` · `kp`          `published.tsv`, the URL, `species_key`
    the parquets       `ecoli` · `kpneumoniae` `{BS}_meta.parquet`'s `species` column
    the scientific     `Escherichia coli` · `Klebsiella pneumoniae`

Joining the first two as if they were one string is not a hypothetical: it matches every *E. coli*
genome and **no Klebsiella genome at all**, so a 280-genome load silently becomes a 122-genome load
that looks entirely successful. The map below is the only permitted translation, and it is
exhaustive — an unrecognised value raises rather than being dropped.
"""

from __future__ import annotations

from sqlalchemy import select
from sqlalchemy.orm import Session

from bacatlas_backend.models.pathogen_species import PathogenSpecies

#: The parquets' `species` value → the browser's `species_key`. ⛔ Exhaustive by design.
SPECIES_KEY_BY_PARQUET_VALUE = {
    "ecoli": "ecoli",
    "kpneumoniae": "kp",
}

#: `species_key` → (scientific name, NCBI taxonomy id, taxonomic rank). The taxa the browser publishes today.
#: ⚠ `pa` has NO entry in `SPECIES_KEY_BY_PARQUET_VALUE` above, and that is not an omission: the PsA
#: `_meta` parquets carry no `species` column at all (10 columns, the kp71k schema), so there is no parquet
#: value to translate. Its loads name the species instead — `ingest_genome_gene_table` takes `species_key`
#: for exactly that reason, and refuses the `.nseq`-only route without it.
#: ⚠ `klebsiella` likewise has no parquet value: its genomes are loaded with `--species-key klebsiella` and
#: re-pointed at their own species by `--stage genome-groups --group-axis species`.
PUBLISHED_SPECIES = {
    "ecoli": ("Escherichia coli", 562, "species"),
    "kp": ("Klebsiella pneumoniae", 573, "species"),
    "pa": ("Pseudomonas aeruginosa", 287, "species"),
    "klebsiella": ("Klebsiella", 570, "genus"),
}


class RegistryDisagrees(ValueError):
    """A registry key's row holds a different rank from the registry — refused, never repaired in passing."""


def species_key_for_parquet_value(value: str) -> str:
    """Translate `{BS}_meta.parquet`'s `species` into the browser's key, or raise saying so."""
    try:
        return SPECIES_KEY_BY_PARQUET_VALUE[value]
    except KeyError:
        raise KeyError(
            f"the parquets name a species {value!r} that has no browser key. Add it to "
            f"SPECIES_KEY_BY_PARQUET_VALUE — known: {sorted(SPECIES_KEY_BY_PARQUET_VALUE)}. It is "
            "raised rather than skipped because a dropped species looks exactly like a successful "
            "load of a smaller cohort."
        ) from None


def ingest_pathogen_species(session: Session, species_keys: list[str] | None = None) -> dict[str, int]:
    """Ensure a row per species; return `{species_key: pathogen_species_id}`.

    Idempotent by `species_key`, and it never updates an existing row's `default_pangenome_id` —
    that pointer is flipped by `publish_pangenome`, in its own transaction, and an ingest that
    touched it here could unpublish a live catalogue as a side effect of loading a new one.
    """
    wanted = species_keys or list(PUBLISHED_SPECIES)
    rows = {
        row.species_key: row
        for row in session.execute(
            select(PathogenSpecies).where(PathogenSpecies.species_key.in_(wanted))
        ).scalars()
    }
    # ⛔ A registry row whose RANK disagrees is refused, not quietly re-ranked: the level control files a
    # catalogue under its taxon's rank, so a genus stored as a species would move a catalogue between levels
    # with nothing in the load saying so.
    disagree = [
        f"{key} is {row.taxonomic_rank!r} in the database and {PUBLISHED_SPECIES[key][2]!r} in the registry"
        for key, row in sorted(rows.items())
        if key in PUBLISHED_SPECIES and row.taxonomic_rank != PUBLISHED_SPECIES[key][2]
    ]
    if disagree:
        raise RegistryDisagrees("; ".join(disagree))
    existing = {key: row.pathogen_species_id for key, row in rows.items()}
    for species_key in wanted:
        if species_key in existing:
            continue
        scientific_name, taxonomy_id, rank = PUBLISHED_SPECIES[species_key]
        row = PathogenSpecies(
            species_key=species_key, scientific_name=scientific_name, ncbi_taxonomy_id=taxonomy_id,
            taxonomic_rank=rank,
        )
        session.add(row)
        session.flush()
        existing[species_key] = row.pathogen_species_id
    return existing
