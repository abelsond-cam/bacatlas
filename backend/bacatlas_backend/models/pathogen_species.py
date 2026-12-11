"""The taxon registry, and the pointer that says which catalogue each one serves BY DEFAULT.

⭐ **A row is a TAXON at a rank, not only a species** (David, 2026-12-10). The Klebsiella GENUS catalogue
(`klebsiella-5k`, 14 species) needs a row for the genus that owns the catalogue and a row for each species its
genomes belong to, and the page's "Choose a taxonomic level:" reads the rank. The table keeps its name —
`pathogen_species` is in every foreign key and every dump — and `taxonomic_rank` says what a row is.
"""

from __future__ import annotations

from sqlalchemy import CheckConstraint, ForeignKey, Integer, SmallInteger, String, UniqueConstraint
from sqlalchemy.orm import Mapped, mapped_column

from bacatlas_backend.database import Base

#: The ranks a row may hold, ordered from the broadest. ⛔ The page's level control orders its options by
#: THIS tuple, never alphabetically — "family, genus, species, subspecies" is the order a reader expects.
TAXONOMIC_RANKS = ("family", "genus", "species", "subspecies")


class PathogenSpecies(Base):
    """One taxon the browser publishes or groups by. Klebsiella (genus), E. coli, P. aeruginosa …"""

    __tablename__ = "pathogen_species"
    __table_args__ = (
        UniqueConstraint("species_key"),
        # ⛔ Hand-added in the migration too: Alembic compares no CHECK on an existing table, so
        # `test_migration_round_trip` asserts both exist after `upgrade head`.
        CheckConstraint(
            "taxonomic_rank IN (" + ", ".join(f"'{rank}'" for rank in TAXONOMIC_RANKS) + ")",
            name="taxonomic_rank_is_known",
        ),
        # A taxon is not its own parent: the walk up from a species must end.
        CheckConstraint(
            "parent_pathogen_species_id IS NULL OR parent_pathogen_species_id <> pathogen_species_id",
            name="parent_is_another_taxon",
        ),
    )

    pathogen_species_id: Mapped[int] = mapped_column(SmallInteger, primary_key=True, autoincrement=True)

    #: The short key the URL and `published.tsv` use: `ecoli`, `kp`, `mtb`.
    species_key: Mapped[str] = mapped_column(String(32), nullable=False)
    scientific_name: Mapped[str] = mapped_column(String(128), nullable=False)
    #: ⚠ NULL where nobody looked it up. The genome-groups stage creates a row per species of a genus catalogue
    #: and invents no taxonomy id for any of them — a guessed id is a wrong link with nothing to say so.
    ncbi_taxonomy_id: Mapped[int | None] = mapped_column(Integer, nullable=True)

    #: ⭐ `family` | `genus` | `species` | `subspecies` (`TAXONOMIC_RANKS`). The page's level control lists the
    #: DISTINCT ranks of the catalogues on offer and the microbe list shows only that level's taxa.
    #: ⚠ `species` by default, which is what every row written before 2026-12-10 was.
    taxonomic_rank: Mapped[str] = mapped_column(
        String(16), nullable=False, default="species", server_default="species"
    )
    #: ⭐ The taxon one rank up — a species of a genus catalogue points at the genus row (`kp` → `klebsiella`).
    #: NULL where none is recorded, which is not a claim that the taxon has no parent.
    #: ⛔ The foreign key is NAMED by hand: the convention's `fk_pathogen_species__parent_pathogen_species_id__
    #: pathogen_species` is 65 characters, past Postgres' 63, and SQLAlchemy would substitute a hashed name nobody
    #: wrote — which Alembic then reports as drift forever (see `locus_similarity`'s module note).
    parent_pathogen_species_id: Mapped[int | None] = mapped_column(
        SmallInteger,
        ForeignKey("pathogen_species.pathogen_species_id", name="fk_pathogen_species__parent__pathogen_species"),
        nullable=True,
    )

    #: ⭐ The catalogue this species serves when the URL names no model — its DEFAULT, not its only
    #: one. Ingest builds a new pangenome alongside the live one, verifies it, and flips this pointer
    #: in a single transaction, which is what makes republishing atomic and rollback one UPDATE. The
    #: FK is DEFERRABLE so the flip and the partition attach can share a transaction.
    #:
    #: ⛔ **This is NOT `pangenome.is_published`, and the two answer different questions.** A species
    #: can hold several catalogues at once — nuna4 and nuna5, or a sensitive and a less-sensitive
    #: model — and a reader addresses any of them directly by `pangenome.catalogue_key`.
    #: `is_published` says *offer this one in the picker*; this column says *serve this one when
    #: asked for the bare species*. Renamed from `published_pangenome_id` on 2026-09-25, because two
    #: different facts both called "published" is the vocabulary collision this project keeps paying
    #: for.
    default_pangenome_id: Mapped[int | None] = mapped_column(
        ForeignKey("pangenome.pangenome_id", deferrable=True, initially="DEFERRED", use_alter=True),
        nullable=True,
    )

    def __repr__(self) -> str:
        return f"<PathogenSpecies {self.species_key} ({self.scientific_name})>"
