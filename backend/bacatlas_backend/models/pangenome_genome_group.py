"""Which GROUP each genome of a catalogue belongs to, on one axis — the "Anchor to species:" row's data.

⭐ **David, 2026-12-10.** The Klebsiella genus catalogue (`klebsiella-5k`, 14 species) lets a reader anchor the
page to one SPECIES: the neighbourhood buttons re-order so that species' commonest comes first, and each fills
with the share of the arrangement's genomes that are that species. The same mechanism will later anchor a
species page to a sublineage or an ST, and a family page to a genus — so the table is built around a generic
AXIS (`species` now), never around "species" hard-wired.

⛔ **`member_genome_ids` is in the SAME id space as `locus_arrangement.member_genome_ids` and
`locus.present_genome_ids`: `genome.genome_id`, sorted ascending.** NOT the collection ordinal — the catalogue
ingest resolves ordinals to `genome_id` before it writes an arrangement (`ingest_locus_catalogue`: "nothing
downstream ever holds a positional index that a re-export would renumber"). A group in ordinal space would
intersect a different set of genomes with every arrangement and every count would still look plausible.

⭐ **Why the members are stored as one array per group, and not as a column on `genome`.** A genome belongs to
one species everywhere, but a sublineage or an ST is a fact about a genome in ONE catalogue's typing, and the
locus route needs the whole group as one row: it intersects the members with each arrangement's in Python, in
one statement, with no GROUP BY over the locus tables (`test_route_cost`). The species axis ALSO writes
`genome.pathogen_species_id`, so every genome carries its species in BacAtlas whatever page it is seen from.

⚠ The groups of one (catalogue, axis) PARTITION its collection: every collection genome in exactly one group.
The stage refuses a file that does not, and writes nothing; no CHECK can say it across rows.
"""

from __future__ import annotations

from sqlalchemy import CheckConstraint, ForeignKey, Integer, SmallInteger, String, UniqueConstraint
from sqlalchemy.dialects.postgresql import ARRAY
from sqlalchemy.orm import Mapped, mapped_column

from bacatlas_backend.database import Base

#: The axes a catalogue may anchor on, and what the page calls each. ⛔ The ingest refuses any other: an axis
#: the page cannot label is a control the page cannot draw (`GroupAnchorBox`'s label is chosen from this
#: vocabulary). Adding one is adding it here AND to the frontend's label map.
GROUP_AXES = ("species", "sublineage", "st", "genus")


class PangenomeGenomeGroup(Base):
    """One group of one catalogue's genomes on one axis — its key, its label and its members."""

    __tablename__ = "pangenome_genome_group"
    __table_args__ = (
        UniqueConstraint("pangenome_id", "axis", "group_key"),
        # ⭐ `display_order` is a total order within an axis: the control lists the groups in it, so two
        # groups sharing a position would be ordered by whatever the planner returned first.
        UniqueConstraint("pangenome_id", "axis", "display_order"),
        # ⛔ The count IS the array's length. The control prints "K. pneumoniae — 412 genomes" from the count,
        # and the locus route intersects the array; a count that disagreed with its own members would print a
        # denominator the fill was not computed over.
        CheckConstraint("genome_count = cardinality(member_genome_ids)", name="genome_count_is_its_members"),
        CheckConstraint("genome_count > 0", name="group_is_not_empty"),
        CheckConstraint("length(axis) > 0 AND length(group_key) > 0", name="axis_and_key_not_blank"),
        CheckConstraint("length(btrim(group_label)) > 0", name="label_not_blank"),
        CheckConstraint("display_order >= 0", name="display_order_is_not_negative"),
    )

    pangenome_genome_group_id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    #: ⚠ CASCADE: a catalogue's groups are meaningless without it, and dropping an old generation must not
    #: be blocked by them. The leading column of both unique indexes, so the FK needs no index of its own.
    pangenome_id: Mapped[int] = mapped_column(
        ForeignKey("pangenome.pangenome_id", ondelete="CASCADE"), nullable=False
    )
    #: One of `GROUP_AXES` — `species` for the genus catalogue.
    axis: Mapped[str] = mapped_column(String(16), nullable=False)
    #: What the URL carries (`?group=kp`). For the species axis it is ALSO that species' `species_key`.
    group_key: Mapped[str] = mapped_column(String(64), nullable=False)
    #: What a reader sees — `Klebsiella pneumoniae`. The page abbreviates the genus itself.
    group_label: Mapped[str] = mapped_column(String(128), nullable=False)
    genome_count: Mapped[int] = mapped_column(Integer, nullable=False)
    #: `genome.genome_id`, ascending — see the module note for why it is not the collection ordinal.
    member_genome_ids: Mapped[list[int]] = mapped_column(ARRAY(Integer), nullable=False)
    #: 0-based: `genome_count` descending, then `group_key` ascending — written by the stage, never derived.
    display_order: Mapped[int] = mapped_column(SmallInteger, nullable=False)

    def __repr__(self) -> str:
        return f"<PangenomeGenomeGroup {self.axis}={self.group_key} ({self.genome_count} genomes)>"
