"""A catalogue's GROUP AXIS — the "Anchor to species:" row — as the shell and the locus routes read it.

⭐ **David, 2026-12-10.** On the Klebsiella genus catalogue a reader anchors the page to one species: the
neighbourhood buttons re-order so that species' commonest comes first, and each fills with the share of the
arrangement's genomes that are that species. Generic over the AXIS (`pangenome.group_axis`): the same code will
anchor a species page to a sublineage or an ST.

⛔ **The per-arrangement count is an intersection done HERE, in Python, over ONE statement** — the locus's
arrangements' `(rank, member_genome_ids)` against the group's `member_genome_ids`, both `genome_id` space. Never a
`GROUP BY` / `unnest` over `locus_arrangement` on a locus route: `test_route_cost` forbids an aggregation over the
locus tables anywhere but the shell, and Postgres has no array intersection without the `intarray` extension, which
this database does not load. The cost is one pass over the locus's member ids — the genes at that locus — with a
C-level set intersection per arrangement.

⚠ **The count is of GENOMES, deduplicated per arrangement.** A genome at ρ > 1 can sit in two arrangements at one
locus, and then it counts once in each — the same convention as `member_genome_count`, which is the share's
denominator.
"""

from __future__ import annotations

from array import array
from collections.abc import Iterable
from dataclasses import dataclass
from hashlib import blake2b

from sqlalchemy import select
from sqlalchemy.orm import Session

from bacatlas_backend.models.locus_arrangement import LocusArrangement
from bacatlas_backend.models.pangenome import Pangenome
from bacatlas_backend.models.pangenome_genome_group import PangenomeGenomeGroup


class GroupNotFound(LookupError):
    """`?group=` named no group of this catalogue — or the catalogue anchors on no axis at all."""


@dataclass(frozen=True)
class GroupAnchor:
    """The anchored group, as the locus response states it — with both of its denominators."""

    axis: str
    key: str
    label: str
    #: The group's genomes in the whole catalogue — what the control's option prints.
    catalogue_genome_count: int
    #: ⭐ How many of them carry at least one gene at THIS locus — from `locus.present_genome_ids`, which counts a
    #: genome with no recorded neighbourhood too. ⚠ Not the sum of the arrangements' group counts: a genome at
    #: ρ > 1 sits in two of them, and one alone on its contig sits in none.
    locus_genome_count: int


@dataclass(frozen=True)
class GroupListing:
    """One group as the shell lists it — never its members, which the shell does not need."""

    key: str
    label: str
    genome_count: int


def resolve_group(session: Session, pangenome: Pangenome, group_key: str) -> PangenomeGenomeGroup:
    """The group `?group=` names on this catalogue's axis — ONE statement, or a `GroupNotFound` naming which miss.

    ⛔ Two different misses, two different sentences: a catalogue with no axis has no groups at all (and costs no
    statement to say so), while a key the axis does not hold is a typo or another catalogue's group.
    """
    if pangenome.group_axis is None:
        raise GroupNotFound(
            f"the {pangenome.catalogue_key!r} catalogue anchors on no group axis, so it has no group {group_key!r}"
        )
    group = session.execute(
        select(PangenomeGenomeGroup).where(
            PangenomeGenomeGroup.pangenome_id == pangenome.pangenome_id,
            PangenomeGenomeGroup.axis == pangenome.group_axis,
            PangenomeGenomeGroup.group_key == group_key,
        )
    ).scalar_one_or_none()
    if group is None:
        raise GroupNotFound(
            f"no {pangenome.group_axis} group {group_key!r} in the {pangenome.catalogue_key!r} catalogue"
        )
    return group


def list_groups(session: Session, pangenome: Pangenome) -> list[GroupListing]:
    """The shell's groups, in `display_order` — ONE statement, and none when the catalogue has no axis."""
    if pangenome.group_axis is None:
        return []
    return [
        GroupListing(key=key, label=label, genome_count=count)
        for key, label, count in session.execute(
            select(
                PangenomeGenomeGroup.group_key, PangenomeGenomeGroup.group_label, PangenomeGenomeGroup.genome_count
            )
            .where(
                PangenomeGenomeGroup.pangenome_id == pangenome.pangenome_id,
                PangenomeGenomeGroup.axis == pangenome.group_axis,
            )
            .order_by(PangenomeGenomeGroup.display_order)
        ).all()
    ]


def group_genome_counts(session: Session, *, locus_id: int, member_genome_ids: Iterable[int]) -> dict[int, int]:
    """`{rank_within_locus: the group's genomes in that arrangement}` for EVERY arrangement here. One statement.

    ⛔ Every arrangement, not the listed few: which few are listed is decided BY these counts, so they cannot be
    computed from the listing.
    """
    members = frozenset(member_genome_ids)
    rows = session.execute(
        select(LocusArrangement.rank_within_locus, LocusArrangement.member_genome_ids).where(
            LocusArrangement.locus_id == locus_id
        )
    ).all()
    return {rank: len(members.intersection(genome_ids or ())) for rank, genome_ids in rows}


def group_order(counts: dict[int, int]) -> list[int]:
    """The ranks in GROUP order: the group's genome count descending, then the global rank ascending.

    ⭐ The tie-break is the global rank so the order is total and stable — and so a group absent from a locus
    (every count 0) leaves the arrangements in exactly the order the page shows without a group.
    """
    return sorted(counts, key=lambda rank: (-counts[rank], rank))


def group_anchor(group: PangenomeGenomeGroup, present_genome_ids: Iterable[int] | None) -> GroupAnchor:
    """The response's `group_anchor`, with the locus denominator counted from the locus's own present genomes."""
    members = frozenset(group.member_genome_ids)
    return GroupAnchor(
        axis=group.axis,
        key=group.group_key,
        label=group.group_label,
        catalogue_genome_count=group.genome_count,
        locus_genome_count=len(members.intersection(present_genome_ids or ())),
    )


def group_fingerprint(group: PangenomeGenomeGroup) -> str:
    """What a grouped response's validator keys on: the group's identity AND its members.

    ⛔ The groups are loaded into an EXISTING catalogue by their own stage, so a re-run that moves one genome
    changes every grouped body without moving the pangenome id — `a-validator-must-track-shape-not-just-data`.
    """
    digest = blake2b(digest_size=8)
    digest.update(f"{group.axis}\x1f{group.group_key}\x1f{group.group_label}\x1f".encode())
    digest.update(array("i", sorted(group.member_genome_ids)).tobytes())
    return f"g{digest.hexdigest()}"


def group_listing_fingerprint(axis: str, groups: list[GroupListing]) -> str:
    """The shell's validator suffix for its `group_axis` block — every field that block serves, and nothing else."""
    digest = blake2b(digest_size=8)
    digest.update(axis.encode())
    for group in groups:
        digest.update(f"\x1e{group.key}\x1f{group.label}\x1f{group.genome_count}".encode())
    return f"g{digest.hexdigest()}"
