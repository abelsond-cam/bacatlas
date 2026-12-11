"""`--stage genome-groups` — which group each genome of a catalogue belongs to, on one axis.

⭐ **David, 2026-12-10.** The Klebsiella genus catalogue (`klebsiella-5k`, 5,138 genomes of 14 species) anchors on
SPECIES: the page's "Anchor to species:" row re-orders and fills the neighbourhood buttons by one species. The input
is one TSV per catalogue that nuna writes (`nuna.tl.locus_browser.write_genome_groups`):

    sample_id	group_key	group_label

— that header EXACTLY, tab-separated, one row per genome of the catalogue's collection. The stage runs AFTER
`--stage pangenome` (it is not part of `all`), on the NEWEST generation of `--run-id`, as `served-annotations` does.

It writes `pangenome_genome_group` (replacing this catalogue's rows for this axis) and `pangenome.group_axis`.
When the axis is `species` it ALSO makes each group a taxon and points each genome at it:

* a `pathogen_species` row per `group_key` — rank `species`, `scientific_name` = the label, parent = the
  catalogue's own taxon (`klebsiella`). An existing row is REUSED (`kp` is already *Klebsiella pneumoniae*), and
  given the catalogue's taxon as its parent where it had none;
* `genome.pathogen_species_id` = its group's row. ⛔ The genome stage inserts a genus genome under `klebsiella`,
  and a genome already loaded by another catalogue keeps the species it was first inserted with — so first-insert
  -wins used to be SILENT. Here a genome already naming a DIFFERENT species that is not the catalogue's own taxon
  is refused by name.

⛔ **Refused, with every problem named, and NOTHING written** — the whole file is checked before the first write:
a header that is not exactly the three columns; a row without three fields; an empty key or label; a duplicate
sample_id; one key carrying two labels, or one label carried by two keys; a collection genome the file does not name;
a file genome the collection does not hold; and, on the species axis, a key that cannot be a species key, a key
naming a taxon at another rank or the catalogue's own, an existing row whose name or parent disagrees, a label that is
ALREADY another key's scientific name (one organism, two rows), and a genome that already names a different species.
"""

from __future__ import annotations

import hashlib
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from sqlalchemy import ARRAY, Integer, any_, delete, literal, select, update
from sqlalchemy.orm import Session

from bacatlas_backend.models.genome import Genome
from bacatlas_backend.models.genome_collection import GenomeCollectionMembership
from bacatlas_backend.models.pangenome import Pangenome
from bacatlas_backend.models.pangenome_genome_group import GROUP_AXES, PangenomeGenomeGroup
from bacatlas_backend.models.pathogen_species import PathogenSpecies

#: The header, exactly — by position AND name. ⚠ Not "these columns somewhere": the file has one producer, and a
#: reordered or extra column is a different producer the stage was not written for.
HEADER = ("sample_id", "group_key", "group_label")

#: The axis whose groups are TAXA — it also writes `pathogen_species` rows and `genome.pathogen_species_id`.
SPECIES_AXIS = "species"

#: ⛔ What a group key must look like to become a `species_key`: it lands in `/species/<key>` URLs, where the
#: resolver tells a catalogue key from a species key by the HYPHEN (`_resolve_pangenome`), so a hyphen would route
#: a species as a catalogue; and `pathogen_species.species_key` is 32 characters.
_SPECIES_KEY = re.compile(r"^[A-Za-z0-9_.]{1,32}$")

#: Lengths of the `pangenome_genome_group` columns, checked here so an over-long value is a named refusal rather
#: than a database error half way through.
MAXIMUM_KEY_LENGTH = 64
MAXIMUM_LABEL_LENGTH = 128

#: How many examples a refusal names per problem.
_EXAMPLES = 10


class GenomeGroupsRefused(ValueError):
    """The file cannot be loaded against this catalogue as it stands; the message names every problem."""


@dataclass
class GenomeGroupsReport:
    """What the stage wrote, in counts that reconcile against the file and the collection."""

    catalogue_key: str
    axis: str
    path: str
    sha256: str
    collection_genome_count: int
    #: `(key, label, genome_count)` in display order.
    groups: list[tuple[str, str, int]] = field(default_factory=list)
    rows_replaced: int = 0
    species_created: list[str] = field(default_factory=list)
    species_reused: list[str] = field(default_factory=list)
    parents_set: list[str] = field(default_factory=list)
    genomes_repointed: int = 0
    genomes_already_there: int = 0

    def render(self) -> str:
        """The report the CLI prints — every group with its genome count, and the total against the collection."""
        total = sum(count for _, _, count in self.groups)
        lines = [
            f"genome-groups: {self.catalogue_key} · axis {self.axis} · {self.path}  sha256 {self.sha256[:16]}…",
            f"  {len(self.groups):,} groups · {total:,} genomes (the collection holds "
            f"{self.collection_genome_count:,}) · replaced {self.rows_replaced:,} row(s)",
        ]
        width = max((len(label) for _, label, _ in self.groups), default=0)
        for key, label, count in self.groups:
            lines.append(f"    {label:<{width}}  {count:>7,}  ({key})")
        if self.axis == SPECIES_AXIS:
            lines.append(
                f"  species rows: {len(self.species_created):,} created, {len(self.species_reused):,} reused"
                + (f" ({', '.join(self.species_reused)})" if self.species_reused else "")
                + f"; parent set on {len(self.parents_set):,}"
                + (f" ({', '.join(self.parents_set)})" if self.parents_set else "")
            )
            lines.append(
                f"  genomes pointed at their species: {self.genomes_repointed:,} moved, "
                f"{self.genomes_already_there:,} already there"
            )
        return "\n".join(lines)


def file_sha256(path: Path) -> str:
    """The file's sha256, reported beside it so the load names exactly what it read."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_genome_groups(path: Path) -> list[tuple[str, str, str]]:
    """Every `(sample_id, group_key, group_label)` row, or a refusal naming every malformed line and repeat.

    ⚠ Split on TAB and nothing else — no quoting is interpreted, so a label with a quote in it is read as written.
    Blank lines are skipped; surrounding whitespace on a field is not part of it.
    """
    problems: list[str] = []
    rows: list[tuple[str, str, str]] = []
    with open(path, encoding="utf-8", newline="") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        if tuple(header) != HEADER:
            raise GenomeGroupsRefused(
                f"{path}: the header is {header!r}; it must be exactly {list(HEADER)!r}, tab-separated"
            )
        for line_number, line in enumerate(handle, start=2):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            fields = [value.strip() for value in line.split("\t")]
            if len(fields) != len(HEADER):
                problems.append(f"line {line_number}: {len(fields)} field(s), not {len(HEADER)}")
                continue
            blank = [name for name, value in zip(HEADER, fields, strict=True) if not value]
            if blank:
                problems.append(f"line {line_number}: empty {blank}")
                continue
            rows.append((fields[0], fields[1], fields[2]))
    if problems:
        raise GenomeGroupsRefused(
            f"{path}: {len(problems):,} malformed line(s), nothing loaded:\n  " + "\n  ".join(problems[:20])
        )

    repeated = sorted(sample_id for sample_id, seen in Counter(row[0] for row in rows).items() if seen > 1)
    labels_by_key: dict[str, set[str]] = defaultdict(set)
    for _, key, label in rows:
        labels_by_key[key].add(label)
    two_labels = {key: sorted(labels) for key, labels in sorted(labels_by_key.items()) if len(labels) > 1}
    # ⛔ The mirror: one LABEL on two keys. On the species axis each new key becomes a `pathogen_species` row named
    # by its label, and nothing makes `scientific_name` unique — so two new keys spelling one organism made two taxa
    # with one name, each holding part of its genomes. On any axis it is two options the control prints identically.
    keys_by_label: dict[str, set[str]] = defaultdict(set)
    for _, key, label in rows:
        keys_by_label[label].add(key)
    two_keys = {label: sorted(keys) for label, keys in sorted(keys_by_label.items()) if len(keys) > 1}
    too_long = sorted(
        {f"key {key!r}" for _, key, _ in rows if len(key) > MAXIMUM_KEY_LENGTH}
        | {f"label {label!r}" for _, _, label in rows if len(label) > MAXIMUM_LABEL_LENGTH}
    )
    if repeated:
        problems.append(f"{len(repeated):,} sample_id(s) appear more than once: {repeated[:_EXAMPLES]}")
    if two_labels:
        problems.append(
            f"{len(two_labels):,} group_key(s) carry more than one label: "
            + "; ".join(f"{key!r} → {labels}" for key, labels in list(two_labels.items())[:_EXAMPLES])
        )
    if two_keys:
        problems.append(
            f"{len(two_keys):,} group_label(s) are carried by more than one group_key: "
            + "; ".join(f"{label!r} → {keys}" for label, keys in list(two_keys.items())[:_EXAMPLES])
        )
    if too_long:
        problems.append(
            f"longer than the columns hold (key {MAXIMUM_KEY_LENGTH}, label {MAXIMUM_LABEL_LENGTH}): "
            f"{too_long[:_EXAMPLES]}"
        )
    if problems:
        raise GenomeGroupsRefused(f"{path}: nothing loaded —\n  " + "\n  ".join(problems))
    return rows


def _collection_genomes(session: Session, pangenome: Pangenome) -> dict[str, tuple[int, int]]:
    """`{sample_id: (genome_id, pathogen_species_id)}` for every genome of the catalogue's collection. One statement."""
    return {
        sample_id: (genome_id, species_id)
        for sample_id, genome_id, species_id in session.execute(
            select(Genome.sample_id, Genome.genome_id, Genome.pathogen_species_id)
            .join(GenomeCollectionMembership, GenomeCollectionMembership.genome_id == Genome.genome_id)
            .where(GenomeCollectionMembership.genome_collection_id == pangenome.genome_collection_id)
        ).all()
    }


@dataclass
class _SpeciesPlan:
    """What the species axis will write, decided in full before anything is."""

    #: `{group_key: pathogen_species_id}` for the keys that already have a row.
    existing_ids: dict[str, int] = field(default_factory=dict)
    to_create: list[tuple[str, str]] = field(default_factory=list)  # (key, label)
    parents_to_set: list[str] = field(default_factory=list)


def _plan_species(
    session: Session, pangenome: Pangenome, labels: dict[str, str], problems: list[str]
) -> _SpeciesPlan:
    """Check every group key against the taxon table, appending a sentence per problem; return what to write."""
    plan = _SpeciesPlan()
    catalogue_taxon = session.get(PathogenSpecies, pangenome.pathogen_species_id)
    malformed = sorted(key for key in labels if not _SPECIES_KEY.match(key))
    if malformed:
        problems.append(
            f"{len(malformed):,} group_key(s) cannot be a species key (letters, digits, `_` or `.`, at most 32 — "
            f"never a hyphen, which the API reads as a catalogue key): {malformed[:_EXAMPLES]}"
        )
    taxa = list(session.execute(select(PathogenSpecies)).scalars())
    by_key = {taxon.species_key: taxon for taxon in taxa}
    keys_by_name: dict[str, list[str]] = defaultdict(list)
    for taxon in taxa:
        keys_by_name[taxon.scientific_name].append(taxon.species_key)
    for key, label in sorted(labels.items()):
        row = by_key.get(key)
        if row is None:
            # ⛔ One organism, two rows: a label that is already ANOTHER key's scientific name means the file and
            # the database spell the same species differently, and every genome of it would be split across them.
            elsewhere = [other for other in keys_by_name.get(label, []) if other != key]
            if elsewhere:
                problems.append(
                    f"group {key!r} is labelled {label!r}, which is already the scientific name of {elsewhere} — "
                    f"name the group by that key"
                )
            else:
                plan.to_create.append((key, label))
            continue
        if row.pathogen_species_id == pangenome.pathogen_species_id:
            problems.append(f"group {key!r} is the catalogue's own taxon {catalogue_taxon.species_key!r}")
            continue
        if row.taxonomic_rank != SPECIES_AXIS:
            problems.append(f"group {key!r} names an existing {row.taxonomic_rank}, not a species")
            continue
        if row.scientific_name != label:
            problems.append(
                f"group {key!r} is labelled {label!r} but the existing species {key!r} is {row.scientific_name!r}"
            )
            continue
        if row.parent_pathogen_species_id not in (None, pangenome.pathogen_species_id):
            parent = session.get(PathogenSpecies, row.parent_pathogen_species_id)
            problems.append(
                f"species {key!r} already belongs to {parent.species_key!r}, not to the catalogue's taxon "
                f"{catalogue_taxon.species_key!r}"
            )
            continue
        plan.existing_ids[key] = row.pathogen_species_id
        if row.parent_pathogen_species_id is None:
            plan.parents_to_set.append(key)
    return plan


def load_genome_groups(session: Session, *, pangenome: Pangenome, axis: str, path: Path) -> GenomeGroupsReport:
    """Replace this catalogue's groups on `axis` with the file's, or refuse having written nothing. Caller commits."""
    if axis not in GROUP_AXES:
        raise GenomeGroupsRefused(f"axis {axis!r} is not one the page can label; known: {list(GROUP_AXES)}")
    rows = read_genome_groups(path)
    collection = _collection_genomes(session, pangenome)
    report = GenomeGroupsReport(
        catalogue_key=pangenome.catalogue_key, axis=axis, path=str(path), sha256=file_sha256(path),
        collection_genome_count=len(collection),
    )  # fmt: skip

    problems: list[str] = []
    in_file = {sample_id for sample_id, _, _ in rows}
    missing = sorted(set(collection) - in_file)
    stray = sorted(in_file - set(collection))
    if not collection:
        problems.append(f"the {pangenome.catalogue_key!r} catalogue's collection holds no genome")
    if missing:
        problems.append(
            f"{len(missing):,} of the collection's {len(collection):,} genomes are not in the file: "
            f"{missing[:_EXAMPLES]}"
        )
    if stray:
        problems.append(
            f"{len(stray):,} of the file's {len(in_file):,} genomes are not in the {pangenome.catalogue_key!r} "
            f"collection: {stray[:_EXAMPLES]}"
        )

    labels = {key: label for _, key, label in rows}
    members: dict[str, list[int]] = defaultdict(list)
    for sample_id, key, _ in rows:
        if sample_id in collection:
            members[key].append(collection[sample_id][0])

    plan = _plan_species(session, pangenome, labels, problems) if axis == SPECIES_AXIS else None
    if plan is not None:
        # ⛔ First-insert-wins is no longer silent: a genome loaded under ANOTHER species by another catalogue is
        # refused here, by name, rather than moved. The catalogue's own taxon (`klebsiella`) is what the genome
        # stage writes for a genus genome, so a genome still naming it is simply not yet pointed at its species.
        conflicting: list[tuple[str, int, str]] = []
        for sample_id, key, _ in rows:
            if sample_id not in collection:
                continue
            current = collection[sample_id][1]
            # ⚠ A key with no row yet (`to_create`) has no id, so ANY other species there is a conflict.
            if current != pangenome.pathogen_species_id and current != plan.existing_ids.get(key):
                conflicting.append((sample_id, current, key))
        if conflicting:
            names = dict(
                session.execute(select(PathogenSpecies.pathogen_species_id, PathogenSpecies.species_key)).all()
            )
            problems.append(
                f"{len(conflicting):,} genome(s) already name a different species than their group: "
                + ", ".join(
                    f"{sample_id} (already {names[current]!r}, group {key!r})"
                    for sample_id, current, key in sorted(conflicting)[:_EXAMPLES]
                )
            )
    if problems:
        raise GenomeGroupsRefused(
            f"{path} against the {pangenome.catalogue_key!r} catalogue, axis {axis!r} — nothing written:\n  "
            + "\n  ".join(problems)
        )

    # ── every check passed: write ─────────────────────────────────────────────────────────────
    ordered = sorted(members, key=lambda key: (-len(members[key]), key))
    report.rows_replaced = int(
        session.execute(
            delete(PangenomeGenomeGroup).where(
                PangenomeGenomeGroup.pangenome_id == pangenome.pangenome_id, PangenomeGenomeGroup.axis == axis
            )
        ).rowcount
        or 0
    )
    session.add_all(
        PangenomeGenomeGroup(
            pangenome_id=pangenome.pangenome_id,
            axis=axis,
            group_key=key,
            group_label=labels[key],
            genome_count=len(members[key]),
            member_genome_ids=sorted(members[key]),
            display_order=order,
        )
        for order, key in enumerate(ordered)
    )
    pangenome.group_axis = axis
    report.groups = [(key, labels[key], len(members[key])) for key in ordered]

    if plan is not None:
        _write_species(session, pangenome, plan, labels, members, report)
    session.flush()
    return report


def _write_species(
    session: Session,
    pangenome: Pangenome,
    plan: _SpeciesPlan,
    labels: dict[str, str],
    members: dict[str, list[int]],
    report: GenomeGroupsReport,
) -> None:
    """The species axis's two extra writes: a taxon row per group, and each genome pointed at its group's."""
    species_ids = dict(plan.existing_ids)
    for key, label in plan.to_create:
        # ⚠ No NCBI taxonomy id: none is invented (contract, 2026-12-10). Rank and parent are what is known.
        row = PathogenSpecies(
            species_key=key, scientific_name=label, ncbi_taxonomy_id=None, taxonomic_rank=SPECIES_AXIS,
            parent_pathogen_species_id=pangenome.pathogen_species_id,
        )  # fmt: skip
        session.add(row)
        session.flush()
        species_ids[key] = row.pathogen_species_id
        report.species_created.append(key)
    report.species_reused = sorted(plan.existing_ids)
    if plan.parents_to_set:
        session.execute(
            update(PathogenSpecies)
            .where(PathogenSpecies.species_key.in_(plan.parents_to_set))
            .values(parent_pathogen_species_id=pangenome.pathogen_species_id)
        )
        report.parents_set = sorted(plan.parents_to_set)
    for key, genome_ids in members.items():
        # ⚠ `any_` over an array, never `IN (…)`: a group at 71,435 genomes would pass Postgres' 65,535 binds.
        scope = literal(sorted(genome_ids), ARRAY(Integer))
        moved = session.execute(
            update(Genome)
            .where(Genome.genome_id == any_(scope), Genome.pathogen_species_id != species_ids[key])
            .values(pathogen_species_id=species_ids[key])
        ).rowcount
        report.genomes_repointed += int(moved or 0)
        report.genomes_already_there += len(genome_ids) - int(moved or 0)
