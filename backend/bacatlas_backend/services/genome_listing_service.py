"""The genomes a species' anchor control can offer — `meta.genomes` + `anchorSearch` + `GENOME_N`.

⭐ **An 80,000-element resident array becomes a query.** The published page shipped every accession
in `meta.genomes`, filtered it in the browser, and counted each genome's loci on first opening of the
box by walking its whole membership index. Here the filter is one statement and the counts are READ,
from `pangenome_genome_locus_count`, which ingest wrote — never aggregated per request, because the
aggregate is over ~412 M membership rows at the design target and this runs on every keystroke.

⛔ **On the ACCESSION, the query means what `anchorSearch` meant** (`app.js::anchorSearch`): the query is
trimmed and upper-cased, a genome matches when its upper-cased accession CONTAINS it as a literal substring,
and an empty query matches every genome. ⭐ Since 2026-12-02 a genome ALSO matches by a name (below), which
`anchorSearch` never did — so the served list is a superset of the page's. Two details carry the accession
half exactly:

* **`strpos`, not `LIKE`.** `%` and `_` are wildcards to `LIKE` and plain characters to `indexOf`, so
  a `LIKE` needs escaping to mean the same thing (`locus_search_service` does it); `strpos` is a
  literal substring test with nothing to escape.
* **The query is upper-cased in Python, not in SQL.** Python's `str.upper` and JavaScript's
  `toUpperCase` both apply the full Unicode case mapping (`ß` → `SS`); a server-side `upper()` under a
  libc collation maps character by character and would not. Accessions are ASCII, where Postgres'
  `upper()` agrees with both — so that side stays in SQL.

⚠ **Ordered by `collection_genome_ordinal`**, the order `meta.genomes` published and the dropdown
listed. It is stored, never re-derived by sorting accessions. ⭐ **A query ranks its matches first**
(David, 2026-12-02: the anchor box is typed into, not scrolled): the genome whose ID IS the query,
then those whose ID STARTS with it, then the rest — each tier in ordinal order. Without it,
`SAMN0731272` put `SAMN07312724` wherever its ordinal fell among every ID containing those digits.

⭐ **`GCA_` and `GCF_` name ONE assembly** (NCBI: the GenBank and RefSeq copies share the number), so
a query starting with either matches both — a reader citing `GCA_000016305.1` finds the RefSeq genome
the catalogue holds as `GCF_000016305.1_ASM1630v1_genomic`.

⭐ **A genome is found by its NAMES too** (David, 2026-12-02: lab members know MGH78578 and KPNIH1, not their
accessions). `genome_name` holds each genome's BioSample strain and isolate names; the query, folded by
`fold_genome_name`, matches a name's folded key as a substring, and an exact or leading match ranks with an exact or
leading ID. The names ride on every row, so the box can show which name matched.

⭐ **Genomes now carry a SOURCE GROUP, and it is DERIVED, not stored** — see `GenomeSourceGroup`.
The anchor control offers two lists because the cohort has two populations with different
properties: ~4,000 complete long-read NCBI genomes (short enough to browse) and ~75,000
AllTheBacteria short-read assemblies (which need a type-to-narrow search). Deriving the group from
`sample_id_kind` + `is_complete_assembly` rather than adding a column means no migration and no
re-ingest: both columns are already populated by `build_genome_set`.
"""

from __future__ import annotations

import enum
import re
from dataclasses import dataclass, field

from sqlalchemy import case, func, literal, or_, over, select
from sqlalchemy.dialects.postgresql import aggregate_order_by
from sqlalchemy.orm import Session

from bacatlas_backend.models.enumerations import SampleIdentifierKind
from bacatlas_backend.models.genome import Genome
from bacatlas_backend.models.genome_collection import GenomeCollectionMembership
from bacatlas_backend.models.genome_name import GenomeName, fold_genome_name
from bacatlas_backend.models.pangenome import Pangenome
from bacatlas_backend.models.pangenome_genome_locus_count import PangenomeGenomeLocusCount


class GenomeSourceGroup(enum.Enum):
    """Which population a genome belongs to — **derived at query time, never a column.**

    ⛔ **Two axes, not one, and collapsing them loses a real distinction.** `sample_id_kind` says
    how the genome is keyed, which is also what it came from: a BioSample-keyed assembly is an
    AllTheBacteria one (`NEXT_anchor_to_genome.md`: all 281 probe manifest rows read `source = atb`
    and `ncbi_accession` is blank on every one), while an assembly stem (`GCF_…`/`GCA_…`) is from
    NCBI. `is_complete_assembly` then says whether an NCBI genome is closed. A `GCA_` draft
    long-read assembly is NCBI-keyed and NOT complete — `metadata_v2` holds 5,519 LRA rows against
    **4,017** `is_complete` — so it belongs in neither of the two lists the reader was promised, and
    `NCBI_DRAFT` exists so that it is *shown in a third group* rather than silently disappearing
    from a control that claims to list every genome.

    ⚠ `is_complete_assembly` is NULLABLE and NULL means *not applicable / not recorded*, never
    false. On the 280-genome probe cohort it is NULL on every row, so every probe genome is
    `ATB` — which is correct, and is why the NCBI group renders as a stated absence rather than as
    an empty box.
    """

    #: NCBI-keyed and `is_complete_assembly` — the "complete long-read genomes" list.
    NCBI_COMPLETE = "ncbi_complete"
    #: NCBI-keyed and not complete. ⚠ Not promised to the reader, but never hidden.
    NCBI_DRAFT = "ncbi_draft"
    #: BioSample-keyed: an AllTheBacteria short-read assembly.
    ATB = "atb"


#: ⛔ The derivation, as ONE SQL expression, so the group a row reports and the group it is counted
#: in cannot diverge — a Python-side second copy is exactly how a filter and its tally disagree.
SOURCE_GROUP_EXPRESSION = case(
    (Genome.sample_id_kind == SampleIdentifierKind.BIOSAMPLE, GenomeSourceGroup.ATB.value),
    (Genome.is_complete_assembly.is_(True), GenomeSourceGroup.NCBI_COMPLETE.value),
    else_=GenomeSourceGroup.NCBI_DRAFT.value,
)

#: What a request gets without asking. The page listed all 100; the design target is 80,000.
DEFAULT_GENOME_LIMIT = 100

#: The clamp. ⚠ A LIMIT, not a page: `truncated` says when there is more, and the reader narrows the
#: query rather than scrolling 80,000 accessions.
MAXIMUM_GENOME_LIMIT = 1000


@dataclass
class ListedGenome:
    """One genome the anchor control can offer, with both of its locus counts."""

    sample_id: str
    collection_genome_ordinal: int
    #: Distinct loci where the genome has ≥ 1 gene.
    locus_count: int
    #: Distinct loci where it sits in some arrangement — the published dropdown's "N loci".
    arrangement_locus_count: int
    #: Which of the anchor control's lists this genome belongs in. Derived — see `GenomeSourceGroup`.
    source_group: GenomeSourceGroup
    #: ⭐ The names a lab calls it by (`genome_name`: its BioSample's strain, isolate, …), in load order; empty
    #: where its BioSample names none. Shown beside the ID, and matched by the query as well as the ID.
    names: tuple[str, ...] = ()


@dataclass
class GenomeListing:
    """The matching genomes, and enough counts that a short list is never mistaken for a whole one."""

    query: str
    genome_count: int
    #: ⛔ Matches BEFORE the limit. Without it a list cut at 100 reads as "100 genomes match".
    matched_genome_count: int
    genomes: list[ListedGenome] = field(default_factory=list)
    #: ⭐ **How many genomes this CATALOGUE holds in each source group, ignoring `q` and the
    #: limit.** ⛔ Independent of the query on purpose: the control has to distinguish *"no complete
    #: NCBI genome matches what you typed"* from *"this catalogue contains no complete NCBI genomes
    #: at all"*, and a count that moved with `q` could say only the first. The second is the true
    #: answer on every catalogue loaded today, and a reader told the first would keep typing.
    group_counts: dict[GenomeSourceGroup, int] = field(default_factory=dict)
    #: Which group was asked for, or `None` for all of them.
    source_group: GenomeSourceGroup | None = None

    @property
    def truncated(self) -> bool:
        """More genomes matched than the limit let through."""
        return self.matched_genome_count > len(self.genomes)


def clamp_genome_limit(requested: int | None) -> int:
    """`limit` as asked, held to [1, `MAXIMUM_GENOME_LIMIT`]; absent means the default."""
    if requested is None:
        return DEFAULT_GENOME_LIMIT
    return max(1, min(MAXIMUM_GENOME_LIMIT, requested))


def count_genome_source_groups(
    session: Session, pangenome: Pangenome
) -> dict[GenomeSourceGroup, int]:
    """How many genomes of this catalogue sit in each source group — **one grouped statement.**

    ⛔ **This is CATALOGUE metadata and belongs on the shell, not on the picker's keystroke.** The
    picker is budgeted at one statement plus the species resolution and is asserted to contain no
    `GROUP BY` at all (`test_route_cost.py`), because at the design target it fires on every
    keypress. The shell is the one route permitted to aggregate over the catalogue, it is fetched
    once, and its answer is cacheable — so the counts ride there.

    ⚠ **Independent of any query, deliberately.** The control has to distinguish *"nothing matches
    what you typed"* from *"this catalogue holds none of these at all"*. Only the second is true of
    the complete-genome list on every catalogue loaded today, and a reader told the first would keep
    typing. A count that moved with `q` could not say it.

    ⭐ Groups with zero members are PRESENT with a zero, not absent: an absent key cannot be told
    from one the server forgot to compute.

    ⛔⛔ **It counts over the SAME population `list_genomes` can serve, and the join on
    `pangenome_genome_locus_count` is what makes that true.** Counting collection membership instead
    is the obvious version and it is wrong: the listing joins that table for its two per-genome
    counts, so a collection member without a count row is INVISIBLE to the list while still being
    counted by a membership-only census. The control would then say *"1 complete genome"* over a
    list that could never show it, and the reader would keep looking for it. In a published
    catalogue the publish gate forbids that state
    (`test_the_publish_gate_REFUSES_a_collection_genome_with_no_count_row`), so the two scopes agree
    there anyway — but agreeing *by construction* costs one join, and agreeing *by invariant* costs
    a bug the first time the invariant is relaxed. Caught by
    `test_the_row_and_the_FILTER_cannot_disagree`, which built exactly that state.
    """
    rows = session.execute(
        select(SOURCE_GROUP_EXPRESSION.label("source_group"), func.count())
        .select_from(PangenomeGenomeLocusCount)
        .join(Genome, Genome.genome_id == PangenomeGenomeLocusCount.genome_id)
        .join(
            GenomeCollectionMembership,
            (GenomeCollectionMembership.genome_id == PangenomeGenomeLocusCount.genome_id)
            & (GenomeCollectionMembership.genome_collection_id == pangenome.genome_collection_id),
        )
        .where(PangenomeGenomeLocusCount.pangenome_id == pangenome.pangenome_id)
        .group_by(SOURCE_GROUP_EXPRESSION)
    ).all()
    counts = {group: 0 for group in GenomeSourceGroup}
    for value, count in rows:
        counts[GenomeSourceGroup(value)] = count
    return counts


_ASSEMBLY_PREFIX = re.compile(r"^GC[AF]_")


def query_needles(query: str) -> tuple[str, ...]:
    """The upper-cased strings a genome's ID is matched against — one, or both NCBI prefixes.

    ⭐ `GCA_` and `GCF_` are the GenBank and RefSeq copies of one assembly, so a query naming either
    asks for both. Anything else is matched as typed (upper-cased, see the module docstring).
    """
    folded = query.strip().upper()
    if not folded:
        return ()
    if _ASSEMBLY_PREFIX.match(folded):
        rest = folded[3:]
        return (f"GCA{rest}", f"GCF{rest}")
    return (folded,)


def list_genomes(
    session: Session,
    pangenome: Pangenome,
    *,
    query: str,
    limit: int,
    source_group: GenomeSourceGroup | None = None,
    group_counts: dict[GenomeSourceGroup, int] | None = None,
) -> GenomeListing:
    """Every genome of the pangenome's collection whose accession or NAME contains `query` — ONE statement.

    ⭐ `count(*) OVER ()` is evaluated before `LIMIT`, so the number of matches rides on every row the
    limit keeps and the statement count does not grow with the limit, the collection or the query.
    Zero rows back means zero matched.

    ⭐ `source_group` narrows to one of the anchor control's lists. It is a `WHERE` on the same
    expression the `source_group` column reports, so a row's reported group and the filter that
    admitted it cannot disagree — a Python-side second copy of the rule is exactly how a filter and
    its tally drift apart.

    ⚠ `group_counts` is passed IN rather than computed here, because computing it needs a `GROUP BY`
    this route is asserted not to contain. `count_genome_source_groups` is the shell's job.

    ⚠ **Shaped for the planner, measured on kp-71k** (71,435 genomes, 52,334 names; 2026-12-02): the name tests are
    uncorrelated `IN` subqueries (one hashed scan each), and the names array is computed OUTSIDE the limit. With both
    inside, the plan was costed in the millions, Postgres JIT-compiled it, and a keystroke took 0.35–2 s for a query
    that runs in 0.05–0.27 s; shaped like this, 0.17–0.31 s with no JIT, as the accession-only search was.
    """
    trimmed = (query or "").strip()
    matched = over(func.count())
    rank = literal(2)
    inner = (
        select(
            Genome.genome_id,
            Genome.sample_id,
            GenomeCollectionMembership.collection_genome_ordinal,
            PangenomeGenomeLocusCount.locus_count,
            PangenomeGenomeLocusCount.arrangement_locus_count,
            matched.label("matched"),
            SOURCE_GROUP_EXPRESSION.label("source_group"),
        )
        .join(Genome, Genome.genome_id == PangenomeGenomeLocusCount.genome_id)
        .join(
            GenomeCollectionMembership,
            (GenomeCollectionMembership.genome_id == PangenomeGenomeLocusCount.genome_id)
            & (GenomeCollectionMembership.genome_collection_id == pangenome.genome_collection_id),
        )
        .where(PangenomeGenomeLocusCount.pangenome_id == pangenome.pangenome_id)
    )
    needles = query_needles(trimmed)
    if needles:
        # ⛔ Literal substring, case-folded as `anchorSearch` folds it — see the module docstring.
        folded_id = func.upper(Genome.sample_id)
        id_matches = [func.strpos(folded_id, needle) > 0 for needle in needles]
        id_is = [folded_id == needle for needle in needles]
        id_starts = [func.strpos(folded_id, needle) == 1 for needle in needles]
        # ⭐ A NAME matches on its folded key (`fold_genome_name`, the ingest's own fold): "MGH78578", "mgh 78578" and
        # "MGH-78578" all find "ATCC 700721; MGH 78578". ⛔ A query that folds to nothing (`%`, `_`) searches no
        # name — every key contains the empty string.
        name_key = fold_genome_name(trimmed)
        if name_key:

            def named(condition):
                # ⚠ `genome_id IN (uncorrelated subquery)`, which Postgres runs ONCE as a hashed subplan — not a
                # correlated EXISTS per genome (measured on kp-71k, 2026-12-02: see `list_genomes`' docstring).
                return Genome.genome_id.in_(select(GenomeName.genome_id).where(condition))

            id_matches.append(named(func.strpos(GenomeName.name_key, name_key) > 0))
            id_is.append(named(GenomeName.name_key == name_key))
            id_starts.append(named(func.strpos(GenomeName.name_key, name_key) == 1))
        inner = inner.where(or_(*id_matches))
        # ⭐ The genome whose ID or name IS the query first, then those that START with it, then the rest.
        rank = case((or_(*id_is), 0), (or_(*id_starts), 1), else_=2)
    if source_group is not None:
        inner = inner.where(SOURCE_GROUP_EXPRESSION == source_group.value)
    top = (
        inner.add_columns(rank.label("rank"))
        .order_by(rank, GenomeCollectionMembership.collection_genome_ordinal)
        .limit(limit)
        .subquery("top")
    )
    # ⭐ The names of the rows the limit KEPT — a correlated ARRAY over at most `limit` rows, outside the limit. Inside
    # it, the planner costed the subquery for every one of 71,435 genomes, crossed `jit_above_cost` and spent ~0.8 s
    # compiling a 0.27 s query (kp-71k, 2026-12-02). One statement either way, no GROUP BY (`test_route_cost`).
    names = (
        select(func.array_agg(aggregate_order_by(GenomeName.name, GenomeName.genome_name_id)))
        .where(GenomeName.genome_id == top.c.genome_id)
        .scalar_subquery()
    )
    statement = select(
        top.c.sample_id,
        top.c.collection_genome_ordinal,
        top.c.locus_count,
        top.c.arrangement_locus_count,
        top.c.matched,
        top.c.source_group,
        names.label("names"),
    ).order_by(top.c.rank, top.c.collection_genome_ordinal)  # ⚠ SQL gives a subquery's rows NO order: keep this

    rows = session.execute(statement).all()
    return GenomeListing(
        query=trimmed,
        genome_count=pangenome.genome_count,
        matched_genome_count=rows[0][4] if rows else 0,
        source_group=source_group,
        group_counts=group_counts or {},
        genomes=[
            ListedGenome(
                sample_id=sample_id,
                collection_genome_ordinal=ordinal,
                locus_count=locus_count,
                arrangement_locus_count=arrangement_locus_count,
                source_group=GenomeSourceGroup(group_value),
                names=tuple(names or ()),
            )
            for sample_id, ordinal, locus_count, arrangement_locus_count, _, group_value, names in rows
        ],
    )
