"""`--stage landing`: re-pick every catalogue's landing locus on a database that is already built.

⭐ **Why a stage, and not a rebuild.** The landing is chosen at the end of `--stage pangenome`
(`ingest_locus_catalogue`), so a change to the rule reaches a catalogue only when it is loaded again — an hour
on Codon for kp-71k, and a database whose every other row would come out the same. This stage applies the SAME
function, `derive_locus_ranking.landing_index`, to the rows the pangenome stage stored: `bakta_gene_symbol`
(written from the same column `landing_index` read), `member_genome_count`, and `interest_score`, whose
`ranking` is the ingest's own (double precision, so it reads back exactly; ties in catalogue order).

⛔ **It proves it ranks as the ingest did before it writes anything.** The four example chips are the
ranking's first four, stored at ingest; a catalogue whose re-derived first four differ from its stored
`example_locus_ids` is refused, and nothing in the database is changed — a ranking that cannot reproduce the
chips cannot be trusted to pick the landing either.

Like `genome-names`, it belongs to no catalogue: it re-picks every pangenome in the database, and touches
`pangenome.landing_locus_id` and nothing else.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from sqlalchemy import select, update
from sqlalchemy.orm import Session

from bacatlas_backend.ingest.derive_locus_ranking import LANDING_SYMBOL, landing_index, ranking
from bacatlas_backend.models.locus import Locus
from bacatlas_backend.models.pangenome import Pangenome


class LandingRepickRefused(Exception):
    """A catalogue's stored rows do not reproduce its stored example chips; nothing was written."""


@dataclass(frozen=True)
class LandingPick:
    """One catalogue's landing, before and after."""

    catalogue_key: str
    loci: int
    genome_count: int
    before_label: str | None
    before_symbol: str | None
    before_genomes: int | None
    after_label: str
    after_symbol: str | None
    after_genomes: int
    landing_symbol_loci: int  # loci whose modal symbol is LANDING_SYMBOL; 0 means the ranking's first was taken

    @property
    def changed(self) -> bool:
        """Whether the re-pick moved the landing."""
        return self.before_label != self.after_label


@dataclass
class LandingRepickReport:
    """Every catalogue's pick, in pangenome order."""

    picks: list[LandingPick] = field(default_factory=list)

    def render(self) -> str:
        """One line per catalogue: the landing before, and after."""
        lines = [f"landing: every catalogue re-picked on {LANDING_SYMBOL} (the most-held locus of that symbol)"]
        for pick in self.picks:
            before = (
                f"{pick.before_label} ({pick.before_symbol or '-'}, {pick.before_genomes:,} genomes)"
                if pick.before_label is not None
                else "none"
            )
            after = (
                f"{pick.after_label} ({pick.after_symbol or '-'}, "
                f"{pick.after_genomes:,} of {pick.genome_count:,} genomes)"
            )
            how = (
                f"{pick.landing_symbol_loci} {LANDING_SYMBOL} loci"
                if pick.landing_symbol_loci
                else f"no {LANDING_SYMBOL} locus: the ranking's first"
            )
            verb = "->" if pick.changed else "== (unchanged)"
            lines.append(f"  {pick.catalogue_key:16} {before} {verb} {after}  [{how}; {pick.loci:,} loci]")
        return "\n".join(lines)


def repick_landing_loci(session: Session) -> LandingRepickReport:
    """Re-pick every pangenome's `landing_locus_id`; refuse, writing nothing, if any ranking fails its check."""
    report = LandingRepickReport()
    updates: list[tuple[int, int]] = []
    pangenomes = session.execute(select(Pangenome).order_by(Pangenome.pangenome_id)).scalars().all()
    for pangenome in pangenomes:
        rows = session.execute(
            select(
                Locus.locus_id,
                Locus.node_label,
                Locus.bakta_gene_symbol,
                Locus.member_genome_count,
                Locus.interest_score,
            )
            .where(Locus.pangenome_id == pangenome.pangenome_id)
            .order_by(Locus.catalogue_ordinal)
        ).all()
        if not rows:
            raise LandingRepickRefused(f"{pangenome.catalogue_key}: no loci")
        unscored = sum(1 for row in rows if row.interest_score is None)
        if unscored:
            raise LandingRepickRefused(f"{pangenome.catalogue_key}: {unscored:,} loci carry no interest_score")
        order = ranking([float(row.interest_score) for row in rows])
        chips = [rows[index].locus_id for index in order[: len(pangenome.example_locus_ids or [])]]
        if chips != list(pangenome.example_locus_ids or []):
            raise LandingRepickRefused(
                f"{pangenome.catalogue_key}: the stored rows rank its example chips as {chips}, but the ingest "
                f"stored {list(pangenome.example_locus_ids or [])} — this ranking is not the ingest's"
            )
        symbols = [row.bakta_gene_symbol for row in rows]
        counts = [int(row.member_genome_count) for row in rows]
        landing = landing_index(order, symbols, counts)
        by_id = {row.locus_id: row for row in rows}
        before = by_id.get(pangenome.landing_locus_id)
        after = rows[landing]
        wanted = LANDING_SYMBOL.lower()
        report.picks.append(
            LandingPick(
                catalogue_key=pangenome.catalogue_key,
                loci=len(rows),
                genome_count=int(pangenome.genome_count),
                before_label=before.node_label if before else None,
                before_symbol=before.bakta_gene_symbol if before else None,
                before_genomes=int(before.member_genome_count) if before else None,
                after_label=after.node_label,
                after_symbol=after.bakta_gene_symbol,
                after_genomes=int(after.member_genome_count),
                landing_symbol_loci=sum(1 for symbol in symbols if symbol and str(symbol).lower() == wanted),
            )
        )
        updates.append((pangenome.pangenome_id, after.locus_id))
    # ⭐ Written only once every catalogue has passed its check: a refusal above leaves the database as it was.
    for pangenome_id, locus_id in updates:
        session.execute(
            update(Pangenome).where(Pangenome.pangenome_id == pangenome_id).values(landing_locus_id=locus_id)
        )
    session.flush()
    return report
