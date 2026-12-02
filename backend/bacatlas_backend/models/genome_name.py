"""The names a lab calls a genome by — its BioSample's strain and isolate — so the anchor box finds it by them.

⭐ David, 2026-12-02: *"MGH78578 = GCF_000016305.1 and KPNIH1 = SAMN07312724 are two 'isolate' strains that are
commonly used in the lab. But the lab members only know them by the canonical names."* The names come from each
genome's BioSample record (`strain`, `isolate`, …), fetched by nuna and loaded by `--stage genome-names`; a curated
synonym file may add more. They are a SEARCH aid: nothing in the model, the catalogue or any count reads them.

⛔ **One fold, defined here, used on both sides.** `name_key` is `fold_genome_name(name)`, written at ingest, and the
listing folds the reader's query with the same function — so "MGH78578", "mgh 78578" and "MGH-78578" all meet
"ATCC 700721; MGH 78578" at `mgh78578`. Folding in SQL instead would put a second copy of the rule where the two could
drift (the same reason `genome_listing_service` upper-cases its query in Python).
"""

from __future__ import annotations

import re

from sqlalchemy import BigInteger, CheckConstraint, ForeignKey, Integer, String, Text, UniqueConstraint
from sqlalchemy.orm import Mapped, mapped_column

from bacatlas_backend.database import Base

_NOT_LETTER_OR_DIGIT = re.compile(r"[^a-z0-9]+")


def fold_genome_name(value: str) -> str:
    """Lower-case, then drop everything but ASCII letters and digits: `"ATCC 700721; MGH 78578"` → `atcc700721mgh78578`.

    ⚠ The empty string is a legitimate RESULT (`"%"`, `"—"`) and means "nothing to match on" — the loader refuses to
    store it and the listing does not search names with it, because every key contains the empty string.
    """
    return _NOT_LETTER_OR_DIGIT.sub("", value.lower())


class GenomeName(Base):
    """One name of one genome, as its source wrote it, and the folded key it is searched by."""

    __tablename__ = "genome_name"
    __table_args__ = (
        # ⭐ One row per name per genome: a BioSample whose strain and isolate say the same thing is one name. The
        # index it builds also serves every lookup by genome (it leads with `genome_id`).
        UniqueConstraint("genome_id", "name_key"),
        # ⛔ The key is the fold of the name and nothing else, and never empty — an empty key would match every query.
        CheckConstraint("name_key ~ '^[a-z0-9]+$'", name="name_key_is_folded"),
        CheckConstraint("length(btrim(name)) > 0", name="name_not_blank"),
        CheckConstraint("length(field) > 0", name="field_not_blank"),
    )

    genome_name_id: Mapped[int] = mapped_column(BigInteger, primary_key=True, autoincrement=True)
    genome_id: Mapped[int] = mapped_column(
        Integer, ForeignKey("genome.genome_id", ondelete="CASCADE"), nullable=False
    )
    #: The name as its source wrote it, trimmed — what the anchor box shows beside the genome's ID.
    name: Mapped[str] = mapped_column(Text, nullable=False)
    #: `fold_genome_name(name)`, written at ingest — what a query is matched against.
    name_key: Mapped[str] = mapped_column(Text, nullable=False)
    #: Where the name came from: the BioSample attribute (`strain`, `isolate`, …) or `curated`.
    field: Mapped[str] = mapped_column(String(64), nullable=False)
