"""`--stage genome-names` — load the names a lab calls each genome by, so the anchor box finds a genome by them.

⭐ The input is one TSV per catalogue that nuna writes (`nuna.tl.locus_browser.fetch_genome_strain_names`, from each
genome's BioSample, with nuna's curated synonyms already merged in as `field = curated`). Columns, by NAME (others are
ignored):

    sample_id   the genome as the catalogue keys it: a BioSample (`SAMN07312724`) or an NCBI assembly — either the
                file stem the database holds (`GCF_000016305.1_ASM1630v1_genomic`) or its bare accession
    field       where the name came from: `strain`, `isolate`, … or `curated`
    name        the name, as the source wrote it

⭐ **Model-independent and whole-table.** Names belong to genomes, not to any catalogue or run, so the stage names
neither, and it REPLACES the table with exactly what the files say — run it again with the same files and nothing
changes. Give it every file in one run: a second run with only one file removes the other file's names.

⛔ **Refused, with every problem named, rather than loaded in part:** a missing column, a blank `sample_id`, `field` or
`name`, or more than `MAXIMUM_UNRESOLVED_SHARE` of the files' genomes absent from the database — the files are built
from the served rosters, so a large miss means the wrong file or the wrong database, not a few retired genomes. The
genomes that do not resolve are counted and named in the report either way.
"""

from __future__ import annotations

import csv
import hashlib
import re
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

from sqlalchemy import delete, select
from sqlalchemy.orm import Session

from bacatlas_backend.ingest.staging_table_loader import copy_rows
from bacatlas_backend.models.genome import Genome
from bacatlas_backend.models.genome_name import GenomeName, fold_genome_name

REQUIRED_COLUMNS = ("sample_id", "field", "name")
#: ⛔ The share of the files' genomes that may be missing from the database before the load is refused.
MAXIMUM_UNRESOLVED_SHARE = 0.01
_ASSEMBLY_ACCESSION = re.compile(r"^(GC[AF]_\d+\.\d+)")


class GenomeNamesRefused(ValueError):
    """The files cannot be loaded as they stand; the message names every problem."""


@dataclass
class GenomeNamesReport:
    """What the load did, in counts that can be reconciled against the files."""

    files: list[tuple[str, str, int]] = field(default_factory=list)  # (path, sha256, rows)
    rows_read: int = 0
    genomes_in_files: int = 0
    genomes_resolved: int = 0
    unresolved: list[str] = field(default_factory=list)
    names_written: int = 0
    genomes_named: int = 0
    names_by_field: Counter = field(default_factory=Counter)
    folded_to_nothing: int = 0
    duplicates_merged: int = 0
    rows_replaced: int = 0

    def render(self) -> str:
        """The report as the launcher logs it."""
        lines = ["genome-names:"]
        for path, sha256, rows in self.files:
            lines.append(f"  {path}  sha256 {sha256[:16]}…  {rows:,} rows")
        lines.append(
            f"  {self.rows_read:,} rows · {self.genomes_in_files:,} genomes in the files · "
            f"{self.genomes_resolved:,} in the database · {len(self.unresolved):,} not"
            + (f" (e.g. {', '.join(self.unresolved[:5])})" if self.unresolved else "")
        )
        lines.append(
            f"  {self.names_written:,} names on {self.genomes_named:,} genomes · replaced {self.rows_replaced:,} · "
            f"{self.duplicates_merged:,} duplicates merged · {self.folded_to_nothing:,} with no letter or digit dropped"
        )
        by_field = self.names_by_field.most_common()
        lines.append("  by field: " + ", ".join(f"{name} {count:,}" for name, count in by_field))
        return "\n".join(lines)


def file_sha256(path: Path) -> str:
    """The file's sha256, reported beside it so the load names exactly what it read."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_genome_name_rows(paths: list[Path], report: GenomeNamesReport) -> list[tuple[str, str, str]]:
    """Every `(sample_id, field, name)` row of every file, refusing the lot if any file or row is malformed."""
    problems: list[str] = []
    rows: list[tuple[str, str, str]] = []
    for path in paths:
        if not path.is_file():
            problems.append(f"{path}: not a file")
            continue
        count = 0
        with open(path, newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            missing = [column for column in REQUIRED_COLUMNS if column not in (reader.fieldnames or [])]
            if missing:
                problems.append(f"{path}: no column(s) {missing} (has {reader.fieldnames})")
                continue
            for line_number, row in enumerate(reader, start=2):
                values = tuple((row.get(column) or "").strip() for column in REQUIRED_COLUMNS)
                blank = [column for column, value in zip(REQUIRED_COLUMNS, values, strict=True) if not value]
                if blank:
                    problems.append(f"{path}:{line_number}: blank {blank}")
                    if len(problems) > 20:
                        break
                    continue
                rows.append(values)  # type: ignore[arg-type]
                count += 1
        report.files.append((str(path), file_sha256(path), count))
    if problems:
        raise GenomeNamesRefused(f"{len(problems)} problem(s), nothing loaded:\n  " + "\n  ".join(problems[:20]))
    report.rows_read = len(rows)
    return rows


def resolve_genomes(session: Session, keys: set[str]) -> dict[str, int]:
    """`{key: genome_id}` for every key the database holds — by `sample_id`, else by an assembly's bare accession.

    ⚠ An NCBI genome is stored either as its bare accession (`GCA_022675435.2`) or as its file stem
    (`GCF_000016305.1_ASM1630v1_genomic`); `bare_accession` holds the accession for both, so a file may use either.
    """
    by_sample = dict(session.execute(select(Genome.sample_id, Genome.genome_id)).all())
    by_accession: dict[str, list[int]] = {}
    for accession, genome_id in session.execute(
        select(Genome.bare_accession, Genome.genome_id).where(Genome.bare_accession.is_not(None))
    ).all():
        by_accession.setdefault(accession, []).append(genome_id)
    resolved: dict[str, int] = {}
    for key in keys:
        if key in by_sample:
            resolved[key] = by_sample[key]
            continue
        match = _ASSEMBLY_ACCESSION.match(key)
        candidates = by_accession.get(match.group(1), []) if match else []
        if len(candidates) == 1:
            resolved[key] = candidates[0]
    return resolved


def load_genome_names(session: Session, paths: list[Path]) -> GenomeNamesReport:
    """Replace `genome_name` with the names in `paths`. The caller commits."""
    report = GenomeNamesReport()
    rows = read_genome_name_rows(paths, report)
    keys = {sample_id for sample_id, _, _ in rows}
    report.genomes_in_files = len(keys)
    resolved = resolve_genomes(session, keys)
    report.genomes_resolved = len(resolved)
    report.unresolved = sorted(keys - set(resolved))
    if keys and len(report.unresolved) > MAXIMUM_UNRESOLVED_SHARE * len(keys):
        raise GenomeNamesRefused(
            f"{len(report.unresolved):,} of {len(keys):,} genomes in the files are not in this database (more than "
            f"{MAXIMUM_UNRESOLVED_SHARE:.0%}) — the wrong file or the wrong database? e.g. {report.unresolved[:5]}"
        )

    # ⭐ One row per (genome, folded name): the first spelling in file order wins, so the producer's field order
    # (strain before isolate) decides which spelling is shown when two fields say the same thing.
    seen: set[tuple[int, str]] = set()
    kept: list[tuple[int, str, str, str]] = []
    for sample_id, source_field, name in rows:
        genome_id = resolved.get(sample_id)
        if genome_id is None:
            continue
        key = fold_genome_name(name)
        if not key:
            report.folded_to_nothing += 1
            continue
        if (genome_id, key) in seen:
            report.duplicates_merged += 1
            continue
        seen.add((genome_id, key))
        kept.append((genome_id, name, key, source_field))
        report.names_by_field[source_field] += 1

    report.rows_replaced = session.execute(delete(GenomeName)).rowcount or 0
    report.names_written = copy_rows(
        session, GenomeName.__table__, ("genome_id", "name", "name_key", "field"), kept
    )
    if report.names_written != len(kept):
        raise GenomeNamesRefused(f"wrote {report.names_written:,} names of {len(kept):,}")
    report.genomes_named = len({genome_id for genome_id, _, _, _ in kept})
    session.flush()
    return report
