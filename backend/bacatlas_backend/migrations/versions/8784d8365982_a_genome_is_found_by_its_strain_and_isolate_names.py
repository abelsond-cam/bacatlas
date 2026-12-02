"""a genome is found by its strain and isolate names, not only by its accession

⭐ David, 2026-12-02: lab members know MGH78578 and KPNIH1 by those names, not as GCF_000016305.1 and SAMN07312724.
`genome_name` holds each genome's BioSample names (strain, isolate, …), loaded by `--stage genome-names` from a file
nuna fetches, and the anchor box's listing matches a query against their folded keys.

Hand adjustments to what autogenerate wrote: none beyond the comments — the table is new, its CHECKs are written in
the model (autogenerate sees CHECKs only on a new table), and there is no enum, so `downgrade` drops one table and
leaves nothing behind. No backfill: the names come only from the ingest stage.

Revision ID: 8784d8365982
Revises: 9601b9c2d400
Create Date: 2026-12-02 15:00:00.000000
"""

from __future__ import annotations

from alembic import op
import sqlalchemy as sa


revision: str = '8784d8365982'
down_revision: str | None = '9601b9c2d400'
branch_labels = None
depends_on = None


def upgrade() -> None:
    op.create_table(
        'genome_name',
        sa.Column('genome_name_id', sa.BigInteger(), autoincrement=True, nullable=False),
        sa.Column('genome_id', sa.Integer(), nullable=False),
        sa.Column('name', sa.Text(), nullable=False),
        sa.Column('name_key', sa.Text(), nullable=False),
        sa.Column('field', sa.String(length=64), nullable=False),
        # ⛔ The key is the fold of the name and never empty: an empty key would match every query.
        sa.CheckConstraint("name_key ~ '^[a-z0-9]+$'", name=op.f('ck_genome_name__name_key_is_folded')),
        sa.CheckConstraint('length(btrim(name)) > 0', name=op.f('ck_genome_name__name_not_blank')),
        sa.CheckConstraint('length(field) > 0', name=op.f('ck_genome_name__field_not_blank')),
        sa.ForeignKeyConstraint(
            ['genome_id'], ['genome.genome_id'], name=op.f('fk_genome_name__genome_id__genome'), ondelete='CASCADE'
        ),
        sa.PrimaryKeyConstraint('genome_name_id', name=op.f('pk_genome_name')),
        sa.UniqueConstraint('genome_id', 'name_key', name=op.f('uq_genome_name__genome_id_name_key')),
    )


def downgrade() -> None:
    op.drop_table('genome_name')
