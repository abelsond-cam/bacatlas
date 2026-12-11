"""a genus catalogue anchors on its species: taxon ranks, a parent taxon, and genome groups

⭐ David, 2026-12-10. BacAtlas serves the Klebsiella GENUS catalogue (`klebsiella-5k`, 5,138 genomes of 14
species) beside `pa-9k`. Three facts the schema could not hold:

* a row of `pathogen_species` is a TAXON at a RANK (`taxonomic_rank`: family | genus | species | subspecies),
  and may name the taxon one rank up (`parent_pathogen_species_id`) — `kp` → `klebsiella`;
* a catalogue may ANCHOR on an axis (`pangenome.group_axis` — `species` for the genus, `sublineage` / `st` /
  `genus` later);
* that axis's groups, each with its members in `genome_id` space (`pangenome_genome_group`).

⛔ **Hand adjustments to what autogenerate wrote — two CHECKs on an EXISTING table**, which Alembic never
compares: `ck_pathogen_species__taxonomic_rank_is_known` and `ck_pathogen_species__parent_is_another_taxon`.
`test_migration_round_trip` asserts both exist after `upgrade head`. The new table's CHECKs come from the model
(autogenerate sees CHECKs only on a NEW table). The parent FK is named by hand in the model, because the
convention's name is 65 characters and Postgres keeps 63.

⚠ **No backfill.** Every existing row is a species, which the server default says; the genus row is created by
`ingest_pathogen_species` (the registry), the species of a genus catalogue and their parent by `--stage
genome-groups`. `downgrade` drops the table and the three columns — the CHECKs and the FK go with their columns —
and adds no enum, so nothing is left behind.

Revision ID: 72728f53b29b
Revises: 8784d8365982
Create Date: 2026-12-10 23:43:38.865212
"""

from __future__ import annotations

import sqlalchemy as sa
from alembic import op
from sqlalchemy.dialects import postgresql

revision: str = '72728f53b29b'
down_revision: str | None = '8784d8365982'
branch_labels = None
depends_on = None

#: `models/pathogen_species.TAXONOMIC_RANKS`, written out: a migration must not import a model module, whose
#: value may move after this revision is applied.
TAXONOMIC_RANKS = ("family", "genus", "species", "subspecies")


def upgrade() -> None:
    op.create_table(
        'pangenome_genome_group',
        sa.Column('pangenome_genome_group_id', sa.Integer(), autoincrement=True, nullable=False),
        sa.Column('pangenome_id', sa.BigInteger(), nullable=False),
        sa.Column('axis', sa.String(length=16), nullable=False),
        sa.Column('group_key', sa.String(length=64), nullable=False),
        sa.Column('group_label', sa.String(length=128), nullable=False),
        sa.Column('genome_count', sa.Integer(), nullable=False),
        sa.Column('member_genome_ids', postgresql.ARRAY(sa.Integer()), nullable=False),
        sa.Column('display_order', sa.SmallInteger(), nullable=False),
        sa.CheckConstraint(
            'display_order >= 0', name=op.f('ck_pangenome_genome_group__display_order_is_not_negative')
        ),
        sa.CheckConstraint(
            'genome_count = cardinality(member_genome_ids)',
            name=op.f('ck_pangenome_genome_group__genome_count_is_its_members'),
        ),
        sa.CheckConstraint('genome_count > 0', name=op.f('ck_pangenome_genome_group__group_is_not_empty')),
        sa.CheckConstraint(
            'length(axis) > 0 AND length(group_key) > 0',
            name=op.f('ck_pangenome_genome_group__axis_and_key_not_blank'),
        ),
        sa.CheckConstraint(
            'length(btrim(group_label)) > 0', name=op.f('ck_pangenome_genome_group__label_not_blank')
        ),
        sa.ForeignKeyConstraint(
            ['pangenome_id'], ['pangenome.pangenome_id'],
            name=op.f('fk_pangenome_genome_group__pangenome_id__pangenome'), ondelete='CASCADE',
        ),
        sa.PrimaryKeyConstraint('pangenome_genome_group_id', name=op.f('pk_pangenome_genome_group')),
        sa.UniqueConstraint(
            'pangenome_id', 'axis', 'display_order',
            name=op.f('uq_pangenome_genome_group__pangenome_id_axis_display_order'),
        ),
        sa.UniqueConstraint(
            'pangenome_id', 'axis', 'group_key', name=op.f('uq_pangenome_genome_group__pangenome_id_axis_group_key')
        ),
    )
    op.add_column('pangenome', sa.Column('group_axis', sa.String(length=16), nullable=True))
    op.add_column(
        'pathogen_species',
        sa.Column('taxonomic_rank', sa.String(length=16), server_default='species', nullable=False),
    )
    op.add_column('pathogen_species', sa.Column('parent_pathogen_species_id', sa.SmallInteger(), nullable=True))
    op.create_foreign_key(
        'fk_pathogen_species__parent__pathogen_species', 'pathogen_species', 'pathogen_species',
        ['parent_pathogen_species_id'], ['pathogen_species_id'],
    )
    # ⛔ The hand adjustment — see the module docstring.
    op.create_check_constraint(
        op.f('ck_pathogen_species__taxonomic_rank_is_known'),
        'pathogen_species',
        "taxonomic_rank IN (" + ", ".join(f"'{rank}'" for rank in TAXONOMIC_RANKS) + ")",
    )
    op.create_check_constraint(
        op.f('ck_pathogen_species__parent_is_another_taxon'),
        'pathogen_species',
        "parent_pathogen_species_id IS NULL OR parent_pathogen_species_id <> pathogen_species_id",
    )


def downgrade() -> None:
    op.drop_constraint('fk_pathogen_species__parent__pathogen_species', 'pathogen_species', type_='foreignkey')
    op.drop_column('pathogen_species', 'parent_pathogen_species_id')
    op.drop_column('pathogen_species', 'taxonomic_rank')
    op.drop_column('pangenome', 'group_axis')
    op.drop_table('pangenome_genome_group')
