# `backend/` — the BacAtlas API

Postgres + Flask + SQLAlchemy. **Read-only for users**: no login, no accounts, no user writes.
Everything that writes is an offline ingest step.

Design of record: **`docs/design/serving_from_a_database.md`** in the `nuna` repo. Build order and
status: **`PROJECT_STATE.md` §6 and §Layer 6** there. Nothing in this directory carries a status
block.

## Bring it up on a Mac

```bash
brew install postgresql@16 && brew services start postgresql@16
export PATH="/opt/homebrew/opt/postgresql@16/bin:$PATH"
createdb bacatlas_ingest
psql -d bacatlas_ingest -c "CREATE EXTENSION IF NOT EXISTS pg_trgm;"

uv venv --python 3.13 .venv                    # from the repo root
uv pip install --python .venv/bin/python -e backend

export BACATLAS_DATABASE_URL="postgresql+psycopg://$USER@localhost:5432/bacatlas_ingest"
.venv/bin/python -m bacatlas_backend.serve --debug
curl -s localhost:5001/api/v1/health | python3 -m json.tool
```

`pg_trgm` is not optional — it is what preserves the page's **exact substring** search semantics
(`ligase` finds *O-antigen ligase RfaL* mid-string) rather than approximating them with prefixes.

## Configuration

Everything comes from the environment, resolved once at start-up, and a missing value is an
exception then rather than a 404 on one endpoint three weeks later.

| variable | meaning |
|---|---|
| `BACATLAS_DATABASE_URL` | required |
| `BACATLAS_PROFILE` | `development` (default) or `production` |
| `BACATLAS_SQL_ECHO` | `1` to log SQL |
| `BACATLAS_ROOT_GFF` | where the gzipped Bakta GFFs live — the **sequence source** |
| `BACATLAS_ROOT_ASSEMBLIES` | assembly FASTAs, the fallback if a GFF carries no `##FASTA` |
| `BACATLAS_ROOT_EMBEDDINGS` | ESM / Bacformer `.npy`; offline jobs only, never a request |
| `BACATLAS_ROOT_ANALYSIS` | audit tables, catalogue maps, assignment TSVs |

An `artifact_pointer` row stores a root **key** plus a relative path, so moving the store is a
config change and never a database migration.

## Layout

| path | what |
|---|---|
| `application_factory.py` | `create_application(configuration) -> Flask`; registers blueprints and decides nothing |
| `configuration.py` | the only module that reads `os.environ` |
| `database.py` | engine, session, declarative base — **and the constraint naming convention** |
| `api/` | one blueprint per resource |
| `services/` | the work; no Flask imports, so it is testable without a request context |
| `serialisers/` | dicts only — no ORM object escapes a serialiser |
| `models/` | SQLAlchemy models, one module per entity group |
| `ingest/` | the **only** writer. Offline. The one place that imports `nuna` |
| `gff/` | the one place a GFF is opened or parsed |
| `queries/` | hand-written SQL for hot paths, each with its `EXPLAIN` checked in |
| `migrations/` | alembic |

## Two rules that are load-bearing

**The serving install must not need `nuna`.** It is a private repo; the med school server has no
access to it and does not need any of it. Only `ingest/` imports it, and only on a machine that
already has the science package. That is why `nuna` is not in `dependencies`.

**The constraint naming convention in `database.py` had to exist before the first migration.**
Without it Postgres invents names, Alembic autogenerate produces a different one on each machine,
and a migration that drops a constraint by name works only for whoever wrote it.

## Loading data

Writes are ours alone and offline; nothing on a request path inserts. The loader needs the cluster
artifacts mirrored locally and `nuna` importable — the serving install needs neither.

```bash
uv pip install --python .venv/bin/python -e backend           # from the repo root
uv pip install --python .venv/bin/python -e ~/developer/nuna  # ingest only; never on the server
uv pip install --python .venv/bin/python scikit-learn         # nuna.eval.metrics imports it at module scope
```

⭐ **The pangenome layer imports `nuna` and the genome layer does not**, and the split is deliberate.
The genome layer needed one 20-line GFF reader, so it vendors it and cross-checks against the
original. The pangenome layer needs `node_order`, `oriented_windows`, `arrangements`,
`neighbour_counts`, `gap_table` and the vendored Pfam/GO/COG tables — the science itself — and a
second implementation of any of those is exactly what this design exists to avoid.

```bash
export BACATLAS_DATABASE_URL="postgresql+psycopg://$USER@localhost:5432/bacatlas_ingest"

# ONE genome layer for both species: genomes, contigs and each genome's `genome_genes` block.
# Model-INDEPENDENT — a new pangenome must never rewrite it. ~180 s for all 280 genomes.
#
# ⭐ The roster is the UNION of the catalogue's gene universe and the mirrored GFF tree, and the
# report prints both counts. The universe is what the catalogue requires; the tree is what this
# data root holds, and a genome in the tree and in no universe is exactly a PROJECTABLE one (10 of
# the probe store's 80 extras are the placed genomes). ⛔ An empty union is refused by name — it
# used to load zero genomes and report success wherever the nested `<datasetID>/<BS>/` tree was
# absent, which is every cohort whose Bakta GFFs are flat.
#
# ⚠ Three flags exist for a cohort that does not follow these conventions, and none has a default
# that guesses: `--gene-universe` / `--assignment` name a file the derived path does not reach, and
# `--species-key` names the species where `_meta` carries no `species` column.
.venv/bin/python -m bacatlas_backend.ingest --stage genomes \
  --model-label ecoli_nuna4_g2_0.98_3b0.5rhoPAIRMAX_step4g0.1rhoCEIL \
  --run-id ecoli_bacformer_clever_exploded_preclusterstrict98pm3b-3b0.5-excl_k100_g100_res0.1_seed0

# then ONE pangenome layer per species: the roster, the run and the catalogue. ~60 s each,
# re-runnable — the blast radius is exactly one pangenome.
#
# ⭐ The COHORT — its key, its label and therefore `{species}-{cohort}`, the catalogue key — is
# resolved from `ingest/published_cohorts.py` by `(--species-key, --set-key)`. A pair that is not
# declared there is REFUSED by name. ⛔ That lookup is what stops a no-flags load writing the
# catalogue key `ecoli-ecoli`: `--collection-key` used to default to the dataset token, which
# passes every guard in `catalogue_key_for` and is nobody's cohort. Pass `--collection-key` and
# `--collection-label` only to stage a roster that is deliberately not declared.
# ⛔ `--stage pangenome` REFUSES a cohort whose `{BS}_strand.parquet` set is short, or whose
# strand reads `+` almost everywhere. `load_gene_coords` fills an absent sidecar with `+` for that
# genome's whole gene set, which points every track arrow forward and pulls syntenic_A5 toward 0.5
# with no error — and partial coverage is worse than none, because one neighbourhood then yields
# two different `s0..s9` vectors purely on which genomes had a file. `--allow-missing-strand`
# proceeds with the shortfall recorded in `omitted`.
.venv/bin/python -m bacatlas_backend.ingest --stage pangenome --set-key ecoli --species-key ecoli \
  --model-label ecoli_nuna4_g2_0.98_3b0.5rhoPAIRMAX_step4g0.1rhoCEIL \
  --run-id ecoli_bacformer_clever_exploded_preclusterstrict98pm3b-3b0.5-excl_k100_g100_res0.1_seed0

.venv/bin/python -m bacatlas_backend.ingest --stage pangenome --set-key kp --species-key kp \
  --model-label kp_nuna4_g2_0.98_3b0.5rhoPAIRMAX_step4g0.1rhoCEIL \
  --run-id kp_bacformer_clever_exploded_preclusterkp98pm3b-3b0.5-excl_k100_g100_res0.1_seed0
```

⛔ **`--stage pangenome` REFUSES an audit from before 2026-11-26** (David's ruling that day: the locus card
states the audit's NUMBERS, never its verdicts). The redesigned audit writes, per locus, MMseqs' grouping
share (`resolved_share`) and the member → medoid ESM cosines (`esm_member_sim_p05`, `esm_member_sim_median`)
into the cluster table / homology waterfall, and the dominant Pfam domain set with its counts
(`dominant_domains`, `n_dominant_domain_genes`, `n_other_arch_genes`, `pfam_shared`) into
`{label}_pfam_concordance.tsv`; its summary records the thresholds it used (`mmseqs_group_min_share`,
`pfam_shared_min_share`, `esm_quoted_quantile`). A catalogue whose audit lacks ANY of them is refused —
every missing name listed at once, and before the per-genome read — and nothing is filled in: re-audit it.
⚠ The thresholds must be the ones the card states as literals (0.95, 0.95, 0.05 —
`catalogue_frames.PAGE_STATED_AUDIT_THRESHOLDS`); an audit at any other value is refused until the page's
wording moves with it. The ladder the card states, one tier per non-singleton locus: `mmseq@{t}` →
`alignable_not_grouped` → `pfam_shared` → `esm_only`; the retired `synteny_only`, `no_homology`,
`pfam_not_alignable` and `esm_homology` an older catalogue carries are served verbatim and shown as the raw
token. ⭐ The showcase ranking bars nothing any more (`derive_locus_ranking.SHOWCASE_POLICY`): no
`disjoint` Pfam class and no "failure" tier, and `pfam_shared` takes the rescue depth.

Then **publish** — a separate, explicit step, because the pointer is what the service reads and a
load that is not published changes nothing a reader can see. `--publish` runs every check in
`verify_pangenome_is_servable` and refuses to move the pointer if any fails: locus count against the
row count, the landing locus, both map representations, both **catalogue scatter sprites** and that
each accounts for every locus, every locus named, **every collection genome has its per-genome locus
count row**, and **that the cohort carries a label a reader can read** rather than its own key.
⚠ The checks are **named in the report**, and are deliberately not counted here — this sentence said
"twelve" while the function already ran thirteen, which is what a prose count does.

```bash
.venv/bin/python -m bacatlas_backend.ingest --stage pangenome --publish  ...  # as above
```

Then **annotation-transfer's predictions**, per catalogue, once BOTH catalogues are loaded — a donor may
sit in the other one (on the probe, 23,556 of Kp's 25,475 predictions come from *E. coli* donors), so this
is its own stage and not part of `all`. It reads nuna's `{set}_served_annotations.tsv`
(`summarise_transfer_gains.py`) into `served_locus_annotation`, never into `locus_annotation_entry`, and
replaces whatever the catalogue held.

```bash
.venv/bin/python -m bacatlas_backend.ingest --stage served-annotations --set-key kp --species-key kp \
  --model-label kp_nuna4_g2_0.98_3b0.5rhoPAIRMAX_step4g0.1rhoCEIL \
  --run-id kp_bacformer_clever_exploded_preclusterkp98pm3b-3b0.5-excl_k100_g100_res0.1_seed0 \
  --served-annotations /path/to/kp_served_annotations.tsv
```

⛔ **The stage takes exactly ONE explicit instruction, and infers none:** `--served-annotations PATH` loads
that file; `--no-served-annotations` records that the model produced none for this catalogue (a finding the
Function tab states); `--clear-served-annotations` removes the catalogue's predictions and marks them not
loaded. There is no default path — a path nobody gave is never read as "none produced" — and a named file
that is absent is refused. `--set-key` must be the token the producer writes as `donor_catalogue` for a donor
in THIS catalogue (`ecoli`, `kp`). Each row's donor is resolved through the file's own `donor_run_id`, so no
flag names another catalogue's run (`--donor-run-id` is gone).

⛔ **Refused, with every problem named at once, and nothing written:** a file without its
`annotation_model_version`, `catalogue_run_id` or `donor_run_id` column; a version that is not EXACTLY one
registered in `models/served_locus_annotation.py` (`at-v0.1` and `at-v0.2` today — an explicit set, never
a prefix or a pattern; a bare `v0.1` included, since nuna's clustering ladder has one too) or two versions
in one file; a `catalogue_run_id` that is not this catalogue's `run_id` (⭐ the identity check); a row below
the version's serve cut; a COG `S` or a GO set that is not one slim class closed upward through the
reference; a node label resolving to a locus of a different size than the file's `n_recipient_genes` /
`n_donor_genes`; and ⛔ **a donor catalogue that is not loaded in this database — the WHOLE file**, because
the producer kept one donor per node, so the rows from an absent catalogue cannot be dropped and the rest
served.

⭐ **The catalogue's state is stored, never inferred** — `pangenome.served_annotation_state` is
`not_loaded`, `none_produced` or `loaded` (the last with `annotation_model_version` and the file's sha256),
and the Function tab gives each its own sentence, plus a fourth for a locus the model DECLINED in a loaded
catalogue and a fifth, failing closed, for a version this build does not register. It names the version it
shows ("annotation-transfer v0.2"), and each prediction carries its own estimated accuracy and its donor.
⛔ A donor in another catalogue is a LINK only when that catalogue is published on this site
(`pangenome.is_published`); otherwise it is named — catalogue, locus and gene — with no link. The response's
ETag carries the load fingerprint and the donor catalogues' published state, both of which change the body
without moving the pangenome id.

⛔ **Reloading a catalogue (`--stage pangenome`) while predictions are loaded:** its own predictions go with
its loci and it is reset to `not_loaded`; but if ANOTHER catalogue's predictions take donors from it, the
reload is refused before the frame build, naming that catalogue and the `--clear-served-annotations`
command that clears it. Load them again after the reload.

Then **the names a lab calls each genome by** — so the anchor box finds MGH78578 (`GCF_000016305.1`) or KPNIH1
(`SAMN07312724`) by name (David, 2026-12-02). nuna's `nuna.tl.locus_browser.fetch_genome_strain_names` writes one TSV
per catalogue (`sample_id`, `field`, `name`, …): each genome's BioSample `strain`, `isolate` and `culture_collection`,
plus a short curated synonym list. The stage belongs to no catalogue and no run, and REPLACES `genome_name` with
exactly the files it is given — so give it every catalogue's file in one call:

```bash
.venv/bin/python -m bacatlas_backend.ingest --stage genome-names \
  --genome-names /path/to/kp71k_genome_names.tsv /path/to/ecoli_genome_names.tsv
```

A genome is keyed by its `sample_id`, or by an NCBI assembly's bare accession (`bare_accession`). ⛔ Refused whole,
with every problem named: a missing column, a blank cell, or more than 1 % of the files' genomes absent from this
database (the wrong file or the wrong database). Each name is stored with `name_key` = `fold_genome_name(name)`
(lower-case, letters and digits only); the listing folds the query the same way, so "mgh 78578" finds
"ATCC 700721; MGH 78578". A name said twice for one genome is one row; a name that folds to nothing is dropped.

Then, for a catalogue whose page **anchors on a group axis** — the Klebsiella genus catalogue `klebsiella-5k` anchors
on `species` (David, 2026-12-10) — **which group each genome is in**. nuna's `nuna.tl.locus_browser.write_genome_groups`
writes one TSV per catalogue with the header `sample_id`, `group_key`, `group_label` EXACTLY (tab-separated) and one
row per genome of the catalogue's collection. Run it after `--stage pangenome` (it is not part of `all`); it acts on
the newest generation of `--run-id`, as `served-annotations` does:

```bash
.venv/bin/python -m bacatlas_backend.ingest --stage genome-groups --set-key genus5k --species-key klebsiella \
  --model-label genus5k_v050 --run-id <the run id> \
  --group-axis species --genome-groups /path/to/genus5k_genome_species.tsv
```

It writes `pangenome_genome_group` (replacing the catalogue's rows on that axis; `member_genome_ids` in `genome_id`
space, the arrangement arrays' own) and `pangenome.group_axis`. ⭐ On the `species` axis it ALSO makes each group a
taxon — a `pathogen_species` row, rank `species`, its label as the scientific name, the catalogue's taxon as parent,
no NCBI id invented; an existing row such as `kp` is reused — and points each genome's `pathogen_species_id` at it.
⛔ **Refused, every problem named, nothing written:** a header that is not exactly the three columns; an empty key or
label; a duplicate `sample_id`; one key with two labels, or one label on two keys (on `species` that made two taxa with
one name); a collection genome the file does not name, or a file genome the collection does not hold; and on `species`, a key that cannot be a species key (no hyphen — the API reads a hyphen
as a catalogue key — at most 32 characters), a key naming the catalogue's own taxon or a taxon at another rank, an
existing species whose name or parent disagrees, a label that is already ANOTHER key's scientific name, and a genome
that already names a different species (first-insert-wins is no longer silent). `--genome-groups` or `--group-axis`
beside any other stage is a misconfiguration (exit 2). ⚠ Reloading the catalogue (`--stage pangenome`) deletes its
groups and clears its axis, and says so: run this stage again after it.

## The API

| endpoint | replaces |
|---|---|
| `GET /api/v1/species` | `published.tsv` |
| `GET /api/v1/species/{key}` | `meta` (incl. `model_label` and the `cohort`), the census, `meta.landing`/`examples`. ⚠ NOT the nine decoded provenance rows: `model`, `steps` and `provenance_rows` left the wire with the model axis (2026-10-27) |
| `GET /api/v1/species/{key}/loci/{label}` | ⭐ the hot path — `show(i)` minus the function tab |
| `GET …/loci/{label}/arrangements` | `focalCard`'s full scroller, paged |
| `GET …/loci/{label}?group={key}` (and `…/arrangements?group=`) | ⭐ the "Anchor to species:" row (2026-12-10): the group's commonest arrangements first, each with `group_genome_count`, and `group_anchor` with both denominators; a named 404 for a catalogue with no axis or a key it does not hold, carrying `"missing": "group"` so a client can tell it from a locus 404. Two statements more than an ungrouped click, neither an aggregation; the page route is the locus row, the page and its slots' names (four statements with the species, six with a group) |
| `GET …/loci/{label}/function` | `renderFunction`, on tab open — plus annotation-transfer's `predictions` |
| `GET /api/v1/species/{key}/search` | `search()` and the 3.0 MB `HAY` |
| `GET /api/v1/species/{key}/genomes` | `meta.genomes` + `anchorSearch` + `GENOME_N` — the anchor picker |
| `GET …/genomes/{bs}/loci/{label}/sequence` | ⭐ `withSeq` + `decodeNseq` + `genesAtLocus` + `translate` |
| `GET /api/v1/species/{key}/map/{rep}/scatter.png` | ⭐ `drawGlobal`'s catalogue dust — the one non-JSON response |
| `GET /api/v1/species/{key}/audit/residual-loci` | the footer's two lists: loci grouped by neither MMseqs nor a shared Pfam architecture (`esm_only`), and loci where at most 95 % of genes share one Pfam architecture — measured facts, never verdicts (David, 2026-11-26); their lengths ride on the shell as `residual_locus_counts` |

Measured on the loaded *E. coli* catalogue: the landing locus is **11.8 kB in 36 ms**, and a locus
view is **8 statements whether it resolves 2 neighbours or 49** — the property
`tests/test_api_endpoints.py` asserts, rather than a recorded budget that could be re-baselined.

⭐ **The anchor picker's counts are read, never aggregated per request.** Each genome carries TWO
numbers, and they are different facts: `locus_count` (loci where it has a gene) and
`arrangement_locus_count` (loci where it sits in an arrangement — exactly what the published dropdown
printed). A gene alone on its contig reaches no window, so the two differ for every probe genome
(ecoli: up to 286 loci, median 17.5; kp: up to 45, median 14.5). Both are `COUNT(DISTINCT locus)`,
written by the pangenome layer into `pangenome_genome_locus_count`; the aggregate behind them is ~412 M
membership rows at the design target, so a keystroke costs two statements instead.

⭐ **The scatter sprite is a picture because it is the one part of the map that is O(catalogue).**
Everything else the map needs is a handful of numbers; the dust behind the six dots is 889,160
positions at the design target, sent on every page load to draw a texture no reader reads a value
out of. Rendered once at ingest into `locus_map_scatter_sprite` and served with an **ETag that is
the content digest** — not the pangenome id like every JSON response here — because an image is
cached hard by caches we do not control, so a re-render has to be able to invalidate it.

⚠ **It does not win at today's size, and that is fine.** Measured: 17,531 loci is ~118 kB as a
sprite against ~70 kB of raw positions; the crossover is near 30k loci, and at 889,160 the positions
are 3.56 MB while the sprite is ~0.3 MB. A sprite is bounded by 1200² pixels; a coordinate array is
bounded by nothing.

⛔ **The sprite's four viewport columns are a contract, not metadata.** The published page could
project the six foreground loci itself because it held every coordinate; a client holding only the
picture cannot. Re-derive the transform anywhere and the focal dot lands *beside* its own speck
rather than on it — and the result still looks exactly like a scatter plot with a highlighted point.
`test_a_REAL_locus_projected_with_the_SERVED_viewport_lands_on_LIT_dust` checks 2,000 real loci
against the actual PNG bytes for precisely that.

⭐ **The parity suites need a loaded database.** `tests/test_catalogue_parity.py` (T1, T3a, T5, T7)
reads `BACATLAS_DATABASE_URL` and compares every locus against the published catalogue in
`data/{species}.json`. Without that variable, or with the run not loaded, it **skips with the
reason** rather than passing.

⛔ **Do not reconstruct a `run_id`.** The two published ones differ by `strict98` against `kp98`,
not by their species token, and a run id that differed only in a *default-emitted* token would
resolve to a different run and load a catalogue that is wrong about which model produced it. The
triples are checked in at `bacatlas_backend/ingest/published_catalogues.py`, with a test that both
resolve against the store.

⭐ **The Sequence tab reads the original GFF, and `.nseq` is retired rather than ported.** That
custom 2-bit-packed format existed for one reason: GitHub Pages applies `Range` to the *compressed*
stream, so byte offsets return plausible wrong bytes with a 206 and no error — the browser therefore
had to fetch whole files and decode DNA itself. A server has no such constraint. It slices the file
Bakta wrote (~5 kB out, where the page pulled 1.3 MB in), and the endpoint needs `BACATLAS_ROOT_GFF`.

⛔ **Flanks are in the GENE's reading direction, not the contig's.** On a minus-strand gene the
upstream flank sits at HIGHER contig coordinates and is reverse-complemented with it. Slicing
`start - flank` unconditionally returns the *downstream* flank for about half of all genes and
renders as a perfectly plausible 100 bases of DNA, so `test_gene_sequence_endpoint.py` goes back to
the contig and reads the bases itself.

⚠ **Three answers, and none of them may look like another:** `genes: []` with a 200 is *this genome
has no gene at this locus* (an answer); a 503 with a named reason is *the bases could not be read*;
a 404 is *no such genome or locus*.

| variable | meaning |
|---|---|
| `BACATLAS_ROOT_GFF` | the annotation store — **required by the sequence endpoint**, which is the only one that opens a file |
| `BACATLAS_NUNA_DATA_ROOT` | the local artifact mirror (default `~/developer/nuna/data`) |
| `BACATLAS_FULL_COHORT=1` | run the alignment gate over all 280 genomes (~85 s) instead of 30 |

The loader reports counts and then **asks the database what it holds**, because a loader that
reports its own writes back confirms itself. A refusal names the genome and the check that caught
it, rolls that genome back, and the run continues.

## Tests

```bash
.venv/bin/python -m pytest backend/tests -q
```

They need the `bacatlas_ingest` database running; override with `BACATLAS_TEST_DATABASE_URL`.

### ⛔ A skip is not a pass, and the run says which it was

Every run ends with a **census of what it did NOT check** — each skip, grouped by reason and
counted. `-rs` would print that on request; nobody requests it, so it is unconditional. Read it:
the 21 files gating on `BACATLAS_DATABASE_URL` and the 9 on the artifact mirror all disappear into
`36 skipped` otherwise, and a suite on a machine that holds none of them reports green having
checked the parity oracles, the route costs and the column-meaning audit not at all.

⭐ **The census paid for itself the first time it ran.** Of 36 skips, **34 were the whole
GFF-backed sequence path** — 22 API tests and 12 sequence-endpoint tests — on a machine that had
the GFFs all along, because `BACATLAS_ROOT_GFF` was unset. `conftest.pytest_configure` now
defaults it to `<artifact mirror>/raw/gff` when that exists, says so, and never overrides an
explicit value. 34 tests that had never run on this laptop now do.

⭐ **An absent ORACLE is a failure, not a skip.** `conftest.require_oracle` refuses and names what
the missing witness would have checked — `test_gene_blocks`' differential against the published
`app.js` is the gene-block codec's *only* independent oracle, and it used to go green when `node`
was not installed. ⚠ `BACATLAS_ALLOW_UNORACLED=1` turns those back into skips, which the census
then names; it is default off so that a machine which genuinely cannot run an oracle says so once,
rather than every suite everywhere quietly measuring less.

### ⚠ The `nuna` cross-check runs from nuna's venv, not this one

`gff/` carries **pinned copies** of two rules that live in `nuna` — `open_text`'s gzip-by-magic-number
and `genome_sequence.translate_cds` — because the serving install must not depend on a private repo.
A copy is only safe while something fails when it diverges, and that something is
`tests/test_gff_reader_against_nuna.py`. It is **not** run by the command above: `nuna/__init__.py`
pulls anndata, which pulls sklearn, and mirroring that chain into a serving package's test extra to
prove one 20-line function still matches would be the wrong trade. Run it where nuna already lives:

```bash
cd ~/developer/nuna
PYTHONPATH=~/developer/bacatlas/backend .venv/bin/python -m pytest \
  ~/developer/bacatlas/backend/tests/test_gff_reader_against_nuna.py -q
```

It skips — saying which is missing — if `nuna` is not importable or the probe GFFs have not been
pulled to `~/developer/nuna/data/raw/gff`. **A skip here is not a pass**; if the cross-check cannot
run, the vendored copies are unverified.

## Linting — `ruff check` is enforced, `ruff format` is NOT

```bash
uvx ruff check backend/bacatlas_backend backend/tests    # must pass; run before every commit
```

⚠ **Do not run `ruff format` over the tree.** Both are configured in `backend/pyproject.toml`, but only
`check` has ever been applied: **54 of 88 files would be reformatted**, so a formatting pass produces a
diff that is almost entirely unrelated to whatever you were doing and buries it. Format the lines you
touch by hand, to the configured `line-length = 120`.

⚠ **Fix lint findings by hand rather than with `--fix`.** This is the sibling repo's rule and it applies
here for the same reason: `--fix` mutates the tree during a commit, and it once deleted three re-exports
that were pinned by an identity test, turning ten tests red in a commit whose hooks all passed.
