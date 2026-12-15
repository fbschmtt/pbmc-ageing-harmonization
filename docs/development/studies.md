# Adding a study

[Documentation](../README.md)

Start with [templates/study_adapter.py](../../templates/study_adapter.py) and
[templates/study_config.json](../../templates/study_config.json). Copy the adapter to
`src/pbmc_pipeline/studies/<study_id>.py`, replace its rules with the source's
cell and sample metadata, then add the configuration object under `studies` in
`config/studies.json`. Add every expression object and supplementary metadata
file to `config/input_sources.json` and `docs/inputs/files.md`; paths must be relative
to the repository root. Both registry documents must satisfy their tracked JSON
Schemas as well as the pipeline's cross-reference checks. Declare supplementary files in
`preparation.dependencies` so Nextflow stages them and configuration changes are
tracked in task identity.

Each study requires a `publication_doi`. When available, also provide
`publication_title` with the paper's full title and `publication_citation` with
its formal reference (authors, journal or preprint server, year, and available
volume, issue, and page details). These optional fields appear with the DOI in
the site's study cards; they credit the source authors and help readers identify
the underlying study. Keep the DOI as the canonical identifier even when title
or citation metadata is unavailable.

Each study declares a `tissue` identifier (currently `blood` or `brain`), which
preparation copies into canonical cell metadata and pseudobulks. Register the
tissue in `config/pipeline.json` with its annotation reference, canonical label,
pseudobulk grouping, abundance-parent mapping, and merge artifact prefix. Shared
workflow stages dispatch configured tissues through the same processes; their
pseudobulk and optional single-cell merges remain separate. Per-cell-type
outputs retain tissue identity in their slug and in the shared site export.

## Standalone 10x Matrix Market inputs

For standalone 10x Matrix Market inputs, set `input_format` to `10x_mtx` and
declare the matrix, barcode, feature, and cell-metadata paths under
`input_files`. Set `metadata_barcode_column` to the metadata column that matches
the barcode file. The reader aligns metadata to matrix barcode order and keeps
cell and feature identifiers as literal strings. If feature IDs need a
versioned gene-symbol lookup, declare `feature_annotation` there and include
the annotation file in `preparation.dependencies` and `config/input_sources.json`.
The configured `input` remains the matrix path; a generated H5AD `test_input`
continues through the ordinary H5AD reader.

## Multi-file studies

A study can declare `shards`, an ordered list of objects with stable, unique
`id`, `input` and `test_input` values. The first shard must match the study's
legacy `input` and `test_input` fields. Existing single-file studies keep their
published paths; multi-file outputs use `<study>__<shard>` names. All shards
retain one logical study ID and publication.

Preparation runs independently per shard. Before annotation, the workflow
checks canonical sample and cell IDs across the study's prepared shards. A
sample or cell ID present in multiple shards is a fatal error, reported with
its conflicting shard IDs. Under the current one-to-one sample/subject policy,
the validator also rejects a subject represented by distinct samples in
different shards. A future donor-aware repeated-measures design must revise this
guard. These checks are study-scoped and do not establish cross-study donor
independence.

The validator also compares post-repair gene universes using feature metadata,
without loading the expression matrices. Different gene sets are rejected so
study-level gene availability cannot incorrectly imply that a gene was measured
in every shard. The dispatcher runs a study's harmonization and pseudobulking
shards sequentially in one task. Nextflow can still schedule different studies
in parallel, avoiding simultaneous large shards without imposing a global
process limit. QC reports are rendered sequentially per study and retained per
shard. Per-shard artifacts and reports are inventoried under their shared study
in `run_manifest.json` and the report index. Independent QC failures remain
isolated, while invalid shards and core processing failures remain fatal.
The Nehar-Belaid tar reader also writes each 10x matrix triplet to temporary
H5AD before concatenating on disk, avoiding simultaneous in-memory copies of
all triplets. It intersects feature IDs across every complete library before
concatenation; it does not treat an annotation-missing feature as a zero count.
The source log records the distribution of unique feature counts and the
aggregate raw counts removed by the intersection, both as a total and fraction.
In the production archive inventory checked on 2026-12-05, 63 of
95 libraries had 32,738 feature IDs and 32 had 33,538; all 32 differed from the
first library. The local two-library development tar contains only the larger
feature universe, so the source unit test carries a synthetic mixed-universe tar
to exercise this behavior. The archive remains one configured input, so the
final intersected study matrix is materialized in memory during harmonization.

Sample and subject are separate units. Pseudobulk rows are keyed by
`study × sample × harmonized_celltype`; current configuration requires a
one-to-one mapping between sample and subject. Ingestion must select at most
one sample per donor; shard validation and pseudobulk both check that output and
fail if a donor has multiple sample IDs or a sample maps to multiple donors. Terekhova23 keeps the
earliest available visit and its tube. If a new study has repeated samples per
donor, add an explicit donor-aware DE design before relaxing this guard. These
checks do not establish cross-study donor independence.

AIDA25 is a source-specific identity exception: its `DCP_ID` values can repeat
across countries. Its adapter therefore adds country to both the sample and
subject IDs while preserving the `LONZA` prefix used by the DE exclusion rule.
Do not namespace donor IDs for other studies without source evidence that their
IDs collide.

`make test-data STUDIES=<study>` generates one fixture per configured shard.
`make validate-test STUDIES=<study>` and `make validate-full STUDIES=<study>`
prepare and validate every shard, including the cross-shard identity and gene
checks, before validating each input without training or applying a model.
For a trainable reference study, sampling retains every observed training label
when the fixture size permits. The three supplied Fullard development subsets
have no shared donor or cell IDs, but this does not establish disjointness of
the full published inputs; the workflow validates the actual input metadata.

An adapter receives the expression object's `.obs` table and must return the
canonical metadata fields, with exactly one row for each retained cell. Use
`safe_left_join` for sample-level supplements: it rejects ambiguous joins and
preserves the expression-cell order. The usual route is to retain every input
cell. When an object deliberately mixes cohorts, filter it explicitly in the
adapter, explain the condition in `provenance.selection`, and set
`preparation.allow_cell_subset` to `true`. The preparation and harmonization
steps then verify that retained IDs are a strict subset of the source IDs and
drop the excluded cells from the count matrix before annotation. This prevents
metadata-only filtering from leaking excluded cells into downstream outputs.

Choose `counts_source` as `X`, `raw`, or `layer:<layer_name>` after checking
which matrix contains unnormalized integer counts. The harmonized output always
stores only those selected counts in `.X`; source `.raw` and every source layer
are removed. For CellTypist studies, harmonization writes counts to the output
H5AD before normalizing `.X` in memory. After annotation, it updates metadata
and embeddings in place while preserving the saved count matrix, then writes
the run report.

When an H5AD uses Ensembl IDs as `.var_names` but carries gene symbols in a
feature metadata column, configure `features.source_column` to that symbol
column (usually `feature_name`). The harmonizer repairs `.var_names` from this
column and sums duplicate symbols according to `duplicate_policy`. Named genes
use the configured source column; only missing or blank names fall back to the
original `.var_names` identifiers; unresolved identifiers cause harmonization
to fail rather than creating a shared placeholder gene. Fachrul26 and Perez22
follow this pattern. Harmonization reports record the source column, symbol-like
feature count, identifier-like feature count, missing names, and duplicate-name
counts so source annotation quality is visible rather than implicit.

Nehar-Belaid Treg per-study results contain both `C2ORF15` and `C2orf15` in the
sex model. These spellings are kept distinct: feature aggregation matches exact
symbol text, and the site exporter now matches exact capitalization when
counting study support. `C2orf15` is the [HGNC-approved symbol](https://www.ncbi.nlm.nih.gov/gene/150590).
The current handling prevents an export collision but does not combine the
features. If canonicalization is added later, resolve symbols through stable
gene IDs before aggregating counts; do not change capitalization globally.

Configuration loading also checks adapter module existence, count-source and
feature-repair policies, conversion declarations, and that every study input
and preparation dependency is represented in `config/input_sources.json`.

Set `technology` to the most specific reported assay information. For example,
use `10X3'v3` rather than `10X3'` when the reagent-kit revision is available;
use the assay-family value only when no more specific source information is
reported. Record the source field in `provenance`, and use the lowest-level
run, pool, library, or processing-group identifier that assigns one value per
sample and groups multiple samples where possible. Record
every inferred metadata value in `provenance` with its rationale; do not make
it look like a reported source field.

Before enabling the study in an all-study run, verify that the adapter's cell
selection, sample-level joins, count source, technology/provenance fields, and
input download declarations match the publication and supplements. Generate a
test fixture with
`make test-data`, then run `make run-test STUDIES=<study_id>` and inspect its
prepared-table report, harmonized H5AD, and QC report. Confirm that the output
has integer counts in `.X`, `raw is None`, and no layers before adding it to an
all-study run.
