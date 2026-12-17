# Adding a study

[Documentation](../README.md)

## Adapter philosophy

A study adapter is the boundary between one study's source metadata and the
pipeline's shared cell-metadata contract. Source studies use different column
names, identifiers, supplementary tables, and selection rules. The adapter
translates those study-specific details into canonical fields while keeping
cell identity intact and making any deliberate cell selection explicit.

Adapters should map reported values from source fields where possible. If a
value must be inferred or transformed, explain the assumption in the study
configuration's `provenance` and mark the corresponding adapter code with an
adjacent `# inferred:` comment. Do not make inferred metadata look like a
reported source value.

The adapter does not read or combine a list of study files. The shared source
reader reads one expression input at a time; the workflow calls the selected
study adapter for that input. If a study has shards, it uses the same adapter
once for each shard. An adapter may read supplementary files declared in the
study configuration, but those files enrich or interpret the current input;
they do not define a separate per-file mapping interface.

## Where the adapter fits

```mermaid
flowchart LR
    S[studies.json: input or shards, reader and adapter settings] --> N[Nextflow: one preparation per input or shard]
    N --> R[Shared source reader: cell metadata from the expression input]
    R --> E[Optional adapter enrichment from supplementary metadata]
    E --> A[Study adapter: source fields to canonical metadata]
    A --> V[Shared validation: IDs, schema, sample and batch rules]
    V --> P[Prepared metadata and source-observation audit sidecar]
    P --> H[Harmonization: counts, features and configured annotation]
    H --> D[Tissue pseudobulks and downstream analyses]
```

`prepare_study` in [`preparation.py`](../../src/pbmc_pipeline/preparation.py)
dispatches the named adapter, supplies the source observation table and project
root, then validates and writes its result. The shared reader in
[`source.py`](../../src/pbmc_pipeline/source.py) handles supported source
formats. The adapter handles study-specific metadata interpretation and joins.

The required adapter function is:

```python
def prepare_cells(source, root):
    ...
```

`source` is a pandas DataFrame of cell metadata for one expression input,
indexed by the source cell IDs. `root` is the project root, used to open
declared supplementary files. Return a DataFrame indexed by those cell IDs,
with one canonical metadata row for every retained cell. Most adapters call
`canonical(source, study_id, rules)` from
[`studies/common.py`](../../src/pbmc_pipeline/studies/common.py) for direct
field mappings and simple transformations; custom pandas logic is appropriate
for more involved mappings.

An adapter can optionally define:

```python
def enrich_source_obs(source, root):
    ...
```

This hook runs before `prepare_cells`. Use it when supplementary metadata must
be joined to source observations before canonical fields can be derived, or
when a source-backed selection needs to happen first. The shared
`safe_left_join` helper rejects ambiguous joins and preserves cell order and
cardinality. Enrichment must preserve source cell IDs and order, except for a
declared strict subset. `prepare_cells` must return unique matching IDs; shared
validation restores their source order. A strict subset is allowed only when
`preparation.allow_cell_subset` is enabled.

## Who owns what?

| Location | Responsibility |
|---|---|
| [`config/studies.json`](../../config/studies.json) | Per-study inputs or shards, count source, feature-name policy, adapter and its dependencies, annotation choice, tissue, and provenance. |
| [`config/input_sources.json`](../../config/input_sources.json) | Inventory of expression and supplementary files, including acquisition and integrity metadata. Every study input and declared preparation dependency must be represented here. |
| [`config/pipeline.json`](../../config/pipeline.json) | Shared processing settings and tissue-level annotation references, canonical predictions, pseudobulk grouping, abundance-parent mapping, and merge prefixes. |
| [`config/harmonized_obs_schema.json`](../../config/harmonized_obs_schema.json) | Required canonical metadata fields and their types. |
| `src/pbmc_pipeline/studies/<study_id>.py` | Source-specific metadata joins, mappings, transformations, and explicitly permitted cell selection. |
| Shared preparation and source code | Input reading, adapter dispatch, identity/schema checks, standard missing values, sample-nested batch normalization, and prepared metadata outputs. |

The adapter does not choose the expression matrix used as counts or train and
apply the cell-type annotation model. `counts_source` and feature repair are
study configuration; tissue annotation references and downstream grouping are
shared pipeline configuration. See the [architecture reference](../reference/architecture.md)
for the broader component boundaries.

## Add a study in order

1. **Establish source evidence.** Review the paper, accession, source metadata,
   and supplements. Identify the cell, sample, and subject keys; decide how
   repeated specimens are handled under the current sample policy; locate the
   raw integer counts and best available feature identifiers; record the
   source fields for technology and other canonical metadata.
2. **Choose the input and count representation.** Set `input` and `test_input`
   (or `shards`; see below), choose `counts_source` as `X`, `raw`, or
   `layer:<name>`, and configure feature-name mapping and duplicate handling
   when needed. For RDS sources, also declare the required conversion inputs
   and assay in the study configuration.
3. **Implement the adapter.** Add
   `src/pbmc_pipeline/studies/<study_id>.py` with `prepare_cells`. Use
   `canonical(...)` for straightforward mappings and `safe_left_join(...)` for
   sample-level supplements. Add `enrich_source_obs(...)` only when the join or
   selection must happen before canonical mapping.
4. **Configure the study.** Add its object to `config/studies.json`, including
   a `preparation.adapter` name and every supplementary path in
   `preparation.dependencies`. Register all expression and supplementary
   files in `config/input_sources.json`. Keep paths relative to the repository
   root.
5. **Configure tissue annotation and provenance.** Assign the study's tissue
   and annotation reference. If adding a new tissue, register its annotation
   reference, canonical label, grouping, abundance-parent mapping, and merge
   prefix in `config/pipeline.json`. Add the required publication DOI and
   document source-backed mappings and inferences in `provenance`.
6. **Update the input catalog.** Add the study's paths, sources, expected
   sizes/checksums when known, supplementary files, and annotation model
   requirements to [`docs/inputs/files.md`](../inputs/files.md).
7. **Validate and inspect.** Run the checks below and review the prepared
   metadata and reports before including the study in a production selection.

Both configuration registries must satisfy their tracked JSON Schemas and the
pipeline's cross-reference checks. Configuration loading also checks that the
adapter module exists and that every study input and preparation dependency is
listed in `config/input_sources.json`.

## Special input shapes

### Multiple expression files

A study can declare an ordered `shards` list. Each entry has a stable, unique
`id`, `input`, and `test_input`; the first entry must match the study's
top-level `input` and `test_input`. The same adapter is called separately for
each shard. Outputs use `<study>__<shard>` artifact IDs while retaining one
logical study ID and publication. Existing single-file studies keep their
current output names.

Before annotation, the workflow rejects overlapping sample or cell IDs across
a study's shards and checks that their post-repair gene universes match. Shards
are processed sequentially within a study; different studies can run in
parallel. This check is study-scoped and does not establish donor independence
across different studies.

### Standalone 10x Matrix Market inputs

Set `input_format` to `10x_mtx` and declare the matrix, barcode, feature, and
cell-metadata paths under `input_files`. Set
`metadata_barcode_column` to the metadata column matching the barcode file.
The shared reader aligns metadata to matrix barcode order and preserves cell
and feature identifiers as strings. If stable feature IDs need a versioned
gene-symbol lookup, declare `feature_annotation` and list its file under both
`preparation.dependencies` and `config/input_sources.json`. The configured
`input` points to the matrix; a generated H5AD `test_input` uses the ordinary
H5AD reader. Other supported source formats are handled by the shared reader,
not by a new adapter interface.

## Identity and metadata rules

- **One metadata row per cell.** The returned DataFrame must have unique cell
  IDs and cover every expression cell unless a strict subset is explicitly
  configured. The prepared table is revalidated before it is attached to the
  count matrix.
- **Keep identifiers literal.** Treat cell, sample, and subject IDs as opaque
  strings. Do not normalize spellings or allow serialization to reinterpret
  values such as leading-zero IDs or `NA`.
- **Keep sample and subject distinct.** A sample is a biological specimen; a
  subject is the biological individual. The current pipeline requires one
  sample per subject. Ingestion must select at most one sample per donor, and
  shard validation and pseudobulk both enforce this mapping. Repeated-measures
  analysis needs an explicit donor-aware design before this rule changes.
- **Make filtering explicit.** If the source contains a cohort that should be
  excluded, filter it in the adapter, describe the condition in
  `provenance.selection`, and set `preparation.allow_cell_subset` to `true`.
  The shared validation then ensures the retained IDs are a strict subset of
  the expression IDs.
- **Use joins that preserve identity.** Prefer `safe_left_join` for
  sample-level supplements; it rejects duplicate join keys and verifies the
  cell order and row count are unchanged.
- **Separate facts from assumptions.** Use source fields for reported values.
  Mark inferred metadata with an adjacent `# inferred:` comment and record the
  same rationale in `provenance`.
- **Choose source metadata carefully.** Set `technology` to the most specific
  reported assay/chemistry value, and use the lowest-level run, pool, library,
  or processing-group identifier that assigns one value per sample and groups
  multiple samples where possible. The shared preparation step replaces
  missing, ambiguous, study-wide, or unshared batch values with
  sample-specific fallbacks.

The selected unnormalized integer count matrix is written as `.X` in the
harmonized H5AD; source `.raw` and layers are not retained. If the source uses
Ensembl IDs as `.var_names` but provides symbols in feature metadata, configure
`features.source_column`. Duplicate symbols follow the configured
`duplicate_policy`. Missing symbols may fall back to original IDs, but
unresolved identifiers must not collapse into one placeholder. See the
[harmonized expression contract](../reference/outputs.md#harmonized-expression-contract)
and [metadata reference](../reference/metadata.md) for details.

## Validation checklist

Generate a fixture only if the study's fixture is missing, then validate the
input and run the focused test workflow:

```bash
make test-data STUDIES=<study_id>
make validate-test STUDIES=<study_id>
make validate-full STUDIES=<study_id>
make run-test STUDIES=<study_id>
```

For `shards`, fixture generation and both validation targets cover every
configured shard. `validate-test` and `validate-full` check preparation and
input structure without training or applying the annotation model. Before
production use, inspect the prepared table and its
`<study-or-shard>.prepare.json` report, harmonized H5AD, and QC report. Confirm
that `.X` contains integer counts, `.raw` is `None`, and `.layers` is empty.
The report includes the adapter's selected cell count, source-observation
columns, and batch fallback summary. Keep study-specific source evidence and
large input inventories in the [input catalog](../inputs/files.md) and
[metadata reference](../reference/metadata.md), rather than duplicating them
here.
