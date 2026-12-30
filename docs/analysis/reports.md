# Reading and rerendering reports

[Documentation](../README.md)

## QC reports

Passing `--qc` executes the tracked `reports/qc_report.py` template after each
harmonized H5AD is written. Single-file studies use the study ID as the report
directory; each shard of a multi-file study uses its artifact ID (`<study>__<shard>`):

```text
output/harmonization/harmonization_qc/<study-or-artifact-id>/
├── executed.ipynb
└── report.html
```

The report includes provenance, metadata completeness, cohort
composition, count-depth checks, UMAPs, tissue-specific canonical cell-type marker
expression, and available study-label/reference-label comparisons. Blood reports
separate naive, CD4/CD8, regulatory, MAIT, gamma-delta, memory, and proliferating
T cells; B-cell states and plasma cells; CD56bright/dim and proliferating NK cells;
monocyte subsets; cDC1/cDC2, pDC, and ASDC; ILCs; and platelets.
Brain reports show excitatory and inhibitory neuron, astrocyte, microglia, OPC,
oligodendrocyte, and endothelial markers. Each cell-type panel contains at most
three markers. Inhibitory panels separate PVALB basket and
chandelier cells, SST, VIP, LAMP5/RELN, LAMP5/LHX6, and ADARB2/SNCG groups to
match the configured brain labels. Marker genes present in the input are plotted
against the available harmonized or study cell-type labels; these panels are
visual QC guides rather than a classifier. Their marker choices follow human
cortical and blood cell references ([DLPFC atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC9614553/),
[human motor-cortex reference](https://azimuth.hubmapconsortium.org/references/human_motorcortex/),
[human PBMC reference](https://azimuth.hubmapconsortium.org/references/human_pbmc/),
[blood dendritic-cell and monocyte atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC5775029/)).
The exact tissue-specific panels are defined in
[qc_markers.py](../../src/pbmc_pipeline/qc_markers.py). All plots use the complete
harmonized study shard. Reference-label plots use the tissue's
canonical annotation: AIFI L2 for blood and the Fullard-trained subclass
prediction for brain. When the input contains the reference embedding, the
report includes its UMAP and a study-label/reference-label comparison heatmap
as named, checksummed QC figures. The optional published AIFI color table and
the deterministic fallback are described in the
[AIFI model setup](../../aifi_models/README).

Each study QC report also compares available Ensembl gene ID/source-symbol pairs
with the configured Ensembl 116 GRCh38 reference. It reports the number of
unique pairs, IDs with reference symbols, symbol differences and examples, and
separate counts for gene records without a symbol and IDs absent from the GTF.
Older provenance reports lack that breakdown and display it as not recorded.
A difference means the source symbol differs
from the current Ensembl gene name; it can reflect a source annotation release
or alias and is not by itself proof of an incorrect source annotation. The
comparison is recorded in the harmonization provenance JSON and displayed in
the report's **Ensembl gene ID–symbol comparison** section. If the supplemental
GTF is unavailable, the report records that the comparison was skipped.
The per-study QC report also plots XIST expression by recorded sex, pooling
XIST and total counts across cells within each sample and showing log₂(CPM + 1).
Samples with inconsistent or unavailable sex labels or unusable count totals
are omitted. This is a descriptive check and can reflect cell-type composition.
For sources that provide Ensembl IDs but no symbols, the report instead shows
the number of IDs mapped by the GTF and examples of IDs it could not map; it
does not present a self-comparison as a source-symbol discrepancy check.

To generate a report for an existing harmonized output without rerunning the
study:

```bash
ageing-qc \
  --input output/harmonization/harmonized/onek1k.test.h5ad \
  --run-report output/harmonization/provenance/onek1k.test.json \
  --output-dir output/harmonization/harmonization_qc/onek1k.test \
  --study onek1k
```

The merge workflow renders one combined document per tissue at
`output/harmonization/harmonization_qc/merged/<tissue>/`. Each report
covers pseudobulk composition, technical covariates, and a covariate-completeness
heatmap showing the fraction of pseudobulk profiles missing each covariate per study. String
metadata uses the canonical `not_provided` value for both source missingness and
explicitly unreported fields, while numeric metadata uses `NaN`. The pseudobulk outer
union retains all input counts. Shared-gene availability, hypothetical count
loss under the all-study intersection, and the highest-count excluded gene are
reported with the cross-cell-type expression atlas, where that intersection is
actually used. Cross-study UMAP and benchmark reference-label comparisons belong to the
separate integration benchmark; they are computed on the cells selected for
that benchmark and do not provide a full-data embedding if the configured cap
is exceeded.
Merged artifacts use `harmonized_celltype` for grouping and splitting across
tissues. Model-specific predictions, including AIFI L1 and L3, remain available
as separate observation columns. Run `make run-integration-benchmark` after the
core workflow to create diagnostic H5ADs for tissues represented by `STUDIES`
when their merges and reference models are available. Each includes method
UMAPs and CellTypist labels majority-voted on that method's graph. Per-method
checkpoint files retain the graphs in Nextflow's work cache for sparse edge-overlap calculations; the final
H5AD omits the graphs and PCA matrices. Scanorama is temporarily disabled in the active
benchmark configuration because its correction step can require large dense
temporary arrays. By default, the benchmark processes the
full merged H5AD unless it exceeds `integration_benchmark.max_cells`, currently
20,000,000. Above the cap, it selects cells uniformly at random without
replacement using `processing.random_seed` (42 by default); that selection is
shared by all methods. Set the cap in `config/pipeline.json` to change this
behavior. The report and JSON sidecar record source and selected cell counts,
fraction, strategy, and seed. The input is opened in backed mode, and only the
selected rows are materialized. The published artifact does not duplicate the
merged expression matrix. Graph edge overlap and per-study versus benchmark
reference-label concordance are diagnostic comparisons, not acceptance
thresholds. Blood uses the configured AIFI L2 reference; brain uses the trained
Fullard26 subclass model. Results are published in separate tissue directories.
The benchmark runs each configured method as its own sequential Nextflow task.
Its checkpoint H5AD remains in Nextflow's work cache for `-resume`, while the
small status JSON is published under
`harmonization/integration_benchmark/<tissue>/methods/` as soon as the task completes.
`-resume` reuses completed method tasks after an interruption. The final
artifact and report combine successful methods; ordinary method errors are
recorded and do not prevent later methods from running. A partial report lists
failed or interrupted methods, and no HTML report is rendered if every method
fails. Add an implementation in `METHOD_ADAPTERS` and its configuration
validation in `pbmc_pipeline.config` when introducing another method.
Timestamped benchmark stage progress is captured in the Nextflow task log
(`.command.out` and `.command.err` in that task's `work/` directory), like
other process output. The terminal shows Nextflow task progress. Set
`INTEGRATION_BENCHMARK_LOG_LEVEL=DEBUG` for additional diagnostics. Production
and test targets use the standard Python image.
Each tissue's `report.html` has separate embedding-integration and type-calling
sections, including graph edge overlap and per-study-versus-benchmark
reference-label concordance.
`output/run_manifest.json` records requested, selected, and skipped studies,
image references, configuration checksum, and checksums of the merged
deliverables. For Make-driven runs, `pipeline_revision` defaults to
`git describe --always --dirty`: a tag-based description when available or an
abbreviated commit ID, with `-dirty` for tracked changes. Untracked files are
not identified, and a dirty marker does not preserve the changes themselves.
`PIPELINE_REVISION` can override the value; direct Nextflow invocation defaults
to `unknown` unless `--pipeline_revision` is supplied. The core run manifest
identifies the core run; it does not prove that separately run DE analyses or
reports used the same revision. DE metadata records its own configuration
digest and PyDESeq2 version, while a site export has a separate export ID and
exporter revision.

### Report artifacts and web delivery

Each report run publishes a self-contained static `report.html`, which can be
opened directly in a browser or served from a static file host, plus an
`executed.ipynb` that retains code and outputs for technical reproduction. The
HTML report hides implementation cells and execution prompts, adds a compact
summary/navigation layer, and is the reader-facing analysis artifact; the
notebook is the audit artifact. The separate [Tissue Ageing Explorer](../site/README.md#tissue-ageing-explorer)
uses exported structured results rather than parsing notebook HTML.

#### Report navigation

Rendered report navigation is generated from the final HTML headings. When
editing a report, change the headings in the template rather than maintaining a
separate table of contents. Give a heading an explicit ID when its link must
remain stable if its text changes. During rendering, repeated heading IDs and
headings emitted without IDs receive distinct navigation targets; the first
occurrence of an existing unique ID keeps its original target. Regenerate an
older HTML report to apply these navigation fixes.

## Single cell analysis reports

The optional downstream workflow discovers configured merged single-cell
H5ADs and opens each in read-only backed mode to split by `harmonized_celltype`. It
materializes and writes one type at a time, keeping
the full sparse expression matrix on disk during splitting. AnnData still loads
the observation metadata into memory, and the largest individual type must fit
in memory while its split is written. Experimental benchmark labels are never
used for this split. For each type, `ANALYSE_CELL_TYPE`
creates the type-specific PCA/UMAP/Leiden embedding, marker tables, PC--age
correlation table, and `analysis.h5ad`. The PCA section shows each principal
component's individual share of variance explained, not cumulative variance.
Analysis writes the raw-count `analysis.h5ad` before normalization, then updates
its metadata and embeddings in place after analysis finishes. This avoids
holding a second full counts matrix in memory. Shared feature selection and PCA preparation live in
`pbmc_pipeline.embedding.prepare_sparse_pca`; per-type graph construction,
Harmony correction, clustering, and marker ranking are in
`pbmc_pipeline.cell_type.analyse_cell_type`.
`RENDER_CELL_TYPE_REPORT` then loads
that analysis artifact plus the primitive raw-count H5AD to create the executed
notebook and HTML. Blood reports may also plot the retained per-study AIFI L3
labels; no merged L3 prediction is created. Global neighbours are deliberately
not copied into the split artifacts.
During report execution, the notebook also computes an unintegrated UMAP from
the retained native PC scores for comparison; this embedding is not written
back to `analysis.h5ad`.

To analyze a subset, pass comma-separated slugs to either the production or test
target, for example:

```bash
make run-cell-type-analysis CELL_TYPES=cd14-monocyte,naive-cd4-t-cell
make run-cell-type-analysis CELL_TYPES=brain-astro,brain-oligo
make run-cell-type-analysis-test CELL_TYPES=cd14-monocyte,naive-cd4-t-cell
```

Every requested slug must occur in the selected input. Unknown or absent types
stop the workflow before per-type analysis starts, with the available slugs in
the error message; a mixed valid/invalid request also fails. Omitting `CELL_TYPES`
analyzes all available types. Direct Nextflow `--cell_types` selection also works
with existing splits or split/analysis pairs for rerendering. Rerender inputs
must have matching, unique slugs; unmatched paths cannot silently disappear in
a join. Selection cannot be combined with `--split_only`.

Sample-level abundance and fraction views are generated with the pseudobulk
DE reports, where cell counts are summed from the merged pseudobulk object.
The cell-type report retains local-cluster composition views, includes zero
fractions for eligible samples with no cells in a cluster, and excludes
samples below `cell_type_analysis.min_cluster_fraction_denominator_cells`.
Cluster-fraction plots show a pooled study-unadjusted linear trend and separate
per-study linear trends when each has at least two distinct ages.
Tissue-configured parent mappings define the denominator for DE abundance:
blood uses its AIFI L2-to-L1 mapping and brain uses its curated display groups
(excitatory neurons, inhibitory neurons, glia, vascular/support, and Other).
The descriptive expression-atlas group plots use the tissue-specific display
hierarchy in `config/frontend.json`, shared with the frontend; each group is the
unweighted mean of scaled expression across its member cell types. This does
not alter the DE abundance denominators.
The blood cell-type report records its configured parent in `report.json` and
the cell-type manifest. Split and analysis H5ADs do not carry a derived parent
column or per-sample abundance totals.

```bash
make run-cell-type-analysis
```

This downstream workflow discovers existing merged single-cell H5ADs for the
tissues represented by `STUDIES` under `OUTDIR`. Paths use tissue-qualified names
(`blood_single_cell_merged.h5ad` for blood and `brain_single_cell_merged.h5ad`
for brain).
When a per-type analysis or report fails, the merged-input workflow continues
with other types. The report index lists successful types and names failed
types; the cell-type manifest records whether each failure occurred during
analysis or report rendering. Nextflow logs contain the underlying error.

For a complete production run, `make run-all` executes the core workflow,
then dispatches differential expression, gene profiles, and cell-type analysis
for each tissue represented by the selected studies. It also runs detailed
profiles for the lowest-adjusted-p-value age-DE genes in each cell type and
tissue. The profiles are written under
`<outdir>/analysis/per_gene/<tissue>-<cell-type-slug>/<gene-slug>/`. Run
`make profile-top-age-genes TOP_AGE_GENE_COUNT=10` to override the tracked
`differential_expression.top_age_gene_count` setting (currently five) or to rerun
profiling from existing merged DE results and pseudobulk data. An unset, empty or
`auto` Make value uses the tracked setting.
The profile displays sample-level DESeq2 fitted means without connecting
samples with different covariates. Its exploratory childhood-to-adult table
compares the bins containing ages 5 and 25 with a 20-year projection of the
adult age coefficient; these come from different models and scales. Alongside
the categorical age-bin model, a separate OLS fit adds one common within-bin
slope for age minus the bin midpoint and reports residual correlations with
other genes. These exploratory models include eligible prenatal and juvenile
samples; the primary continuous-age DESeq2 fit remains adult-only.
If an exploratory model encounters a numerical fitting failure, the profile
retains successful models, records the failure in `fit_summary.json`, and marks
the profile and workflow summary partial. Input and configuration validation
and the primary DESeq2 fit remain fatal. Verification rejects partial profiles.
Cross-cell-type trajectories reuse the completed age-bin DE fits and sort
cell types by omnibus adjusted p-value. Their colors use the frontend's
tissue-specific hierarchy, adjusting duplicate colors within the plot. Blood
uses circles and brain uses squares; older trajectory artifacts without tissue
metadata use diamonds until regenerated.
The workflow is resumable. It uses the configured `STUDIES`, `OUTDIR`, and
`WORK_DIR` values. For test output, run `make run-test`
first, then `make run-cell-type-analysis-test` to consume the test merge under
`output/test/`. These cell-type test targets default to `output/test/`; an
explicit `OUTDIR` can select another output root.

The central HTML report index is written to `<outdir>/index.html`. It links
to the merged and per-study harmonization QC reports, integration benchmark,
combined cross-cell-type analysis, and per-type residual, DE, and age-clock
reports. Study QC reports are grouped by tissue, with all shards for a study
listed together. When present, the run manifest maps shard artifacts to studies
and limits QC links to its selected studies. If the tissue manifest records
a failed analysis or render, the index hides any older single-cell report for
that type while keeping available DE links. The warning remains until a new
manifest clears the failure. Standalone reports can still be discovered
without a cell-type manifest.
Age-clock entries include the merged method comparison and each method's report,
based on the clock manifest. Core, integration-benchmark, DE, cell-type, and
age-clock Make targets refresh it after publishing. To rebuild it manually
after moving or removing reports, run
`make render-report-index OUTDIR=<outdir>`.

The raw-count splits are published under `<outdir>/analysis/per_type/<cell-type-slug>/split.h5ad` so one
report can be rerun without re-splitting the merged H5AD:

```bash
make run-cell-type CELL_TYPE=cd14-monocyte
make run-cell-type-test CELL_TYPE=cd14-monocyte
make render-cell-type CELL_TYPE=cd14-monocyte
make render-cell-type-test CELL_TYPE=cd14-monocyte
make render-cell-type-reports
make render-cell-type-reports-test
```

Published outputs and the Nextflow work cache are managed directly in the
filesystem. Remove only the directories you intend to discard; production and
test artifacts live under separate output roots, while Nextflow's cache is
stored separately under the configured work directory.

The targeted test command deliberately does not build a core test merge or all
reports; it requires the corresponding split to already exist. It runs the
analysis and rendering stages for that one type. Create only the reusable splits
from an existing merge with `make split-cell-types-test`, or run `make run-test`
followed by `make run-cell-type-analysis-test` for all types. A targeted rerun
refreshes that type directory but not its `cell_type_manifest_<tissue>.json`; rerun the
all-type workflow before treating the published report set as a new
manifest-backed release. `cd14-monocyte` is the default targeted test type
because it is well represented in the bundled multi-study fixture.

For a report-only edit, `make render-cell-type[-test]` rerenders one type, while
`make render-cell-type-reports[-test]` rerenders every type. These targets
require the published splits and `analysis.h5ad` artifacts. They schedule only
report execution and overwrite the executed notebooks and HTML without
rerunning local PCA, Harmony integration, Leiden clustering, or marker ranking.
The report execution does calculate its comparison UMAP from saved native PCs.

Use `make check-cell-type-test-prerequisites CELL_TYPE=<slug>` before a
targeted test rerun when unsure whether its input exists. It prints the minimal
next command: create splits from the existing test merge, or create a fresh core
test merge and reports when that merge is absent. The production equivalent is
`make check-cell-type-prerequisites CELL_TYPE=<slug>`.

Each published type directory under `output/analysis/per_type/` contains its
raw-count `split.h5ad`, `analysis/analysis.h5ad`, HTML report, executed notebook,
and report tables. `cell_type_manifest_<tissue>.json` records the exact merged input,
configuration, reference-model checksums, analysis specification, completed
type reports, and any failed type and stage. A failed type does not prevent
other reports from being published: the manifest records partial status. An
ignored task failure can leave the workflow exit code at zero; strict
verification rejects the partial run. Each type marked complete must have all
required deliverables. Site export includes only types marked complete, so a
stale report for a failed type is not presented as part of the current release.
PC--age correlations in these reports are explicitly descriptive at the cell
level; use sample/subject-level pseudobulks or mixed models for inference.
The local neighbour graph, UMAP, and Leiden clustering use Harmony correction
by study; native (uncorrected) PCs remain the basis of the current PC--age
diagnostic. The integrated UMAPs also show study site and log10 RNA library
size (`total_counts`, the harmonized equivalent of `nCount_RNA`) as descriptive
diagnostics. This separation is deliberate but should be revisited before any
inferential downstream use, since integration can also alter age-associated
structure. Each report now shows one study-coloured UMAP from native PCs before
the existing Harmony-integrated UMAP plots. V(D)J genes matching
`processing.exclude_vdj_regex` are excluded from the local HVG/PCA input; the
report records the count excluded. HVGs use Scanpy's configured mean-dispersion
selection on normalized, log-transformed expression.

All Harmony calls in core harmonization, per-type analysis, and the optional
integration benchmark use the shared `processing.harmony` profile in
`config/pipeline.json`: `epsilon_harmony=0.0001` and
`max_iter_harmony=20`. The lower convergence tolerance permits additional
Harmony iterations before stopping, up to the configured cap. Harmony's
automatic diversity-penalty setting remains in effect. Integration metadata
records the tolerance and iteration cap used.

Harmonization and per-cell-type analysis use the same PCA preparation function,
`pbmc_pipeline.embedding.prepare_sparse_pca`; the selected HVG thresholds and
maximum PC count are set in `config/pipeline.json` under `processing.hvg` and
`processing.neighbors`. It selects mean-dispersion HVGs using the configured
minimum mean and dispersion cutoffs, without a maximum mean cutoff, and excludes
genes matching `processing.exclude_vdj_regex`
(case-insensitively), falls back to all non-V(D)J genes if fewer than two HVGs
remain, casts the selected matrix to float32, scales without centering to retain
sparsity, and runs ARPACK PCA with implicit centering. The PCA component count
is capped at `processing.neighbors.n_pcs` and at the dimensions available in the
selected matrix, so analysis does not compute PCs that the configured neighbor
graph will not use. Stage-specific embedding orchestration is in
`pbmc_pipeline.harmonize._compute_embedding` and
`pbmc_pipeline.cell_type.analyse_cell_type`; Harmony correction is shared via
`pbmc_pipeline.harmonize._harmony_integrate`.

Local embeddings are exploratory. The current eligibility threshold is 50 total
cells and does not require balanced study representation; small or highly
imbalanced types can yield visually structured UMAPs even after Harmony. In
particular, the configured 50-neighbour graph is relatively dense for rare
types. Inspect study-coloured UMAPs and per-study cluster composition before
interpreting local clusters as biological states.

Nextflow's `work/` directory is the cache for task intermediates. Published
outputs are copied to `output/`, including final reports, reusable cell-type
split H5ADs, and the derived per-type analysis H5ADs; do not use paths inside
`work/` as report inputs.

Workflow targets build their required content-tagged images automatically; use
`make images` only to build them without a run. For a production run whose
repository and task filesystem are separate, keep the repository readable by
Docker and choose external work/output locations:

```bash
make run NF_PROFILE=docker STUDIES=all \
  WORK_DIR=/path/to/run/work OUTDIR=/path/to/run/output
```

Nextflow stages declared inputs into the task directory. Keep the repository
readable to Nextflow and use a `WORK_DIR` that supports symbolic links.
