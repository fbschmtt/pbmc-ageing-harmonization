# Pseudobulk differential expression

[Documentation](../README.md)

## Sample inclusion across analyses

These rules reflect the code and current [production settings](../../config/pipeline.json).
Check the specific fit before comparing sample counts across reports. All rows
use study and sample identifiers and a finite age. Cell thresholds apply to
the selected type unless the row specifies a denominator.

| Analysis | Age in years | Cells and metadata | Study-specific exclusions | Genes |
|---|---|---|---|---|
| [DE](../../src/pbmc_pipeline/differential_expression.py) | ≥20 for adult fits. Developmental comparison includes ages 0 to <20. Adult trajectories also require age <90 and supported bins. | ≥10 cells, valid site and sex, positive total counts and usable counts over the fitted genes. Complete cases for selected terms. | Subject prefix and positive diagnosis | Measured within study, intersected across studies in each combined fit. |
| Brain Alzheimer contrast | >20 and <90, using the standard adult decade bins represented in the eligible samples. | Same core metadata and cell rules; complete cases for the age-bin and AD-status model. | Subject-prefix exclusions; studies with any reported Alzheimer status only. Within those studies, explicit positive status is AD and all other sample values are comparison. | Measured within study, intersected across included studies. |
| [Reference expression](../../src/pbmc_pipeline/reference_expression.py) | 20 to <30 | ≥10 cells and positive counts. Site and sex may be missing. | Subject prefix only | Measured per study. |
| [Age clocks](../../src/pbmc_pipeline/age_clock.py) | ≥20 | ≥10 cells and positive raw library size. Sex requirements depend on the method. | Subject prefix and positive diagnosis | Default feature selection uses the training studies in each fold. See [external scoring](age-clocks.md). |
| [Gene profiles](../../scripts/profile_gene.py) | ≥20 for continuous age. Exploratory age bins admit eligible negative prenatal ages in `-10-0` and juvenile samples below 20. | DE metadata and cell rules, without tissue-specific optional covariates. | Subject prefix and positive diagnosis | Genes measured in every study included in the fit. |
| [Abundance](#per-type-abundance-in-de-reports) | ≥20 for continuous age, 20 to <90 for age bins | ≥10 denominator cells. Zero cells of the target type are allowed. Complete cases for selected terms. | Reuses DE covariate choices without directly filtering by prefix or diagnosis. | Uses cell counts. |

The subject rule excludes `aida25` subjects starting with `LONZA`. An explicit
positive (`yes`, `positive`, `true` or `1`) in any configured Fullard diagnosis
field, or in Mathys23 `alzheimer_disease_status`, triggers the diagnosis
exclusion from standard DE and age-clock fits. Missing, negative and unassessed
entries alone do not. The separate brain Alzheimer contrast uses all otherwise
eligible samples from studies with reported Alzheimer status; explicit positives
are cases and all other sample values are the comparison group.
Harmonization retains these samples. [DE test mode](../development/testing.md#de-test-fixtures)
bypasses the minimum-cell cutoff for DE and reference expression.

## Reference expression

Each type's `differential_expression/` directory contains
`reference_expression_per_study.csv`, `reference_expression.csv` and
`reference_expression_metadata.json`. CPM uses the sum of measured counts per
sample. The combined summary averages study means of `log(CPM + 1)` equally
and transforms back to CPM. The CSVs give sample counts and, for the combined
summary, the number of contributing studies per gene. Reports and site export
reuse these unadjusted summaries.

### Gene universes

Merged pseudobulks contain the union of measured genes. The study availability
mask keeps outer-join zeros for unmeasured genes out of fits. The study-balanced
expression atlas uses the intersection across all studies.

## Covariate policy across analyses

The core DE design is `~ study_site + age + sex + log10_total_counts`. A
single remaining site needs no site term. Continuous columns are centered
within each fit for numerical stability. The depth term supplements DESeq2
size factors to address the age-associated depth pattern observed in naive
CD8 T cells. Combined tables include its coefficient.

| Fit | Adjustment and interpretation |
|---|---|
| Per-study DE | Add varying optional terms meeting the coverage threshold (95% by default). [Selection](../reference/analysis-settings.md#tissue-aware-covariates) precedes the type-specific cell cutoff. See `run_metadata.json` for counts and reasons. |
| Combined age DE | Use the core terms alone. The trajectory model replaces continuous age with bins. |
| Combined covariate-focused DE | Add one target at a time (blood BMI, CMV or smoking, brain PMI in hours). Use complete cases without the 95% threshold. Estimability is checked across the combined design. A contributing study can lack one exposure level, so inspect study counts. Smoking accepts only `yes` and `no`, with `no` as reference. |
| Juvenile versus adult | Share study-site intercepts and fit an age-group intercept and separate age slopes on either side of 20. Report both slopes and a direct Wald contrast for predicted age 25 versus 5 holding other terms fixed, with gene-wise adjustment per contrast. Rank-deficient designs are non-estimable. |
| Brain Alzheimer contrast | Fit an AD-versus-comparison status coefficient with shared study-site intercepts and the observed standard adult age-bin categories as adjustment terms. Explicit positive Alzheimer status is AD; all other eligible sample values in studies with reported status are comparison. Studies with no reported Alzheimer status are excluded. The report shows AD log2 fold changes, a volcano plot labeled with top genes by significance and effect size, a top 25 gene table and a scatter against the combined linear-age coefficient fitted on healthy adults. |
| Gene profiles | Use core adjustments for PyDESeq2 age and exploratory age bins. Study-specific slope and mixed models adjust for sex and depth. |
| Abundance | Reuse the per-study optional terms in [separate fraction models](#per-type-abundance-in-de-reports). |

## Trajectory reports

Trajectory summaries are produced at two scopes. Each tissue gets its own
report under `analysis/<tissue>/combined/trajectory/`; these reports summarize
that tissue's per-type age-bin fits and cluster Pearson residuals only across
matched samples from that tissue. The merged residual analysis also reports a
histogram of Euclidean distances across concatenated cell-type Pearson residual
profiles, the full sample distance matrix, and the 20 closest cross-study
sample pairs for checking possible donor overlap. Close pairs are candidates
for review, not confirmed duplicate donors; no distance threshold is used to
classify duplicates. The distances are unscaled and depend on the residual
features available in that tissue, so compare pair rankings within a tissue
rather than absolute distances across tissues. A global report under
`analysis/combined/trajectory/` compares tissue-qualified cell types across
blood and brain. It reports each type's own omnibus FDR and largest age-bin
effect without pooling tests across tissues. Global trajectory shape
clustering uses bins shared by eligible types, while residual clustering is
omitted because blood and brain do not have matched samples.

When both tissue pseudobulk merges are available, the global report also builds
the expression atlas and gene-availability accounting across all blood and
brain source studies. It uses each input's native cell-type label column and
qualifies cell-type names by tissue in the combined summaries. The Make target
`run-trajectory-reports` renders one report for each available tissue and adds
the global report when multiple tissue merges are available, then refreshes the
workspace report index. `run-cross-tissue-comparison` remains an alias. `run-de`
invokes report generation after fitting when at least one tissue merge is
available. `make verify` exercises the same command with synthetic blood and
brain pseudobulks, including the global report.

The atlas includes gene availability, count loss, expression maps, descriptive
technology contrasts and unique sample counts per technical batch within each
site. See [trajectory settings](../reference/analysis-settings.md#age-trajectory-settings)
for support rules and clustering.

## Per-type fits and diagnostics

`differential_expression.nf` discovers tissue-specific pseudobulk merges from
`STUDIES`. Each task subsets one label in memory from the same tissue H5AD.
The workflow allows up to 30 concurrent fits across tissues. The
`differential_expression` profile allocates one CPU per fit for PyDESeq2
and leaves memory and time to executor defaults.

Per-type reports show model status, up to 25 rows per fit sorted by adjusted
p-value, and the distribution of Cook's count replacements from the merged
adult model. Diagnostics reconstruct fitted means from final coefficients
and size factors after Cook's refitting.

For each merged age contrast, diagnostics run preranked enrichment against
the downloaded GO Biological Process 2023 collection. Genes are ranked by
signed Wald statistic when complete, otherwise by signed `−log10(p-value)`. Positive normalized enrichment scores indicate terms among
genes increasing with age and negative scores terms among genes decreasing with
age. The collapsible summary uses the native GSEA FDR q-value and shows each
term's leading-edge gene count plus the first twelve ranked leading-edge genes;
the complete untruncated list remains in the CSV.

The separate `ANALYSE_CELL_TYPE_DE_DIAGNOSTICS` task prepares abundance models,
trajectory/residual clustering, WGCNA and enrichment before report rendering.
It publishes `diagnostics.json` plus the existing diagnostic tables. The manifest
records input and artifact checksums, configuration, analysis code and dependency
versions; unchanged diagnostics can be reused when rerendering. The notebook
reads the prepared tables and does not fit these models or rewrite their results.
Direct `ageing-differential-expression-report --result-dir ...` invocations require
`--analysis-dir ...` from `ageing-de-diagnostics --result-dir ... --output-dir ... --config ...`.

### Residual WGCNA

Diagnostics use the fitted age-bin residual matrix for WGCNA. Reports show
soft-threshold and sample-connectivity diagnostics, eigengene structure,
covariate associations and hub genes.

Module GSEA ranks all selected network
genes by correlation with each module eigengene and tests GO Biological Process
2023 terms from the downloaded `input_data/go/` library. It publishes complete results as
`module_gsea.csv`, a hierarchy-aware specific-term summary, and a provenance
manifest recording the library and ontology files actually used. The summary uses the
native GSEA FDR q-value within each module and collapses a GO parent only when
a same-direction descendant has at least 0.5 leading-edge Jaccard overlap.
In blood, the strongest CMV- and smoking-associated modules are also plotted on
the residual UMAP and by observed yes/no/not-provided status. Brain reports use
the variable metadata covariates present in the brain harmonized observations;
they do not fit CMV or smoking models.
Brain reports show eligible module–covariate effect sizes and the top 20 hub
genes per module. Hub-gene rankings are calculated from module assignments and
eigengenes independently of covariate associations, so their availability does
not depend on CMV being recorded. The complete ranked hub-gene table remains in
`residual_wgcna/hub_genes.csv`.
Binary covariate heatmap values are
signed point-biserial correlations; multi-level categorical values are η², the
fraction of eigengene variance explained by category membership. These are
descriptive post-fit associations, not adjusted effects. These checks use
recorded covariates omitted from the residual model, which adjusts for age bins,
sex, study site, and depth.
The checks ask whether omitted traits remain associated with modules; they do
not assume that such effects are present. WGCNA color names are module IDs,
not biological classes. Grey is the special unassigned-gene label, so it is
excluded from module GSEA because those genes do not form a coherent module.
Module colors are assigned independently when a network is fit, so color names
are not stable across fits.
The tables are published beside the report under `residual_wgcna/`. To keep large networks readable, module-indexed
figures show at most the 25 largest modules and state when that limit applies;
the complete module-level tables remain available in that directory.

The current enrichment scope is GO Biological Process only. Molecular Function
and Cellular Component are not tested or combined into the reported FDR family.
The reusable runner accepts a caller-provided gene-set collection when a future
analysis needs one, and records that collection's content hash in its output
provenance.

## Published results

Per-type results and fit records live in
`analysis/per_type/<cell-type-slug>/differential_expression/`. Combined
results and manifests use `analysis/combined/differential_expression/` for
blood and `analysis/<tissue>/combined/differential_expression/` otherwise.
The manifest's `results_by_cell_type` lists each covariate's study and combined
result paths or an empty result set.

`make render-cell-type-reports` separately reads published splits and
single-cell analysis artifacts. It writes under the type's `analysis/`
directory and has no dependency on the DE manifest.

## Model status and partial results

Each cell type's `differential_expression/run_metadata.json` records the outcome
of every requested fit. Model statuses differ from Nextflow task statuses:

| Model status | Meaning |
|---|---|
| `complete` | The fit produced result tables for its requested contrasts. |
| `skipped` | The available data cannot support the model, for example after inclusion filters or because the design is rank deficient. The record gives a `reason`. |
| `failed` | Fitting raised an error, such as `LinAlgError: Singular matrix`. The record gives an `error`; it is not converted into an eligibility skip. |

A per-type task can complete successfully after recording one failed fit and
continuing its other models. Consequently, Nextflow's failed-task count is not
the number of failed DE models. Inspect both levels with:

```bash
make workflow-failures OUTDIR=output
```

The collector writes a manifest with model outcomes in its work directory.
By default, it then fails if any model failed or no model completed. Sibling
analyses and available per-type reports continue, and the workflow records
partial status; combined reporting cannot run without a successful collector.
Independent report-rendering failures also make the workflow partial.

To allow combined collection and reporting when at least one fit completes:

```bash
make run-de ALLOW_PARTIAL_RESULTS=true
```

The same option applies to `make run-all` and `make run-analysis`. Failed models
retain their errors, successful results are published, and both the DE manifest
and workflow summary remain `partial`. This option does not change inclusion
filters, model designs, or fitting rules. Collection still fails when no model
completes. Strict verification rejects partial results even when partial
collection is allowed. See [failure inspection](../development/orchestration.md#failure-isolation)
for archived summaries and Nextflow task-log commands.

## Per-type abundance in DE reports

Each per-type DE task writes an `abundance_input.tsv` with one row for every
sample observed in the merged pseudobulk input, including zero-count
sample/type combinations. Pseudobulk `n_cells` supplies the type numerator and
the retained-tissue and parent-compartment denominators. These reports therefore
do not require per-cell abundance columns in split H5ADs. The per-type DE
inclusion filter does not exclude zero-count abundance rows.

Blood uses `cell_type_analysis.l2_parent_l1` for parent compartments,
independently of `aifi_l1_majority`. Brain groups excitatory neurons,
inhibitory neurons, glia, vascular/support and Other, including predicted
Fullard subclasses in Catching.

Diagnostics fit study-specific OLS models using the optional terms selected by
per-study DE and complete observations for each design. Zero-cell observations
lack type-specific sequencing depth, so neither design uses it.

- [Continuous age](../../src/pbmc_pipeline/abundance.py) uses age and sex,
  with age effects per decade. Forest plots show effects and residual SDs
  in percentage points. The binomial bootstrap uses 1,000 replicates and seed
  0. For each sample it uses the fitted fraction clipped to `[0, 1]` and
  observed parent-cell count, then refits the same design in each replicate.
- [Age bins](../../src/pbmc_pipeline/fraction_age.py) use available varying site
  and sex for each denominator. Each study needs a supported 20 to <30
  reference bin and at least one other ten-year bin with at least
  `study_comparison_minimum_samples_per_bin` samples (currently five per bin).
  `fraction_age_bins.tsv` gives contrasts from zero at the reference, pointwise
  95% intervals and unadjusted p-values. `fraction_age_bins_metadata.json`
  records missing reference, insufficient support and rank-deficiency skips.
  The Composition tab adds the adjusted reference fraction to show absolute
  estimates. Arrows mark clipped intervals.

Denominator and bootstrap settings live under `differential_expression.abundance`
in `config/pipeline.json`. Shared covariate selection and status normalization
live in `pbmc_pipeline.covariates`. A new covariate still needs canonical metadata
mapping, numeric or categorical model handling, report labeling, and a planted
synthetic signal so the DE and fraction paths exercise it.

## Age-aligned residual graphs for Gephi

`make run-all`, `make run-analysis` and `make run-de` generate per-type graphs.
Each graph and its manifest are under
`analysis/per_type/<tissue-cell-type>/residual_graph/`. Inspect the aggregate
`analysis/residual_graphs/manifest.json` for skipped or failed types. To regenerate
all indexed graphs without running trajectory reports, use `make run-residual-graphs`.
Graph generation uses the per-type DE diagnostics and is independent of the
combined trajectory clustering and report status.

Genes are ranked by continuous-age adjusted p-value, truncated to the configured
top count, then filtered for significance and residual availability. An edge's
weight is `max(0, correlation × sign(age coefficient 1) × sign(age coefficient 2))`;
only positive weights meeting the configured cutoff are exported. Selected genes
without edges remain nodes. Raw correlation and the alignment factor are edge
attributes; age and available combined-model estimates, p-values and sample
counts are node attributes. [Graph settings](../reference/analysis-settings.md#residual-graph-settings)
are tracked in `config/pipeline.json`. `RESIDUAL_GRAPH_TOP_GENES`,
`RESIDUAL_GRAPH_MAX_PADJ` and `RESIDUAL_GRAPH_CUTOFF` override them for one
Make run; unset, empty or `auto` values use the config.

Import `residual_graph.gexf` into Gephi 0.9.3 or later. Nodes are colored blue
for negative age log2FC and red for positive, scaled to the largest absolute
effect; their size uses `log1p(baseMean)`. Edges are red for positive raw
correlation and blue for negative. The manifest records effective settings,
scales, excluded genes, counts and source checksums. These are exploratory
residual associations, not tests of gene interactions. Other model attributes
can use different samples and adjustments.

To export a single type using the locked local environment (`make install`):

```bash
.venv/bin/python -m pbmc_pipeline.residual_graph \
  output/analysis/per_type/blood-cd14-monocyte/differential_expression \
  output/experiments/residual-graphs/blood-cd14-monocyte
```

Each exporter automatically reads `age_trajectory_clusters.csv` from the type's
DE directory when present. Its cluster labels describe that type's trajectory
shapes; only eligible, significant age-bin profiles receive assignments. If the
diagnostic table is absent, graph generation still succeeds without those labels.
`--top-genes`, `--max-padj`, `--cutoff` and `--config` override the tracked
settings. A standalone export does not update the aggregate batch manifest.

### Opt-in cross-type residual graph

For one or more cell types in the same tissue, use their tissue-qualified IDs
from `analysis/per_type/manifests/<tissue>.json`:

```bash
make run-cross-type-residual-graph OUTDIR=output CROSS_GRAPH_TISSUE=blood \
  CROSS_GRAPH_TYPES=blood-cd14-monocyte,blood-naive-cd4-t-cell
```

This task is not automatic. By default it writes to
`output/analysis/residual_graphs/cross_type/`; set `CROSS_GRAPH_OUTPUT` to
retain separate exports. It selects genes separately for each type and
matches samples by exact `(study, sample)` pairs, using the intersection across
all requested types for **every** edge. Missing samples are not filled. Duplicate
identities or fewer than `CROSS_GRAPH_MIN_SAMPLES` common samples stop the
export; `auto` uses the configured minimum. The minimum is a computational
guard, not a recommended inferential sample size.

Each node is a distinct cell-type/gene pair. The graph uses shared color and size
scales across types; edges are labeled `within_type` or `cross_type` and carry
sample and study counts. It uses the same selection and cutoff overrides as the
per-type export. The manifest records overlap by study and source checksums.
Each node also gets `age_trajectory_cluster__<type-id>` attributes for its gene
from every requested type with an available assignment, including when that
gene was not selected as a node in that type. These per-type cluster labels are
independent and cannot be compared as shared cluster IDs. Memory for the dense
correlation matrix grows quadratically with the total number of selected genes.
Separately fitted models, shared donors and technical effects can influence
cross-type correlations.
