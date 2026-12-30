# Harmonization and annotation

[Documentation](../README.md)

Configuration-driven processing of human blood and brain ageing scRNA-seq
studies. It produces one harmonized H5AD per input file or shard, sample-level
pseudobulks, and separate blood and brain pseudobulk matrices. `make run` also
creates an optional raw-count single-cell merge for each selected tissue by
default; set `MERGE_SINGLE_CELL=false` to skip it. Full analysis runs create
the merges required by their downstream branches. The optional integration
benchmark runs configured methods for each tissue with a merged single-cell
input.

Study-specific inputs and adapter dependencies live in `config/studies.json`;
the tracked `config/studies.schema.json` and
`config/input_sources.schema.json` enforce their document structures before a
workflow starts. Explicit adapters under `src/pbmc_pipeline/studies/` own
source-specific joins and reshaping. The output metadata contract lives in
`config/harmonized_obs_schema.json`. See the [architecture reference](../reference/architecture.md)
for the component boundaries.

See the [input catalog](../inputs/files.md) for the complete list of external expression files,
supplementary metadata, CellTypist models, expected paths, and checksums.


## Data flow

```mermaid
flowchart TD
    inputs["Study expression data and metadata"] -->|"Convert RDS when needed"| prep["Prepare canonical metadata<br/>and source metadata audit sidecar"]
    prep --> harmonize["Harmonize each study<br/>raw counts and tissue-specific labels"]
    harmonize --> studyqc["Study QC reports"]
    harmonize --> pb["Sample × configured cell-type pseudobulks<br/>per shard"]
    pb --> mergedpb["Separate blood and brain pseudobulk merges"]
    mergedpb --> mergeqc["Merged QC report"]
    mergedpb --> de["Per-study and merged DE models"]
    de --> dereports["Per-type DE, within-tissue and global trajectory reports"]
    de --> profiles["Focused gene profiles"]
    mergedpb --> profiles
    mergedpb --> clocks["Optional age clocks"]
    harmonize -->|"optional merge per tissue"| cells["Merged raw-count single cells"]
    cells --> benchmark["Optional integration benchmark<br/>UMAPs, labels and graph metrics"]
    cells --> split["Split by each tissue's configured canonical label"]
    split --> analysis["Per-type single-cell analysis and reports"]
    dereports --> site["Optional Tissue Ageing Explorer export"]
    studyqc --> site
```

The core workflow publishes harmonized data and QC under
`output/harmonization/`. Downstream analyses are published under
`output/analysis/`, including `per_type/`, `combined/`, and `per_gene/`.
The single-cell merge, integration benchmark, age clocks, and downstream
analyses can also be run separately; see the target table below.

All immutable local inputs belong under `input_data/`. Generated conversions,
reports, and harmonized outputs are kept outside it and ignored by Git.
Pipeline-wide GO enrichment inputs in `input_data/go/` and study-specific
inputs remain under `input_data/`.

Per-cell preparation artifacts are generated under
`<outdir>/harmonization/prepared/`; they are reproducible from the expression
object plus the declared study dependencies.
Each study also publishes `<study>.source_obs.csv.gz`, the retained source
observation metadata keyed by `cell_id`. Adapters may join sample- or
individual-level source tables before writing this sidecar so both the original
metadata and its canonical mappings remain auditable. The harmonized H5AD
continues to expose only the canonical metadata schema.

### Sample selection gate

Current downstream models treat pseudobulk rows as independent observations,
so ingestion must retain at most one sample per donor. Study adapters apply any
source-backed selection before writing harmonized cells; the pseudobulk stage
checks the resulting one-to-one sample/subject mapping and fails if it is
violated. Terekhova23 keeps each donor's earliest available visit and filters
cells to that visit's `Tube_id`. Rohani26 keeps the BioSampleID with the most
cells per donor; ties go to the alphabetically first BioSampleID. Its paper
describes same-experiment suffixes as technical replicates and other repeat
captures as replicates from the same donor, with capture dates helping
distinguish them. Since the sample is preserved postmortem brain tissue, age
does not change between capture dates. We therefore use cell count as a simple
proxy for capture quality and retain one donor sample for DE and residual
calculations. Table S2 lists 147 GEX BioSampleIDs across 115 donors; 28 donors
have multiple BioSampleIDs (25 with two, two with three, and one with four).
The local 2,000-cell input metadata covers 137 of those BioSampleIDs. Do not
pass repeated samples from one donor downstream as independent observations;
adding repeated measures requires a donor-aware analysis design.

### Annotation semantics

`annotation_references` in `config/pipeline.json` describes either existing
model files (via keys in `models`) or a trainable reference study and its
expression files, label column, feature mapping, training-cell cap, and seed.
References declare their tissue, label prefix, and `canonical_prediction`; a
study cannot select a reference from another tissue. A reference can retain
several model predictions, but the selected prediction is copied into the
shared `harmonized_celltype` column used by downstream workflows. Blood keeps
the AIFI L1, L2, and L3 predictions and selects L2 as canonical. The brain
reference trains one model on the Fullard subclass labels, which are canonical
for brain. Original study-provided labels remain in `study_celltype`. The brain reference uses the three Fullard
shards and `subclass` labels. It samples evenly across the files, processes
them one at a time, and caps training at 100,000 cells. CellTypist feature
selection retains up to 100 genes per class and trains with `with_mean=True`.
This cap applies to model training; each shard is still harmonized in full.

Both tissues use the shared core workflow. `make run STUDIES=fullard26,catching26,mathys23,rohani26`
selects the configured brain studies; `make run` selects all available studies.
Fullard shards are checked for overlapping sample/cell identities and matching
repaired gene universes before annotation. QC and harmonized files remain per
shard, while their pseudobulks join other brain studies in the brain merge.
Both tissues use `harmonized_celltype` for pseudobulk grouping and downstream
cell-type analysis. Model-specific predictions such as `aifi_l1_majority` and
`aifi_l3_majority` remain available for diagnostics. DE runs by tissue over
available pseudobulk merges; selection and output paths are documented in the
[differential-expression guide](differential-expression.md).

Brain diagnosis fields are retained during preparation and harmonization.
Perez22 instead excludes source SLE cells during preparation. At brain DE
inclusion, Fullard samples are excluded when any configured
diagnosis field is explicitly positive, and Mathys23 samples are excluded when
`alzheimer_disease_status` is positive. Negative, missing, and unassessed
statuses remain eligible. Catching and Rohani26 have no harmonized disease
status, so their samples remain eligible. Diagnosis metadata remains available
for disease-focused models. Fullard's putative 10x run assignment was not
reliable enough to use as a canonical batch field. The local 5,000-cell source
copies are development subsets, not production data.

Generate brain development fixtures with
`make test-data STUDIES=fullard26,catching26,mathys23,rohani26`, then exercise
the shared workflow with
`make run-test STUDIES=fullard26,catching26,mathys23,rohani26`.
`make test-workflow CHECKS=shards`
checks that overlapping samples, duplicate cells and incompatible gene sets
block fan-out. `make run-multi-tissue-test` combines blood and brain
harmonization with the two tissue-specific DE label paths. Test workflows start
fresh; production `make run` remains resumable.

For blood, the separately retained AIFI-L2 prediction is `aifi_l2_majority`,
while both blood and brain group by `harmonized_celltype`. The site
exporter places blood and brain per-cell-type results in a shared directory,
records tissue on each exported cell type, and keeps same-named cell types
separate in the frontend hierarchy and profile lookup.
Cell-type output directories use tissue-prefixed slugs such as
`blood-cd14-monocyte` and `brain-astro`; the canonical label values themselves
remain the model's cell-type names. The optional integration benchmark produces
method-specific diagnostic labels; these do not replace the canonical
per-study `harmonized_celltype` labels.
