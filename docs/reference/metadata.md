# Sample and metadata semantics

[Documentation](../README.md)

`subject` is a biological individual. `sample` is one biological specimen and
the unit aggregated into `sample × harmonized_celltype` pseudobulks for both
tissues. Ingestion must select at most one sample per donor. Shard validation
and pseudobulk fail before aggregation if a donor has multiple sample IDs or a
sample maps to multiple donors. Terekhova23 applies this gate by retaining each donor's
earliest available visit. If a future analysis includes repeated specimens per
donor, it needs an explicit donor-aware DE design before the gate is relaxed;
those specimens must not be treated as independent donors.
`batch_single_cell` records the lowest available technical grouping above
samples that can be assigned consistently: each sample maps to
one value, and a useful grouping is shared by multiple samples. Examples
include multiplexed 10x processing runs and processing batches. A sample may
not map to multiple technical batches. If a source value is missing or
ambiguous for a sample, that sample receives a sample-specific fallback. If a
source only provides one study-wide value or a unique value per sample,
samples are used as their own batches so the field does not simply mirror the
study. The preparation report records how many batch groups and sample-specific
fallbacks were written. Study prefixes keep source technical-batch IDs distinct
in merged data; this applies to `batch_single_cell`, while harmonized covariate
names remain shared across studies. This field describes technical correlation
groups; it never defines a pseudobulk. Missing string metadata in other fields is written as
`not_provided`; missing numeric metadata is `NaN`.

Canonical metadata names do not guarantee identical source definitions:
`genetic_ancestry` records an ancestry label inferred from genetic data when
available, while `ethnicity`/`ethnicity_fine` retain reported or source-coded
population labels and may represent self-reported ancestry or race depending on
the study. These are provenance fields, not interchangeable categories.
`pmi` is post-mortem interval in hours. Missing values use the standard numeric
or string missing representation. Fullard does not provide PMI in its supplied
H5AD observations.

Fullard's composite `obs.disease` is retained as `diagnosis_summary`. Its ten
separate evaluation fields are `alzheimer_disease_status`,
`lewy_body_dementia_status`, `frontotemporal_dementia_status`,
`tauopathy_status`, `vascular_disease_status`,
`atherosclerotic_cardiovascular_disease_status`, `schizophrenia_status`,
`bipolar_disorder_status`, `parkinson_disease_status`, and
`tardive_dyskinesia_status`. The summary contains additional conditions and
does not fully determine the yes/no/not-evaluated status fields, so both forms
are retained. These differ from the broader canonical `disease_status` field.

Fullard `development_stage` labels with an exact year or month are converted
to years as reported. The open-ended `80 year-old and over stage` label is
assigned an inferred age proxy of 85 years so this open-ended age-grouped
category remains usable in age analyses. This value is not a reported donor
age. Other unrecognized or unknown age labels remain missing. Exact ages above
80 are retained as supplied; there is no ingestion cap at 80. The configured
strict analysis cutoff excludes ages of 90 years or older from trajectory
fitting (see [analysis settings](analysis-settings.md#age-trajectory-settings)).

`study_celltype` preserves the highest-resolution published or author-provided
cell-type annotation available per cell. An unsupervised cluster is not used
merely because it has more values. The selected fields below are source labels
for audit and reporting. Cross-study analyses use `harmonized_celltype`, the
canonical prediction selected for that study's tissue-specific annotation
reference. Blood uses the AIFI L2 prediction; brain uses the Fullard-trained
subclass prediction. Other retained model predictions remain separate columns.

Every harmonized and merged H5AD also contains `obs.study_doi`. It is a
categorical per-cell DOI drawn from the required `publication_doi` study
configuration field; it is intentionally not duplicated in `uns`.

| Study | `study_celltype` source | Selection basis |
|---|---|---|
| AIDA25 | `Annotation_Level4` | Highest level of the published AIDA hierarchy. |
| AIFI | `AIFI_L3` | Highest AIFI level supplied in the source H5AD. |
| CIMA | `cell_type_l4` | Highest CIMA hierarchy level. |
| Fachrul26 | `cell_type` | One-to-one with `author_cell_type`; no finer author annotation is supplied. |
| Nehar-Belaid26 | `LS_L4` | Highest published LS hierarchy level. |
| OneK1K | `cell_type` | One-to-one with the supplied `predicted.celltype.l2`; no finer level is supplied. |
| Perez22 | `cell_type` | One-to-one with `author_cell_type`; no finer author annotation is supplied. |
| Terekhova23 | `Cluster_names` | Only supplied per-cell type-label field. |
| Terekhova26 | `author_celltype` | Highest author label; identical to `annotation`. |
| Wang25 | `secondary_type` | Finer of the supplied `primary_type`/`secondary_type` fields. |
| Fullard26 | `subtype` | Finest supplied native cell-type label. `subclass` is used to train the brain CellTypist reference. |
| Catching26 | `cell_type` | Native source label retained for audit; Fullard-trained subclass predictions are used for harmonized brain labels. |
| Mathys23 | `Cell_Type` | Native Mathys cell-type annotation; `Major_Cell_Type` remains in the source observation audit. |
| Rohani26 | `celltype_v2` | Native BrainVar cell-type annotation; alternate labels and clustering/QC fields remain in the source observation audit. |

Fullard's paper reports multiplexed pools, but the supplied CELLxGENE shards do
not include pool identifiers. The sample-specific fallback is therefore not a
reconstruction of the actual processing batches. The paper points to the
[PsychAD data on Synapse](https://www.synapse.org/Synapse:syn60084804/wiki/628473)
for the original sample metadata, subject to access approval; any pool mapping
would need to be verified against the retained cells and sample-nesting rule.

| Study          | Reference DOI                                                                | Subject                     | Sample                        | Technical batch                  | Notes                                                                                                                                                                                                                                                                                                                                                                                                                                  |
| -------------- | ---------------------------------------------------------------------------- | --------------------------- | ----------------------------- | -------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Fullard26      | [10.1038/s41597-025-04687-5](https://doi.org/10.1038/s41597-025-04687-5)     | `donor_id`                  | `donor_id`                    | sample-specific fallback         | The three CELLxGENE H5AD shards provide runtime metadata. All cells in the development downsample report `10X3'v3` in `obs.assay`; the paper reports STARsolo, and personal communication confirms intronic reads are included. Finest native `subtype` is `study_celltype`; source `disease` is retained as the multi-condition `diagnosis_summary`, with ten separately evaluated disease-status fields under shared, descriptive names. Source ancestry is canonicalized as `genetic_ancestry`. `Source` H/R/M maps to the NIMH Human Brain Collection Core (HBCC), Rush Alzheimer's Disease Center (RADC), and Mount Sinai NIH Brain Bank and Tissue Repository (MSSM), respectively, with the `fullard26_` prefix; age comes from exact year/month `development_stage` labels. Fullard does not supply PMI in the H5AD observations. |
| Catching26     | [10.1016/j.celrep.2026.117110](https://doi.org/10.1016/j.celrep.2026.117110) | `SampleID`                  | `SampleID`                    | `batch` with sample fallback     | The study used single-nucleus Multiome (RNA + ATAC); the supplied `final_rna_data.h5ad` contains its RNA modality. Processing used Cell Ranger ARC 2.0.2; intronic reads are inferred included because ARC 2.0's default transcriptome mode includes intronic alignments ([10x ARC 2.0 metrics](https://www.10xgenomics.com/support/software/cell-ranger-arc/2.0/analysis/metrics)). Native `cell_type` is `study_celltype`; PMI is canonicalized as `pmi` in source hours. `study_site` combines `cohort` and `Brain_bank` with the `catching26_` prefix, for example `catching26_NABEC_SH`; the source cohort is not retained separately. The brain-bank groups are HBCC, Sun Health (`SH`), Kentucky ADRC (`UKY`), and University of Maryland (`UMARY`). `Ancestry` maps to `genetic_ancestry`. Doublet score, ribosomal-read fraction, and `leiden_2` are dropped. |
| Mathys23       | [10.1016/j.cell.2023.08.039](https://doi.org/10.1016/j.cell.2023.08.039) | `Individual` | `Individual` | `Batch` | Paper methods report 10x Chromium 3′ v3 snRNA-seq, Cell Ranger 3.0.2, GRCh38, frozen postmortem tissue, and pre-mRNA counting to capture intronic reads. Cell labels and sequencing/QC fields come from `meta.tsv`; deidentified `individual_metadata_deidentified.tsv` joins by subject and supplies age bin, sex, PMI, race, and AD pathology. Age bins use their midpoint; 90+ uses an inferred 95-year proxy. AD pathology-positive donors are excluded from healthy-age DE fits; no diagnosis filtering occurs during ingestion. |
| Rohani26       | [10.64898/2026.11.15.766341](https://doi.org/10.64898/2026.11.15.766341) | Table S2 `SubjectID` | Selected `library` / Table S2 `BioSampleID` | `batch` | Table S2 maps GEX `BioSampleID`s to donor `SubjectID`; the BioSampleID with the largest number of input cells is retained per donor, with alphabetically first BioSampleID breaking ties. The paper describes technical replicates and repeat captures from the same donor, with capture dates distinguishing cases; one capture per donor avoids treating repeats as independent age observations. Table S1 supplies donor covariates. `SexForAnalysis` maps validated XX/XY to female/male, `AncestryPCA` to genetic ancestry, and `AncestryReported` best-effort to shared ethnicity fields. PMI is in hours. Paper methods report single-nucleus Multiome, Cell Ranger 6.0.1, intronic reads included, and GRCh38. Table S1 age/units are checked against cell metadata; PCW is converted to years relative to birth at 38 PCW. Donor metadata, source QC, alternate labels, batch, and clustering fields remain in the retained source audit. |
| AIDA25         | [10.1016/j.cell.2025.02.017](https://doi.org/10.1016/j.cell.2025.02.017)     | country-qualified `donor_id` | country-qualified donor ID    | supplementary experimental batch | Source `donor_id` is not globally unique across countries, so sample and subject IDs both include country. Source `obs.assay` reports 10x 5′ v2. Lonza controls remain in harmonized and pseudobulk data for calibration, but are excluded from DE by their preserved `LONZA` subject prefix. Repeated donor-country records are deduplicated in the supplementary metadata join and their batch is marked unclear. BMI uses the supplementary donor metadata. |
| AIFI           | [10.1038/s41586-025-09686-5](https://doi.org/10.1038/s41586-025-09686-5)     | specimen GUID prefix        | specimen GUID                 | `pool_id` (`aifi_` prefix)       | The configured Immune Health Atlas reference has one sample per donor. Each `pool_id` combines hashed samples and is distributed across chips and wells; a sample maps to one pool, while it can span wells. We use this lowest shared grouping for technical batch. A broader `batch_id` groups the processing occasion (up to 24 samples across multiple pools), not an exact timestamp; when the same aliquots are processed for scRNA-seq and flow cytometry on the same day, they share a Batch ID. The source fixture confirms one pool per specimen and multiple specimens per pool. Although the source includes `sample.visitName`, it is not retained as a separate harmonized timepoint field. The source H5AD has no assay field. ([AIFI pipeline](https://apps.allenimmunology.org/aifi/pipelines/multiplexed-scrna-seq/)) |
| CIMA           | [10.1126/science.adt3130](https://doi.org/10.1126/science.adt3130)           | `obs.sample`                | `obs.sample`                  | `obs.RNA_experiment`             | The H5AD embeds the retained sample and experiment fields; `RNA_experiment` groups samples by date-coded RNA processing experiment, while `library` can vary within a sample. Each of the 408 retained sample IDs maps to exactly one of 51 RNA experiment groups in local metadata. The separately supplied metadata table is deliberately not a workflow input. Native `cell_type_l4` (70 labels) is retained as the per-study label. Paper methods report DNBelab C Series, STAR v2.7.2b, GRCh38, and exclusion of intronic reads; no demultiplexing method is described, so `none` is inferred. Frozen status is not reported.                                                            |
| OneK1K         | [10.1126/science.abf3041](https://doi.org/10.1126/science.abf3041)           | `donor_id`                  | `donor_id`                    | `pool_number`                    | Donors are the biological sample-level replicates. `pool_number` records the multiplexed 10x processing pool, which contains cells from multiple donors, and is retained as a technical batch. The source has no separate specimen or timepoint field.                                                                                                                                                                                   |
| Terekhova23    | [10.1016/j.immuni.2023.10.013](https://doi.org/10.1016/j.immuni.2023.10.013) | `Donor_id`                  | first-visit `Tube_id`          | barcode-derived batch            | The source is longitudinal (317 sample visits from 166 people), but this project keeps only each donor's earliest available visit. That leaves one selected tube/sample per donor for pseudobulk; later-visit cells are excluded. The cell-to-tube lookup is needed to select eligible cells and join visit metadata. Tubes spanning multiple barcode-derived batches receive sample-specific batch fallbacks. The paper explicitly reports frozen input material. |
| Terekhova26    | [10.1016/j.immuni.2026.09.012](https://doi.org/10.1016/j.immuni.2026.09.012) | `obs.donor_id`              | `obs.donor_id`                | `obs.Pool`                       | The supplied author-reannotated KCL H5AD embeds all runtime metadata. Native `author_celltype` (59 labels) is retained as the per-study label. Genetic demultiplexing (`souporcell_donor`) is paired with HTO antibodies that map genotypes to samples. Paper methods report cryopreserved/thawed PBMCs, Cell Ranger multi v9.0.1, and GRCh38-2020-A; intronic reads are inferred included from the Cell Ranger v6+ default arguments. |
| Wang25         | [10.1038/s41590-024-02059-6](https://doi.org/10.1038/s41590-024-02059-6)     | `Sample ID`                 | `Sample ID`                   | sample-specific fallback        | No separate donor or technical-batch identifier has yet been recovered, so each sample is its own batch. Fresh/frozen status is not provided in the paper or supplementary metadata; the author was contacted but did not respond.                                                                                                                                                                                                                           |
| Nehar-Belaid26 | [10.1038/s41467-026-73729-2](https://doi.org/10.1038/s41467-026-73729-2)     | Supplementary Data 1a `IDs` | Supplementary Data 1a `Names` | Supplementary Data 1a `runs_10x` | Reads the supplied GEO raw 10x tar directly (without extraction); `JB` subject IDs parsed from member names join to Supplementary Data 1a `IDs`, which supplies sample IDs and donor metadata. Published labels transfer only on a unique sample ID plus normalized barcode-sequence match.                                                                                                                                            |
| Fachrul26      | [10.64898/2026.02.15.704933](https://doi.org/10.64898/2026.02.15.704933)     | `donor_id`                  | `sample_id`                   | `library_id`                     | Paper methods state PBMCs were cryopreserved and thawed; this takes precedence over the conflicting CELLxGENE `obs.sample_preservation_method=fresh`.                                                                                                                                                                                                                                                                                  |
| Perez22        | [10.1126/science.abf1970](https://doi.org/10.1126/science.abf1970)           | `donor_id`                  | `sample_uuid`                 | `library_uuid`                   | Paper reports USA frozen PBMCs processed with 10x 3' v2 and Cell Ranger (version unspecified); intronic-read handling is not reported. Uses embedded H5AD metadata; `feature_name` supplies gene symbols. `obs.disease` is normalized and only `normal`/healthy cells are retained; embedded SLE cells are excluded before harmonization.                                                                                                  |

Reproducible local intermediates are collected under `cache/` for RDS-to-H5AD
conversions. Downsampled smoke-test fixtures are generated under the ignored
`test_data/` directory.
