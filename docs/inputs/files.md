# External input files

[Documentation](../README.md)

The pipeline source does not redistribute expression data, supplementary study
metadata, or trained CellTypist models. This catalog describes the inputs
required for production runs; it does not guarantee that a development checkout
contains the complete source files. Paths are relative to the repository root.

The current development workspace keeps downsampled expression H5ADs under
their configured `input_data/` paths to exercise the study adapters without
storing the multi-gigabyte production sources. Those workspace copies range
from 200 to 5,000 cells. The full-file sizes in this catalog refer to the
published sources, not the local development copies. The generated 200-cell
Nextflow fixtures under `test_data/` are a separate layer of test data.

Integrity metadata is recorded where it is known. Acquisition is strictly
opt-in: only the explicit downloader commands described in the
[acquisition guide](README.md#download-inputs) retrieve public files. They never run as
part of installation, testing, or analysis, and they warn when pending sources
may be large. The best-effort downloader reads `config/input_sources.json`,
checks a SHA-256 where recorded, checks an expected byte size where recorded,
and reports manual-only sources. Some full published H5ADs are large; entries
explicitly marked as accepting a local subset retain the published full-file
size as download documentation. Such a local development subset is reported as
`local_subset` by the normal downloader and rejected by strict preflight. It
must not be used for production analysis. Development workspaces may also have
subsamples at configured production paths when a source has no recorded size or
checksum; for those files, presence alone does not establish that the full
source was downloaded. The local Terekhova23 expression file is one such
development subsample. To deliberately replace existing files, pass
`DOWNLOAD_FORCE=true` to the Make target.

## Expression data

| Study | Required path | Role and source | SHA-256 / expected size |
|---|---|---|---|
| Fullard26 | `input_data/fullard26/524a8acc-37e5-44fe-aae9-e9a50e07ed24.h5ad` | [CELLxGENE PsychAD](https://cellxgene.cziscience.com/collections/84ce6837-548d-4a1f-919f-0bc0d9a3952f); H source | 14,150,652,636 bytes |
| Fullard26 | `input_data/fullard26/e1fd8b32-0855-4ab2-b1c4-3e9dae6fd3b2.h5ad` | CELLxGENE PsychAD; R source | 6,282,532,559 bytes |
| Fullard26 | `input_data/fullard26/83bb53d2-7eb5-44e1-997e-4875050e104a.h5ad` | CELLxGENE PsychAD; M source | 36,092,670,231 bytes |
| Catching26 | `input_data/catching26/final_rna_data.h5ad` | [Zenodo RNA matrix](https://zenodo.org/records/18394349) | 18,439,154,935 bytes |
| Mathys23 | `input_data/mathys23/ad430_matrix.mtx.gz` plus matching barcode, feature, and metadata files | [AD/Aging Brain Atlas](https://cells.ucsc.edu/?ds=ad-aging-brain+ad-aging-brain); direct files from the UCSC Cell Browser | Local development subset |
| Rohani26 | `input_data/rohani26/matrix.mtx.gz` plus matching barcode, feature, and metadata files | [BrainVar all-cells RNA](https://cells.ucsc.edu/?ds=brainvar+rna); direct files from the UCSC Cell Browser | Local development subset |
| AIDA25 | `input_data/aida25/3a8a77a6-f069-479c-a2c1-252feafd0106.h5ad` | [CELLxGENE AIDA Phase 1 Data Freeze v2](https://cellxgene.cziscience.com/collections/ced320a1-29f3-47c1-a735-513c7084d508), raw-count H5AD | 14,266,895,920 bytes expected |
| AIFI | `input_data/aifi/human_immune_health_atlas_full.h5ad` | [Allen Institute Immune Health Atlas download](https://apps.allenimmunology.org/aifi/resources/imm-health-atlas/downloads/scrna/), H5AD | 42,826,405,062 bytes expected |
| CIMA | `input_data/CIMA/CIMA_RNA_6484974cells_36326genes_compressed.h5ad` | [TrueBlood CIMA resource](https://db.cngb.org/trueblood/cima/resource), directly downloadable scRNA-seq H5AD; raw counts are in `layers["counts"]` and required metadata is embedded in `obs` | 47,611,600,946 bytes published full-file size; the local 2,000-cell subset is intentionally accepted |
| Fachrul26 | `input_data/fachrul26/6a322de5-4cc6-43f5-b35d-6f0c246fb297.h5ad` | [CELLxGENE dataset](https://cellxgene.cziscience.com/collections/d1e0e64d-6d2a-4a3e-b7f4-43ed909a9d9c), raw-count H5AD with embedded observation metadata | 3,855,510,491 bytes expected |
| Nehar-Belaid26 | `input_data/nehar_belaid26/GSE233321_RAW.tar` | [Direct GEO RAW archive](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233321/suppl/GSE233321_RAW.tar); 10x members are read directly from tar | 48,473,344,000 bytes expected |
| Nehar-Belaid26 | `input_data/nehar_belaid26/GSE233321_all_PBMCs.h5ad` | [GEO label H5AD](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE233321); labels transfer only on unique `obs.sample_id` plus normalized barcode-sequence matches | 12,465,445,446 bytes expected |
| OneK1K | `input_data/onek1k/81d84489-bff9-4fb6-b0ee-78348126eada.h5ad` | [CELLxGENE OneK1K dataset](https://cellxgene.cziscience.com/collections/dde06e0f-ab3b-46be-96a2-a8082383c4a1), raw-count H5AD | 4,436,424,475 bytes expected |
| Perez22 | `input_data/perez22/c55dc602-d168-4d15-acc1-5de4f2f5d551.h5ad` | [CELLxGENE dataset](https://cellxgene.cziscience.com/collections/436154da-bcf1-4130-9c8b-120ff9a888f2), raw-count H5AD with embedded observation metadata | 12,218,105,530 bytes expected |
| Terekhova23 | `input_data/terekhova23/pbmc_gex_raw_with_var_obs.h5ad` | [Synapse source archive (`syn56693935.1`)](https://www.synapse.org/Synapse:syn56693935.1); download and extract the H5AD manually after satisfying any login/access terms | Full-file size and SHA-256 not recorded |
| Terekhova26 | `input_data/terekhova26/KCL_reannotated.h5ad` | Gated author-reannotated KCL H5AD; [EGA catalogue](https://www.ega-archive.org/datasets/EGAD50000003136) documents the underlying source study. Raw counts are in `.raw`; required runtime metadata is embedded in `obs`. | 793,806,465,248 bytes published full-file size; the local 2,000-cell subset is intentionally accepted |
| Wang25 | `input_data/wang25/scRNA-seqProcessedLabelledObject.rds` | [Synapse entity syn61609846](https://www.synapse.org/Synapse:syn61609846), the published processed Seurat RDS; requires a Synapse login and is converted by `scripts/convert_rds.R` | Not yet recorded |

The Nehar-Belaid raw tar contains libraries with inconsistent feature-ID
inventories. In the production inventory checked on 2026-12-05, 63 libraries had
32,738 IDs and 32 had 33,538. The reader retains only IDs present in every
library and logs the aggregate raw-count loss and fraction. The local
development tar contains two libraries from the 33,538-ID group; it does not
cover the mixed-universe case on its own.

The Wang RDS conversion produces
`cache/converted/scRNA-seqProcessedLabelledObject.h5ad`. This is a generated
intermediate, not an external input.

The Terekhova23 H5AD currently in the development workspace is a 200-cell
subsample (`200 × 36,601`), not the complete study expression object. Its source
is a manual-only Synapse archive and this project has no full-file size or
checksum recorded for it, so even strict input preflight cannot identify a
smaller file from its presence alone. This is one case where a local development
copy can appear present without proving that the complete source was acquired.

## Supplementary metadata

| Study | Required path | Role | SHA-256 |
|---|---|---|---|
| Mathys23 | `input_data/mathys23/individual_metadata_deidentified.tsv` | [Deidentified individual-level ROSMAP metadata](https://personal.broadinstitute.org/cboix/ad427_data/Data/Metadata/individual_metadata_deidentified.tsv), linked by the source README; supplies sex, binned age, PMI, race, and AD pathology | SHA-256 recorded in the input manifest |
| Rohani26 | `input_data/rohani26/media-6.xlsx` | [biorxiv supplementary workbook](https://www.biorxiv.org/content/biorxiv/early/2026/11/17/2026.11.15.766341/DC6/embed/media-6.xlsx?download=true); Table S1 supplies donor metadata, Table S2 maps GEX BioSampleID to SubjectID. Browser download is required because the endpoint returns HTTP 403 to the downloader. | SHA-256 and expected size recorded in the input manifest |
| AIDA25 | `input_data/aida25/mmc1.xlsx` | [Supplementary Table 1 attachment](https://www.cell.com/cms/10.1016/j.cell.2025.02.017/attachment/9a67479a-652f-43f5-8f44-30359d9541d5/mmc1.xlsx); download in a browser because non-browser requests receive a Cloudflare bot challenge (HTTP 403, checked 2026-09-30) | `7610edd1105181e7fecb9e61e25e2668d57433524cc801838ed9c76f92bb4eef` |
| Terekhova23 | `input_data/terekhova23/mmc2.xlsx` | Donor, visit, BMI, and ethnicity metadata; obtain manually from the publisher study materials | `af8da63efbaf6800da79f4660412ea3100aac88b18748b01679593e29b4444a2` |
| Terekhova23 | `input_data/terekhova23/cell_to_tube.csv.gz` | Cell ID to demultiplexed tube mapping, generated from manually obtained Synapse metadata | `bf0dede2434136b6f5515210c6c48fb2a7105c60e836ad007b7407856705df5a` |
| Nehar-Belaid26 | `input_data/nehar_belaid26/41467_2026_73729_MOESM3_ESM.xls` | Nehar-Belaid et al. (2026) Supplementary Data 1; sheet 1a in-house donor metadata | `c55555c2765b0fb4cbe872ffdd37271dde4d0aefa5a92d3343d2368778f8b0b5` |
| Wang25 | `input_data/wang25/41590_2024_2059_MOESM3_ESM.xlsx` | Published sample-level metadata | `a46e3aa3f877890fa6100e42a6ffc641ec481e7f122b00b5a68fa89689b9fd2f` |
| Terekhova23 | `input_data/terekhova23/all_pbmcs_metadata.csv` | [Synapse study source](https://www.synapse.org/Synapse:syn49637038); large source metadata used to generate the compact lookup below, not read by the normal workflow | Not yet recorded |

`cell_to_tube.csv.gz` is the compact canonical Terekhova runtime input. It was
derived from the much larger published `all_pbmcs_metadata.csv` by
`scripts/prepare_auxiliary_metadata.py`. It cannot be reconstructed from
`mmc2.xlsx`, because that workbook contains no cell barcodes. To recreate the
compact lookup, first place the original file at
`input_data/terekhova23/all_pbmcs_metadata.csv` and run the preparation script.

## GO enrichment inputs

| Required path | Role and source | Integrity handling |
|---|---|---|
| `input_data/go/go_biological_process_2023.gmt` | [Enrichr GO Biological Process 2023](https://maayanlab.cloud/Enrichr/#libraries) gene-set library | Downloaded by `make download-gene-set-inputs` or a study selection; the downloader and each report record the observed SHA-256, without requiring a fixed release checksum. |
| `input_data/go/go-basic.obo.gz` | [Gene Ontology basic OBO](https://geneontology.org/docs/download-ontology), compressed locally after download | The report records its observed SHA-256 and `data-version`; it does not require a fixed ontology release. |

These are pipeline-wide immutable inputs, not study-specific files. They are
included in every `STUDIES=` selection. `make download-gene-set-inputs` acquires them
along with the Ensembl mapping below and the Tissue Ageing Explorer example pathways described below, without study data.

## Ensembl gene annotation

| Required path | Role and source | Integrity handling |
|---|---|---|
| `input_data/ensembl/Homo_sapiens.GRCh38.116.gtf.gz` | [Ensembl 116 human GRCh38 GTF](https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz); maps Rohani26 Ensembl gene IDs to gene symbols | Retrieved by `make download-gene-set-inputs`; the download manifest records the observed SHA-256. Ensembl's 2026-07 platform release includes the latest genesets from Ensembl 116. |

Ensembl 116 is the latest legacy human annotation and its genesets are included
in the 2026-07 platform release. The versioned GTF URL keeps the mapping
reproducible across later Ensembl updates. Rohani's source feature IDs remain
available in `gene_id`; symbols are mapped from GTF `gene_id` and `gene_name`
attributes. IDs absent from the reference are retained as their original names.

## Tissue Ageing Explorer example pathways

The optional pathway presets are separate from the GO enrichment inputs above.
Run `make download-gene-set-inputs` on the machine that will run `make site-export`.
As well as the GO enrichment inputs, it downloads four pinned
[MSigDB human 2026.1 collections](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/),
checks their SHA-256 hashes, and extracts nine example gene sets into
`site/public/pathways/<gene-set>.v2026.1.Hs.gmt`. It also creates or extends
`site/public/pathways/pathway-labels.json` with readable labels. Existing files
and label choices are preserved; set `DOWNLOAD_FORCE=true` to replace the nine
named GMT files. The downloaded files and generated export are ignored by Git.

The examples are telomere maintenance, nutrient response, DNA repair,
inflammatory response, cellular senescence, mitophagy, autophagy, DNA damage
response, and oxidative stress response. The former `MITOCHONDRIAL_PART`
example is not in the checked 2026.1 collections; to retain that exact set,
provide its GMT file manually. Do not substitute another gene set under its name.
Any additional GMT files in the directory are included in the export; duplicate
set IDs cause export to fail. The release manifest records source file hashes.
Review [MSigDB access, attribution and licensing terms](https://www.gsea-msigdb.org/gsea/msigdb/)
and those of underlying gene sets before publishing. `make site-export` replaces
the local export, so select the intended analysis inputs first; follow it with
`make site-build` to rebuild the site.

## CellTypist references

Blood studies use the three pre-trained AIFI models listed below. Brain studies
use a model trained by the workflow from the three Fullard26 expression shards;
it is not a separately downloaded input. The reference label is `subclass`,
training is balanced across the three files, and `annotation_references.brain`
in `config/pipeline.json` sets a maximum of 100,000 training cells. The model
and its provenance are written to
`<outdir>/harmonization/reference/brain.pkl` and
`brain.training.json`. The full shard files remain the harmonization inputs;
the training cap does not downsample their downstream use.

### Pre-trained AIFI models

Download the models from the [Allen Institute Immune Health Atlas model
page](https://apps.allenimmunology.org/aifi/resources/imm-health-atlas/downloads/models/)
and place them at the paths below. The downloader does not retrieve them
because the current binary links redirect through a Google-authenticated Allen
service and require interactive authentication. The binaries are excluded from
redistribution pending confirmation of their license terms. The files are
ignored by Git.

The optional `aifi_models/AIFI_L2_imm_health_atlas_type_order_colors.csv` file
provides published AIFI L2 colors in QC and integration reports. It is not a
model input and is not required: reports use deterministic fallback colors
when it is absent. See [`aifi_models/README`](../../aifi_models/README) for details.

| Level | Required path | SHA-256 |
|---|---|---|
| AIFI L1 | `aifi_models/ref_pbmc_clean_celltypist_model_AIFI_L1_2024-04-18.pkl` | `c63ec36ec90e195706dbab0e5596082d3bc06d980fcb212781c60c5ddb63d973` |
| AIFI L2 | `aifi_models/ref_pbmc_clean_celltypist_model_AIFI_L2_2024-04-19.pkl` | `1f5d49bb85bf1fdff4936a6b250a4a24362ec5b58472a73d891f77f706e0eb10` |
| AIFI L3 | `aifi_models/ref_pbmc_clean_celltypist_model_AIFI_L3_2024-04-19.pkl` | `df18d419fc3b73468b5d0e3fd940871c3930f207bddab91f1fba69e3905ff5cc` |

## Test data

`make test-data` creates deterministic 200-cell fixtures under `test_data/` from
the configured expression inputs (complete sources in production, local source
subsamples in this development workspace). Python-source studies are first
read through their configured input reader and then sampled by
`scripts/create_test_data.py`;
thus Nehar-Belaid26 fixtures exercise direct tar reading during fixture creation,
but test workflow runs read the resulting H5AD fixture. Each configured RDS
conversion study is sampled by `scripts/create_test_rds.R`. These generated
fixtures are ignored by Git and are used only by the Nextflow `test` profile.
`make test-data`, `make run-test`, and `make run-all-test` default to
`aida25,cima,terekhova26`; pass `STUDIES=all` or another comma-separated list
to change it. `make verify` uses `VERIFY_STUDIES`, which defaults to that list
plus `fullard26,catching26,mathys23,rohani26`; override `VERIFY_STUDIES` to
change its selection. Production `make run` defaults to all configured studies.
