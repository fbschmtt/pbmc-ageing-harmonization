# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.5
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %%
import json
import hashlib
import os
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from IPython.display import HTML, Markdown, display
from scipy import sparse

from pbmc_pipeline.cell_type_colors import set_harmonized_celltype_palette
from pbmc_pipeline.qc_markers import QC_MARKER_PANELS
from pbmc_pipeline.report_theme import render_report_header
from pbmc_pipeline.reporting import distinct_sample_batch_assignments

with warnings.catch_warnings():
    warnings.filterwarnings(
        "ignore",
        message=r"Importing read_.* from `anndata` is deprecated",
        category=FutureWarning,
        module=r"anndata\.utils",
    )
    import scanpy as sc

sns.set_theme(style="whitegrid")
sc.settings.verbosity = 1
input_path = Path(os.environ["QC_INPUT_H5AD"])
run_report_path = Path(os.environ["QC_RUN_REPORT"])
study = os.environ["QC_STUDY"]
qc_asset_dir = Path(os.environ["QC_ASSET_DIR"])
qc_asset_records = []


def publish_qc_figure(name, label, figure):
    """Write a named image referenced by the versioned QC asset manifest."""
    path = qc_asset_dir / "site-assets" / f"{name}.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, format="png", bbox_inches="tight")
    qc_asset_records.append({
        "name": name,
        "label": label,
        "path": path.relative_to(qc_asset_dir).as_posix(),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
    })


def write_qc_asset_manifest():
    qc_asset_dir.mkdir(parents=True, exist_ok=True)
    path = qc_asset_dir / "qc-assets.json"
    path.write_text(json.dumps({"schemaVersion": 1, "assets": qc_asset_records}, indent=2) + "\n")
run_report = json.loads(run_report_path.read_text())
report_tissue = str(run_report.get("tissue") or "").strip().lower()
adata_backed = sc.read_h5ad(input_path, backed="r")
obs = adata_backed.obs.copy()
if not report_tissue and "tissue" in obs:
    observed_tissues = sorted(set(obs["tissue"].dropna().astype(str).str.lower()))
    if len(observed_tissues) == 1:
        report_tissue = observed_tissues[0]
tissue_label = report_tissue.replace("_", " ").title() if report_tissue else "Study"
display(HTML(render_report_header(
    title=study,
    eyebrow=f"{tissue_label} ageing · per-study QC",
    subtitle="Harmonized single-cell metadata, labels, and expression diagnostics.",
    metrics=[
        ("Status", str(run_report.get("status", "unknown"))),
        ("Cells", f"{run_report.get('n_cells', 0):,}"),
        ("Genes", f"{run_report.get('n_genes', 0):,}"),
        ("Distinct donors", f"{obs['subject'].nunique():,}"),
        ("Distinct samples", f"{obs['sample'].nunique():,}"),
        ("Excluded input cells", f"{run_report.get('excluded_input_cells', 0):,}"),
    ],
)))

# %% [markdown]
# ## Run provenance and dimensions

# %%
summary_keys = ["status", "timestamp_utc", "input_cells", "input_genes", "n_cells", "n_genes", "aggregated_duplicate_features", "configuration_sha256"]
display(pd.DataFrame({"value": [run_report.get(key) for key in summary_keys]}, index=summary_keys))
display(Markdown("**Warnings:** " + ("; ".join(run_report.get("warnings", [])) or "none")))
display(Markdown("**Recorded assumptions/provenance:**"))
display(pd.Series(run_report.get("provenance", {}), name="value").to_frame())
print(f"Stored object: {adata_backed.n_obs:,} cells × {adata_backed.n_vars:,} genes")

# %% [markdown]
# ## Ensembl gene ID–symbol comparison
#
# Source symbols are compared with the configured Ensembl reference by stable
# gene ID. Differences can reflect source annotation releases or aliases and do
# not alone establish that either symbol is incorrect.
# An ID can occur in the reference without a `gene_name`; that is different
# from an ID absent from its gene records.

# %%
gene_audit = run_report.get("gene_annotation_audit", {})
gene_audit_status = gene_audit.get("status", "not_recorded")
gene_reference = gene_audit.get("reference", {})
if gene_reference:
    display(Markdown(
        f"Reference: **{gene_reference.get('name', 'Ensembl')}** "
        f"(`{gene_reference.get('path', 'path not recorded')}`)."
    ))
if gene_audit_status == "complete":
    gene_pairs = gene_audit.get("pairs", [])
    pair_rows = []
    example_rows = []
    for pair in gene_pairs:
        mismatch_fraction = pair.get("mismatch_fraction")
        pair_rows.append({
            "ID source": pair["id_source"],
            "Symbol source": pair["symbol_source"],
            "Unique ID–symbol pairs": pair["unique_id_symbol_pairs"],
            "Matched to Ensembl": pair["matched_to_ensembl"],
            "Source-symbol differences": pair["mismatches"],
            "Difference fraction": (
                f"{mismatch_fraction:.1%}" if mismatch_fraction is not None else "n/a"
            ),
            "IDs without reference symbol": pair["unmapped_ids"],
            "Reference gene without symbol": pair.get("unnamed_reference_ids", "Not recorded"),
            "IDs absent from reference": pair.get("absent_reference_ids", "Not recorded"),
        })
        for example in pair.get("mismatch_examples", []):
            example_rows.append({
                "ID source": pair["id_source"],
                "Symbol source": pair["symbol_source"],
                "Ensembl gene ID": example["gene_id"],
                "Source symbol": example["source_symbol"],
                "Ensembl symbol": example["ensembl_symbol"],
            })
    display(pd.DataFrame(pair_rows))
    if example_rows:
        display(Markdown("**Examples of source-symbol differences**"))
        display(pd.DataFrame(example_rows))
    else:
        display(Markdown("No source-symbol differences were found among IDs mapped by this reference."))
    unmapped = [
        {"ID source": pair["id_source"], "Symbol source": pair["symbol_source"],
         "Examples without a reference symbol": "; ".join(pair.get("unmapped_examples", []))}
        for pair in gene_pairs if pair.get("unmapped_ids")
    ]
    if unmapped:
        display(Markdown("**Examples of IDs without a reference symbol**"))
        display(pd.DataFrame(unmapped))
elif gene_audit_status == "no_comparable_source_pairs":
    display(Markdown("No Ensembl gene ID and source-symbol pairs were available to compare."))
elif gene_audit_status == "reference_mapping":
    mapping = gene_audit.get("mapping", {})
    display(Markdown(
        "The source feature table provided Ensembl IDs without independent symbols. "
        "Feature names were generated from this reference, so source-symbol "
        "discrepancies cannot be assessed independently."
    ))
    display(pd.DataFrame([{
        "ID source": mapping.get("id_source"),
        "Unique Ensembl IDs": mapping.get("unique_gene_ids"),
        "Mapped to symbols": mapping.get("mapped_gene_ids"),
        "Unmapped IDs": mapping.get("unmapped_gene_ids"),
        "Reference gene without symbol": mapping.get("unnamed_reference_ids", "Not recorded"),
        "IDs absent from reference": mapping.get("absent_reference_ids", "Not recorded"),
    }]))
    if mapping.get("unmapped_examples"):
        display(Markdown("**Examples of IDs without a reference symbol**"))
        display(pd.DataFrame({"Ensembl gene ID": mapping["unmapped_examples"]}))
elif gene_audit_status == "reference_file_missing":
    display(Markdown("The configured Ensembl reference file is not present; this comparison was skipped."))
else:
    display(Markdown(f"Ensembl symbol comparison status: `{gene_audit_status}`."))

# %% [markdown]
# ## Metadata completeness
#
# `missing` denotes null values such as numeric `NaN`. `not_provided` is the
# canonical string used for missing or unreported categorical metadata; it does
# not distinguish a missing source value from a field the study did not report.

# %%
missing = obs.isna().mean()
not_provided = pd.Series({column: obs[column].astype(str).eq("not_provided").mean() for column in obs.columns})
completeness = pd.DataFrame({"missing": missing, "not_provided": not_provided}).sort_values(["missing", "not_provided"], ascending=False)
ax = completeness.plot.barh(stacked=True, figsize=(9, max(5, 0.28 * len(completeness))), color=["#c44e52", "#dd8452"])
ax.set_xlabel("Fraction of cells")
ax.set_title("Missing and explicitly unavailable metadata")
plt.tight_layout(); plt.show()
display(completeness.style.format("{:.1%}"))

# %% [markdown]
# ## Cohort, samples, and batches

# %%
subject_columns = [column for column in ["subject", "age", "sex", "bmi", "ethnicity", "cmv", "smoking_status"] if column in obs]
subjects = obs[subject_columns].drop_duplicates("subject") if "subject" in subject_columns else pd.DataFrame()
fig, axes = plt.subplots(1, 2, figsize=(12, 4))
if not subjects.empty and subjects["age"].notna().any():
    sns.histplot(subjects, x="age", hue="sex" if "sex" in subjects else None, multiple="stack", bins=20, ax=axes[0])
    axes[0].set_title(f"Age distribution ({len(subjects):,} subjects)")
sample_sizes = obs["sample"].astype(str).value_counts().head(30).sort_values()
sample_sizes.plot.barh(ax=axes[1], color="#4c72b0")
axes[1].set_title("Cells per sample (30 largest)"); axes[1].set_xlabel("Cells")
plt.tight_layout(); plt.show()
print(f"Subjects: {obs['subject'].nunique():,}; samples: {obs['sample'].nunique():,}; batches: {obs['batch_single_cell'].nunique():,}")

# %% [markdown]
# ## Technical batch distribution
#
# Bars count distinct samples assigned to each recorded technical batch.

# %%
sample_batch_assignments = distinct_sample_batch_assignments(obs)
batch_group = ["batch_single_cell"]
if "study_site" in sample_batch_assignments:
    batch_group.append("study_site")
batch_sample_counts = (
    sample_batch_assignments.groupby(batch_group, observed=True, dropna=False)
    .agg(n_samples=("sample", "nunique"))
    .reset_index()
)
if not batch_sample_counts.empty:
    figure_width = min(30, max(10, 0.3 * batch_sample_counts["batch_single_cell"].nunique()))
    fig, ax = plt.subplots(figsize=(figure_width, 5))
    sns.barplot(
        data=batch_sample_counts,
        x="batch_single_cell",
        y="n_samples",
        hue="study_site" if "study_site" in batch_sample_counts else None,
        ax=ax,
    )
    ax.set_xlabel("Single-cell technical batch")
    ax.set_ylabel("Distinct samples")
    ax.tick_params(axis="x", rotation=90, labelsize=7)
    ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
    if "study_site" in batch_sample_counts:
        ax.legend(title="Study site", bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.tight_layout()
    plt.show()
else:
    display(Markdown("_No technical-batch sample assignments were available._"))

# %% [markdown]
# ## Cell-type composition

# %%
label_columns = [column for column in ["study_celltype", "aifi_l1_majority", "aifi_l2_majority", "aifi_l3_majority", "harmonized_celltype"] if column in obs]
fig, axes = plt.subplots(len(label_columns), 1, figsize=(11, 4.5 * len(label_columns)))
axes = np.atleast_1d(axes)
for ax, column in zip(axes, label_columns):
    counts = obs[column].astype(str).value_counts().head(25).sort_values()
    counts.plot.barh(ax=ax, color="#55a868")
    ax.set_title(f"{column} (25 most frequent)", pad=16); ax.set_xlabel("Cells")
plt.tight_layout(h_pad=3.0); plt.show()

# %% [markdown]
# ## Expression and embedding checks
#
# Plots below use all cells in the harmonized study.

# %% [markdown]
# ### XIST expression by recorded sex
#
# Each point is a sample: XIST counts and total counts are summed across its
# cells, then expressed as log₂(CPM + 1). Samples without a consistent female
# or male label or a usable count total are omitted. Cell-type composition and
# other biological or technical factors can affect expression; female-labeled
# samples generally have higher XIST, but this plot is a QC diagnostic.

# %%
xist_metadata = json.loads((qc_asset_dir / "xist_sample_expression.json").read_text())
xist_samples = pd.read_csv(qc_asset_dir / "xist_sample_expression.csv", keep_default_na=False)
if xist_samples.empty:
    display(Markdown(f"_{xist_metadata.get('reason') or 'No sample-level XIST data available.'}_"))
else:
    fig, ax = plt.subplots(figsize=(6, 4))
    sns.boxplot(data=xist_samples, x="sex", y="xist_log2_cpm", order=["female", "male"],
                color="#c6dceb", showfliers=False, ax=ax)
    sns.stripplot(data=xist_samples, x="sex", y="xist_log2_cpm", order=["female", "male"],
                  color="#4c72b0", alpha=0.45, jitter=0.2, size=3, ax=ax)
    ax.set_xlabel("Recorded sex")
    ax.set_ylabel("Sample XIST log₂(CPM + 1)")
    ax.set_title(f"XIST expression by sex · {len(xist_samples):,} samples")
    plt.tight_layout(); plt.show()

# %%
adata = adata_backed.to_memory()
adata_backed.file.close()

# %% [markdown]
# ### Highly variable genes
#
# The ranking uses Scanpy's normalized mean-dispersion method and the
# tissue-specific feature exclusions used for embedding selection.

# %%
required_hvg_columns = {"means", "dispersions_norm", "highly_variable"}
if required_hvg_columns <= set(adata.var.columns):
    hvg = adata.var.loc[:, sorted(required_hvg_columns)].copy()
    hvg = hvg.replace([np.inf, -np.inf], np.nan).dropna(subset=["means", "dispersions_norm"])
    hvg = hvg.loc[(hvg["means"] > 0) & (hvg["dispersions_norm"] > 0)]
    selected_hvg = hvg["highly_variable"].astype(bool)
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.scatter(hvg.loc[~selected_hvg, "means"], hvg.loc[~selected_hvg, "dispersions_norm"],
               s=5, alpha=0.22, color="#9aa0a6", rasterized=True, label="Not selected")
    ax.scatter(hvg.loc[selected_hvg, "means"], hvg.loc[selected_hvg, "dispersions_norm"],
               s=9, alpha=0.75, color="#c44e52", rasterized=True, label="Selected for embedding")
    ax.set_xscale("log")
    ax.set_xlabel("Mean normalized expression (log scale)")
    ax.set_ylabel("Normalized dispersion")
    ax.set_title(f"Highly variable genes ({int(selected_hvg.sum()):,} selected)")
    ax.legend(frameon=False)
    plt.tight_layout(); plt.show()

    top_hvg = (
        adata.var.loc[:, ["dispersions_norm", "means"]]
        .replace([np.inf, -np.inf], np.nan)
        .dropna(subset=["dispersions_norm"])
        .sort_values("dispersions_norm", ascending=False)
        .head(20)
        .rename_axis("Gene")
        .reset_index()
    )
    top_hvg["Selected"] = top_hvg["Gene"].isin(adata.var_names[adata.var["highly_variable"].astype(bool)])
    display(HTML(
        "<details><summary>Top 20 genes by normalized dispersion</summary>"
        + top_hvg.to_html(index=False, float_format=lambda value: f"{value:.4g}")
        + "</details>"
    ))
else:
    display(Markdown("_HVG diagnostics are unavailable in this harmonized file._"))

# %% [markdown]
# ### Count depth and detected genes

# %%
values = adata.X
total_counts = np.asarray(values.sum(axis=1)).ravel()
detected_genes = np.asarray((values > 0).sum(axis=1)).ravel() if sparse.issparse(values) else (values > 0).sum(axis=1)
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
sns.histplot(np.log10(total_counts + 1), bins=40, ax=axes[0], color="#4c72b0")
axes[0].set_xlabel("log10(total counts + 1)")
sns.histplot(detected_genes, bins=40, ax=axes[1], color="#55a868")
axes[1].set_xlabel("Detected genes")
fig.suptitle(f"Count-depth checks ({adata.n_obs:,} cells)")
plt.tight_layout(); plt.show()

# %% [markdown]
# ### Stored UMAP embeddings

# %%
umap_columns = [column for column in ["study_celltype", "aifi_l1_majority", "aifi_l2_majority", "harmonized_celltype"] if column in adata.obs]
if "X_umap" in adata.obsm and umap_columns:
    set_harmonized_celltype_palette(adata)
    sc.pl.umap(adata, color=umap_columns, ncols=2, size=max(2, 120000 / adata.n_obs), show=False)
    plt.show()
else:
    display(Markdown("_No stored UMAP coordinates were available._"))

# %% [markdown]
# ### Reference-label UMAP

# %%
reference_column = next((name for name in ("harmonized_celltype",) if name in adata.obs), None)
if "X_umap" in adata.obsm and reference_column:
    set_harmonized_celltype_palette(adata)
    with plt.rc_context({"figure.facecolor": "none", "axes.facecolor": "none", "savefig.transparent": True}):
        sc.pl.umap(adata, color=reference_column, title=reference_column, size=max(2, 120000 / adata.n_obs), show=False)
        publish_qc_figure(
            "study_umap", "Reference-label UMAP", plt.gcf(),
        )
        plt.show()
else:
    display(Markdown("_No stored UMAP or reference annotations were available._"))

# %% [markdown]
# ## Canonical cell-type marker expression

# %%
marker_panels = QC_MARKER_PANELS.get(report_tissue, {})
present = {panel: [gene for gene in genes if gene in adata.var_names] for panel, genes in marker_panels.items()}
present = {panel: genes for panel, genes in present.items() if genes}
groupby = next((name for name in ("harmonized_celltype", "study_celltype") if name in adata.obs), None)
if present and groupby:
    expression = adata.copy()
    sc.pp.normalize_total(expression, target_sum=1e4)
    sc.pp.log1p(expression)
    sc.pl.dotplot(expression, present, groupby=groupby, standard_scale="var", show=False)
    plt.show()
elif not report_tissue:
    display(Markdown("_Tissue-specific marker panels cannot be selected because tissue is not identified._"))
elif not marker_panels:
    display(Markdown(f"_No canonical marker panel is configured for {tissue_label.lower()} tissue._"))
elif not present:
    display(Markdown(f"_No configured {tissue_label.lower()} marker genes were present in this input._"))
else:
    display(Markdown("_Cell-type annotations are unavailable for grouping the marker expression plot._"))

# %% [markdown]
# ## Study labels versus reference predictions

# %%
prediction_column = next((name for name in ("harmonized_celltype",) if name in obs), None)
if "study_celltype" in obs and prediction_column:
    top_study = obs["study_celltype"].astype(str).value_counts().head(20).index
    top_aifi = obs[prediction_column].astype(str).value_counts().head(20).index
    selected = obs["study_celltype"].astype(str).isin(top_study) & obs[prediction_column].astype(str).isin(top_aifi)
    agreement = pd.crosstab(obs.loc[selected, "study_celltype"], obs.loc[selected, prediction_column], normalize="index")
    with plt.rc_context({"figure.facecolor": "none", "axes.facecolor": "none", "savefig.transparent": True}):
        plt.figure(figsize=(max(8, 0.5 * agreement.shape[1]), max(6, 0.4 * agreement.shape[0])))
        sns.heatmap(agreement, cmap="viridis", vmin=0, vmax=1)
        plt.title("Reference label composition within study-provided labels")
        plt.xlabel(prediction_column); plt.ylabel("Study label"); plt.tight_layout()
        publish_qc_figure(
            "study_heatmap", "Study labels versus reference predictions", plt.gcf(),
        )
        plt.show()

# %%
write_qc_asset_manifest()
