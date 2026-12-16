# %%
import base64
import json
import os
from html import escape
from io import BytesIO
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from IPython.display import HTML, Markdown, display
from matplotlib.lines import Line2D

from pbmc_pipeline.gene_profile_report import (
    format_model_results,
    study_plot_bins,
    trajectory_appearance,
    trajectory_summary_table,
)
from pbmc_pipeline.report_theme import render_report_header

sns.set_theme(style="whitegrid")
profile_dir = Path(os.environ["GENE_PROFILE_DIR"])
summary = json.loads((profile_dir / "fit_summary.json").read_text())
cell_type = summary["cell_type"]
gene = summary["gene"]
age_bin_available = summary["age_bin_model"].get("status", "complete") == "complete"
study_slope_available = summary["study_slope_model"].get("status", "complete") == "complete"
naive_available = summary.get("naive_linear_model", {}).get("status", "complete") == "complete"
mixed_available = summary["mixed_model"].get("status", "complete") == "complete"
gene_result = pd.read_csv(profile_dir / "gene_age_result.csv")
gene_samples = pd.read_csv(profile_dir / "gene_sample_counts.csv")
gene_cook_diagnostics_path = profile_dir / "gene_cook_diagnostics.csv"
gene_cook_diagnostics = (
    pd.read_csv(gene_cook_diagnostics_path)
    if gene_cook_diagnostics_path.is_file() else pd.DataFrame()
)
model_fit_diagnostics = pd.read_csv(profile_dir / "model_fit_diagnostics.csv")
mean_variance = pd.read_csv(profile_dir / "mean_variance.csv")
residual_correlations = pd.read_csv(profile_dir / "gene_residual_correlations.csv")
top_gene_correlations = pd.read_csv(
    profile_dir / "top_gene_residual_correlations.csv",
)
top_correlated_residuals = pd.read_csv(
    profile_dir / "top_correlated_gene_residuals.csv",
)
age_bin_residual_correlations = pd.read_csv(
    profile_dir / "age_bin_residual_correlations.csv",
)
age_bin_samples = pd.read_csv(profile_dir / "naive_age_bin_samples.csv")
age_bin_model_result = pd.read_csv(profile_dir / "naive_age_bin_model_result.csv")
age_bin_predictions = pd.read_csv(profile_dir / "naive_age_bin_predictions.csv")
study_slope_model_result = pd.read_csv(
    profile_dir / "naive_study_slope_model_result.csv",
)
study_slopes = pd.read_csv(profile_dir / "naive_study_slopes.csv")
study_slope_predictions = pd.read_csv(
    profile_dir / "naive_study_slope_predictions.csv",
)
mixed_model_fixed_effects = pd.read_csv(profile_dir / "naive_mixed_model_fixed_effects.csv")
mixed_model_study_slopes = pd.read_csv(profile_dir / "naive_mixed_model_study_slopes.csv")
mixed_model_predictions = pd.read_csv(profile_dir / "naive_mixed_model_predictions.csv")
cross_cell_type_trajectories = pd.read_csv(
    profile_dir / "cross_cell_type_age_trajectories.csv",
)
cross_cell_type_trajectory_support = pd.read_csv(
    profile_dir / "cross_cell_type_age_trajectory_support.csv",
)
study_age_bin_trajectories = pd.read_csv(
    profile_dir / "study_age_bin_trajectories.csv",
)
study_age_bin_trajectory_support = pd.read_csv(
    profile_dir / "study_age_bin_trajectory_support.csv",
)

display(HTML(render_report_header(
    title=f"{gene} · {cell_type}",
    eyebrow="Ageing harmonization · focused gene profile",
    subtitle=(
        "One refit of the configured merged DESeq2 model, followed by focused "
        "expression and dispersion diagnostics for the selected gene."
    ),
    metrics=[
        ("Cell type", cell_type),
        ("Gene", gene),
        ("Samples", f"{summary['n_samples']:,}"),
        ("Studies", str(summary["n_studies"])),
        ("Fit genes", f"{summary['n_genes_fit']:,}"),
    ],
    title_tag="div",
)))
if summary.get("status") == "partial":
    display(Markdown(
        "**Partial profile:** one or more exploratory models failed. "
        "Their sections give the reasons; the completed results remain available."
    ))


# %% [markdown]
# # Cross-cell-type age trajectories
#
# This view reuses the completed `run-de` age-bin fits, rather than refitting
# the selected gene. Each line is a cell type and each value is the adjusted
# log2 fold change relative to that cell type’s reference age bin. It is not a
# direct comparison of expression abundance between cell types.
# %%
if cross_cell_type_trajectories.empty:
    reason = "; ".join(
        cross_cell_type_trajectory_support["reason"].dropna().astype(str).unique()
    ) or "No completed age-bin DE trajectories were available."
    display(Markdown(f"_Cross-cell-type trajectories are unavailable: {reason}_"))
else:
    plot_trajectories = cross_cell_type_trajectories.copy()
    if "tissue" not in plot_trajectories:
        plot_trajectories["tissue"] = None
    plot_trajectories["tissue"] = plot_trajectories["tissue"].fillna("unknown")
    plot_trajectories["age_bin_start"] = plot_trajectories["age_bin"].str.extract(r"^(-?\d+)-")[0].astype(float)
    plot_trajectories["log2FoldChange"] = pd.to_numeric(
        plot_trajectories["log2FoldChange"], errors="coerce"
    )
    figure, axis = plt.subplots(figsize=(10, 5.8))
    appearances = trajectory_appearance(plot_trajectories)
    for (tissue, current_cell_type), rows in plot_trajectories.groupby(
        ["tissue", "cell_type"], observed=True, sort=True,
    ):
        rows = rows.sort_values("age_bin_start", kind="stable")
        color, marker = appearances[(tissue, current_cell_type)]
        axis.plot(
            rows["age_bin_start"], rows["log2FoldChange"], marker=marker, color=color,
            linewidth=2, label=f"{current_cell_type} ({tissue})",
        )
    axis.axhline(0, color="#555555", linewidth=1, linestyle="--")
    axis.set_xticks(sorted(plot_trajectories["age_bin_start"].unique()))
    axis.set_xticklabels(study_plot_bins(plot_trajectories["age_bin"])["age_bin"].tolist())
    axis.set_xlabel("Age bin (years)")
    axis.set_ylabel("Adjusted log2 fold change vs. reference age bin")
    axis.set_title(f"{gene}: age-bin trajectories across cell types")
    axis.legend(title="Cell type", fontsize=8, bbox_to_anchor=(1.02, 1), loc="upper left")
    axis.grid(True, alpha=0.2)
    figure.tight_layout()
    plt.show()
    trajectory_summary = trajectory_summary_table(plot_trajectories)
    display(Markdown(
        "Circles denote blood, squares denote brain, and diamonds denote unknown tissue "
        "in older artifacts. Colors follow the frontend cell-type "
        "hierarchy, with adjustments when colors would otherwise be identical. "
        "The table gives the omnibus age-bin adjusted p-value for each displayed cell type. "
        "Raw rows and unavailable-type reasons are in "
        "[cross_cell_type_age_trajectories.csv](cross_cell_type_age_trajectories.csv) and "
        "[cross_cell_type_age_trajectory_support.csv](cross_cell_type_age_trajectory_support.csv)."
    ))
    display(format_model_results(trajectory_summary))


# %% [markdown]
# # Fitting Age-Bin models per study
#
# Each study/bin estimate is the mean gene expression on the same pooled
# log(normalized count + 1) scale. Bins below the configured sample minimum are
# omitted. Every study is shifted to a common intercept: studies with a
# supported 20–30 bin align that bin to its equal-weight mean across studies;
# for studies without it, the youngest supported bin is used as the anchor.
# This removes study-level baseline differences while keeping trajectory
# strength and direction.
# %%
if study_age_bin_trajectories.empty:
    reasons = "; ".join(
        study_age_bin_trajectory_support["reason"].dropna().astype(str).unique()
    ) or "No study age-bin estimates were available."
    display(Markdown(f"_Per-study age-bin trajectories are unavailable: {reasons}_"))
else:
    plot_study_trajectories = study_age_bin_trajectories.copy()
    minimum_n = summary["age_bin_model"]["study_trajectory_minimum_samples_per_bin"]
    reference_bin = summary["age_bin_model"]["study_trajectory_reference_bin"]
    bin_table = study_plot_bins(
        study_age_bin_trajectory_support["age_bin"], plot_study_trajectories["age_bin"],
    )
    age_starts = bin_table["age_bin_start"].to_numpy(dtype=float)
    estimate_values = plot_study_trajectories["aligned_expression"].to_numpy(dtype=float)
    estimate_values = estimate_values[np.isfinite(estimate_values)]
    data_min, data_max = float(estimate_values.min()), float(estimate_values.max())
    padding = max(
        (data_max - data_min) * 0.08,
        max(abs(data_min), abs(data_max), 1.0) * 0.02,
    )
    y_limits = (data_min - padding, data_max + padding)
    figure, axis = plt.subplots(figsize=(10, 5.8))
    clipped_ci_ends = []
    for current_study, rows in plot_study_trajectories.groupby(
        "study", observed=True, sort=True,
    ):
        rows = rows.set_index("age_bin_start").reindex(age_starts)
        study_index = sorted(plot_study_trajectories["study"].unique()).index(
            current_study
        )
        color = f"C{study_index % 10}"
        axis.plot(
            age_starts, rows["aligned_expression"], marker="o",
            linewidth=2, label=str(current_study), color=color,
        )
        axis.fill_between(
            age_starts,
            rows["aligned_ci_lower"].to_numpy(dtype=float),
            rows["aligned_ci_upper"].to_numpy(dtype=float), alpha=0.12,
            color=color,
        )
        for age_start, ci_low, ci_high in zip(
            age_starts,
            rows["aligned_ci_lower"].to_numpy(dtype=float),
            rows["aligned_ci_upper"].to_numpy(dtype=float),
        ):
            if np.isfinite(ci_low) and ci_low < y_limits[0]:
                clipped_ci_ends.append((age_start, y_limits[0], "v", color))
            if np.isfinite(ci_high) and ci_high > y_limits[1]:
                clipped_ci_ends.append((age_start, y_limits[1], "^", color))
    axis.set_ylim(*y_limits)
    for age_start, boundary, direction, color in clipped_ci_ends:
        axis.plot(
            age_start, boundary, marker=direction, linestyle="", color=color,
            markersize=5, clip_on=False, zorder=5,
        )
    axis.set_xticks(age_starts)
    axis.set_xticklabels(bin_table["age_bin"].tolist())
    axis.set_xlabel("Age bin (years)")
    axis.set_ylabel("Aligned log(normalized count + 1)")
    axis.set_title(f"{gene}: age-bin trajectories fitted within each study")
    axis.legend(title="Study", fontsize=8, bbox_to_anchor=(1.02, 1), loc="upper left")
    axis.grid(True, alpha=0.2)
    figure.tight_layout()
    plt.show()
    display(Markdown(
        f"Estimates require at least {minimum_n} samples per study/bin. "
        f"The alignment reference is {reference_bin}. Each study's reference-bin "
        "estimate is shifted to the equal-weighted mean reference level; when "
        "that bin is missing, the youngest supported bin anchors the shift. "
        "All studies share the same expression scale, and these intercept shifts "
        "preserve trajectory strength and direction. Shaded bands are unadjusted "
        "95% confidence intervals for "
        "the bin means; they do not include uncertainty in alignment offsets. "
        "The y-axis is set by the estimates, so CIs beyond its limits are "
        "shortened and marked with arrows. See the trajectory and support "
        "tables for sample counts and bins omitted by the cutoff."
    ))
    display(study_age_bin_trajectories)
    display(study_age_bin_trajectory_support)


def display_collapsible_figure(figure, summary):
    image_buffer = BytesIO()
    figure.savefig(image_buffer, format="png", bbox_inches="tight")
    plt.close(figure)
    image_data = base64.b64encode(image_buffer.getvalue()).decode("ascii")
    display(HTML(
        '<details class="report-details report-details-figure">'
        f"<summary>{escape(summary)}</summary>"
        f'<img alt="{escape(summary, quote=True)}" '
        f'src="data:image/png;base64,{image_data}"></details>'
    ))


def display_fit_diagnostics(model_name):
    rows = model_fit_diagnostics.loc[model_fit_diagnostics["model"] == model_name]
    if rows.empty:
        raise ValueError(f"Fit diagnostics are missing for {model_name!r}")
    row = rows.iloc[0]
    residual_sd = (
        f"{row['residual_sd']:.4g} ({row['residual_sd_scale']})"
        if pd.notna(row["residual_sd"]) else "not available"
    )
    r_squared = (
        f"{row['r_squared']:.3f} ({row['r_squared']:.1%})"
        if pd.notna(row["r_squared"]) else "not available"
    )
    summary = (
        f"**Residual SD:** {residual_sd}  \n"
        f"**{row['r_squared_label']}:** {r_squared}"
    )
    if pd.notna(row["fixed_effects_r_squared"]):
        summary += (
            f"  \n**Fixed-effects-only R²:** "
            f"{row['fixed_effects_r_squared']:.3f} "
            f"({row['fixed_effects_r_squared']:.1%})"
        )
    display(Markdown(summary))


# %% [markdown]
# # PyDESeq2
#
# The sections below describe the configured merged DESeq2 fit for this cell
# type, with diagnostics focused on the selected gene.

# %% [markdown]
# ## Model and gene result
#
# The result below is the age coefficient from the configured merged model.
# Samples follow the production DE inclusion rules, and genes are restricted
# to those available in every study represented in this fit.

# %%
display(Markdown(f"**Design:** `{summary['design']}`"))
display_fit_diagnostics("PyDESeq2")
display(Markdown(
    "R² values are in-sample summaries, not cross-validated predictive scores. "
    "An ordinary R² is not reported for the negative-binomial PyDESeq2 model; "
    "the naive models use `log(normalized count + 1)`. The mixed model reports fixed-effects-only "
    "and conditional R², with the latter including study-specific slope estimates."
))
display(format_model_results(gene_result))
study_palette = dict(zip(
    summary["studies"],
    sns.color_palette("colorblind", n_colors=len(summary["studies"])),
    strict=True,
))
display(Markdown(
    "Observed points show normalized counts for each included sample; crosses show "
    "the fitted DESeq2 mean divided by that sample's size factor. The fitted values retain "
    "each sample's observed study site, age, sex, and library-depth covariates."
))
figure, axis = plt.subplots(figsize=(9, 5.8))
for study, rows in gene_samples.groupby("study", observed=True, sort=True):
    color = study_palette.get(str(study))
    axis.scatter(
        rows["age"], np.log1p(rows["normalized_count"]),
        color=color, s=28, alpha=0.32, linewidths=0, label=f"{study}: observed",
    )
    axis.scatter(
        rows["age"], np.log1p(rows["fitted_normalized_mean"]),
        color=color, marker="x", s=24, label=f"{study}: fitted mean",
    )
axis.set_xlabel("Age (years)")
axis.set_ylabel("log(normalized count + 1)")
axis.set_title(f"{gene}: observed counts and fitted DESeq2 means")
axis.legend(fontsize=8, bbox_to_anchor=(1.02, 1), loc="upper left")
axis.grid(True, alpha=0.2)
figure.tight_layout()
plt.show()
display(Markdown(
    f"Included studies: {', '.join(summary['studies'])}. "
))
display(pd.Series(summary["metadata_exclusions"], name="pseudobulks").to_frame())

# %% [markdown]
# ## Exploratory childhood-to-adult comparison
#
# This exploratory view places two estimates over an approximately 20-year
# interval side by side. The childhood contrast compares the age bins containing
# ages 5 and 25; the adult estimate projects the adult DESeq2 per-year age effect
# over 20 years. Positive values indicate higher expression at the older age.
# The childhood and adult estimates use different models and expression scales,
# so their values are not directly interchangeable.
# %%
comparison = summary.get("exploratory_infant_adult_comparison")
if comparison is None:
    display(Markdown(
        "_The comparison is unavailable because the required age bins or the "
        "age-bin model are not available._"
    ))
else:
    def comparison_number(key, *, signed=False):
        value = comparison.get(key)
        if value is None or not np.isfinite(value):
            return "not available"
        return f"{value:+.3f}" if signed else f"{value:.3g}"

    display(Markdown(
        "| Comparison | Estimated change | 95% confidence interval | Significance |\n"
        "|:---|---:|:---|:---|\n"
        f"| Childhood: {comparison['age_25_bin']} vs {comparison['age_5_bin']} | "
        f"{comparison_number('age_bin_effect_log2_count_plus_1', signed=True)} | "
        f"[{comparison_number('age_bin_ci_lower_log2_count_plus_1', signed=True)}, "
        f"{comparison_number('age_bin_ci_upper_log2_count_plus_1', signed=True)}] | "
        f"p = {comparison_number('age_bin_p_value')} (unadjusted) |\n"
        "| Adult: 20-year projection | "
        f"{comparison_number('adult_age_log2_fold_change_20_year_projection', signed=True)} | "
        "— | "
        f"p = {comparison_number('adult_age_adjusted_p_value')} (adjusted) |"
    ))
    display(Markdown(
        "The childhood row is an OLS contrast on log2(normalized count + 1). "
        "The adult row is a log2 fold change from the negative-binomial DESeq2 model, "
        f"calculated as 20 times its per-year coefficient "
        f"({comparison_number('adult_age_log2_fold_change_per_year', signed=True)}); "
        "it assumes that fitted adult age effect is constant over those 20 years. "
        "The adult confidence interval is not shown. "
        "[Full comparison data](exploratory_infant_adult_comparison.csv)."
    ))

# %% [markdown]
# ## Mean–dispersion position
#
# Each point shows a gene's normalized mean and final dispersion estimate used
# by the fitted model. PyDESeq2 shrinks gene-wise estimates toward the fitted
# trend for most genes; flagged dispersion outliers retain their gene-wise
# estimate. For the selected gene, the open square marks the gene-wise estimate
# before shrinkage and the filled point marks its final dispersion. The orange
# curve is the fitted trend, not the selected gene's final dispersion value.

# %%
mean_column = "mean_normalized_count"
dispersion_column = "dispersions"
means = pd.to_numeric(mean_variance[mean_column], errors="coerce")
dispersions = pd.to_numeric(mean_variance[dispersion_column], errors="coerce")
valid = np.isfinite(means) & (means > 0) & np.isfinite(dispersions) & (dispersions > 0)
figure, axis = plt.subplots(figsize=(8.5, 5.7))
axis.scatter(
    means[valid], dispersions[valid], s=10, alpha=0.35,
    color="#777777", linewidths=0, label="Final dispersions used in model",
)
if "fitted_dispersions" in mean_variance:
    fitted = pd.to_numeric(mean_variance["fitted_dispersions"], errors="coerce")
    fitted_valid = valid & np.isfinite(fitted) & (fitted > 0)
    order = np.argsort(means[fitted_valid].to_numpy())
    axis.plot(
        means[fitted_valid].to_numpy()[order], fitted[fitted_valid].to_numpy()[order],
        color="#d55e00", linewidth=1.5, label="Fitted dispersion trend",
    )
target = mean_variance.loc[mean_variance["gene"].astype(str) == gene]
target_mean = float(pd.to_numeric(target[mean_column], errors="coerce").iloc[0])
target_dispersion = float(pd.to_numeric(target[dispersion_column], errors="coerce").iloc[0])
target_genewise_dispersion = float(
    pd.to_numeric(target["genewise_dispersions"], errors="coerce").iloc[0]
)
if np.isfinite(target_mean) and target_mean > 0 and np.isfinite(target_dispersion) and target_dispersion > 0:
    axis.scatter(
        [target_mean], [target_dispersion], s=75, color="#0072b2",
        edgecolor="white", zorder=4,
    )
    axis.annotate(gene, (target_mean, target_dispersion), xytext=(6, 5), textcoords="offset points")
    if np.isfinite(target_genewise_dispersion) and target_genewise_dispersion > 0:
        axis.plot(
            [target_mean, target_mean],
            [target_genewise_dispersion, target_dispersion],
            color="#0072b2", linewidth=1.2, linestyle=":", zorder=3,
        )
        axis.scatter(
            [target_mean], [target_genewise_dispersion],
            s=72, marker="s", facecolors="none", edgecolors="#d55e00",
            linewidths=1.7, zorder=5,
            label="Target gene-wise dispersion before shrinkage",
        )
axis.set_xscale("log")
axis.set_yscale("log")
axis.set_xlabel("Mean normalized count")
axis.set_ylabel("Estimated dispersion")
axis.grid(True, which="both", alpha=0.2)
axis.legend()
figure.tight_layout()
plt.show()

# %% [markdown]
# ## Cook's Outlier Diagnostics
#
# The plot shows sample-wise Cook's distances from the merged PyDESeq2 fit.
# Points above the 99th-percentile F cutoff are Cook's outliers; filled red
# points indicate counts that were eligible for, and received, replacement.
# The table preserves the sample IDs and observed/replacement counts for review.

# %%
if gene_cook_diagnostics.empty:
    display(Markdown("_Cook's distance diagnostics are unavailable for this profile._"))
else:
    cook_outliers = gene_cook_diagnostics.loc[
        gene_cook_diagnostics["cook_outlier"].astype(bool)
    ].copy()
    cook_replaced = gene_cook_diagnostics.loc[
        gene_cook_diagnostics["count_replaced"].astype(bool)
    ].copy()
    cutoff = float(gene_cook_diagnostics["cooks_cutoff"].iloc[0])
    display(Markdown(
        f"**{len(cook_outliers)} sample(s)** exceed the Cook's cutoff of "
        f"{cutoff:.3g}; **{len(cook_replaced)} count(s)** were actually replaced. "
        f"PyDESeq2's refit flag for the gene is "
        f"{'set' if bool(gene_cook_diagnostics['gene_refitted'].iloc[0]) else 'not set'}."
    ))
    cook_values = pd.to_numeric(
        gene_cook_diagnostics["cooks_distance"], errors="coerce",
    )
    valid_cooks = np.isfinite(cook_values) & (cook_values > 0)
    figure, axis = plt.subplots(figsize=(9, 3.8))
    colors = np.where(
        gene_cook_diagnostics["count_replaced"].astype(bool), "#d55e00",
        np.where(gene_cook_diagnostics["cook_outlier"].astype(bool), "#cc79a7", "#0072b2"),
    )
    positions = np.arange(len(gene_cook_diagnostics))
    axis.scatter(positions[valid_cooks], cook_values[valid_cooks], c=colors[valid_cooks], s=34)
    axis.axhline(cutoff, color="#333333", linestyle="--", linewidth=1.1, label="99% F cutoff")
    axis.set_yscale("log")
    axis.set_xlabel("Pseudobulk samples (ordered as in the table)")
    axis.set_ylabel("Cook's distance")
    axis.set_title(f"{gene}: sample-wise Cook's distances")
    axis.legend()
    axis.grid(True, axis="y", which="both", alpha=0.2)
    figure.tight_layout()
    plt.show()
    if cook_outliers.empty:
        display(Markdown("_No sample exceeded the Cook's outlier cutoff._"))
    else:
        display(cook_outliers.reindex(columns=[
            "pseudobulk_id", "study", "study_site", "sample", "age",
            "raw_count", "replacement_count", "cooks_distance", "cooks_cutoff",
            "count_replaced", "gene_refitted",
        ]))
    display(Markdown(
        "Download the [sample-level Cook's diagnostics](gene_cook_diagnostics.csv) "
        "for every included pseudobulk."
    ))

# %% [markdown]
# ## Pearson residuals
#
# Each point is the selected gene's Pearson residual from the fitted merged
# model. Residuals use the observed raw count, the model's fitted mean, and the
# final gene dispersion:
# `(count - fitted mean) / sqrt(fitted mean + dispersion * fitted mean²)`.
# Both plots split panels by study and color points by study site. The model
# already adjusts for the other terms in its design.

# %%
def make_residual_plot_config(metadata, residual_label):
    metadata = metadata[["study", "study_site"]].copy()
    studies = metadata["study"].astype(str)
    sites = metadata["study_site"].astype(str)
    study_order = [study for study in summary["studies"] if study in set(studies)]
    site_order = sorted(sites.unique())
    site_palette = dict(zip(
        site_order,
        sns.color_palette("colorblind", n_colors=len(site_order)),
        strict=True,
    ))
    return {
        "metadata": metadata,
        "facet_column": "study",
        "facet_order": study_order,
        "color_column": "study_site",
        "color_order": site_order,
        "palette": site_palette,
        "facet_wrap": int(np.ceil(np.sqrt(max(len(study_order), 1)))),
        "legend_title": "Study site",
        "residual_label": residual_label,
    }


# Keep each fitted model's metadata and residual plot choices together so the
# shared plot helper can be reused without misaligning samples across fits.
residual_plot_configs = {
    "PyDESeq2": make_residual_plot_config(
        gene_samples, "Pearson residual",
    ),
    "Naive linear age model": make_residual_plot_config(
        gene_samples, "OLS residual",
    ),
    "Naive age-bin model": make_residual_plot_config(
        age_bin_samples, "Age-bin OLS residual",
    ),
    "Naive age model with study-specific slopes": make_residual_plot_config(
        gene_samples, "Study-slope OLS residual",
    ),
    "Naive mixed age model": make_residual_plot_config(
        gene_samples, "Mixed-model residual",
    ),
}
active_residual_plot_config = residual_plot_configs["PyDESeq2"]


def plot_residuals(resids, x_values, x_label):
    metadata = active_residual_plot_config["metadata"]
    if len(resids) != len(metadata) or len(x_values) != len(metadata):
        raise ValueError("Residuals and x values must align with the model sample metadata")
    plot_data = metadata.copy()
    plot_data["residual"] = np.asarray(resids, dtype=float)
    plot_data["x_value"] = np.asarray(x_values, dtype=float)
    residual_grid = sns.relplot(
        data=plot_data,
        x="x_value",
        y="residual",
        hue=active_residual_plot_config["color_column"],
        hue_order=active_residual_plot_config["color_order"],
        palette=active_residual_plot_config["palette"],
        col=active_residual_plot_config["facet_column"],
        col_order=active_residual_plot_config["facet_order"],
        col_wrap=active_residual_plot_config["facet_wrap"],
        kind="scatter",
        legend=False,
        height=4.2,
        aspect=1.15,
        s=36,
        alpha=0.8,
        facet_kws={"sharex": True, "sharey": True},
    )
    residual_grid.set_axis_labels(x_label, active_residual_plot_config["residual_label"])
    residual_grid.set_titles("Study: {col_name}")
    for axis in residual_grid.axes.flat:
        axis.axhline(0, color="#555555", linewidth=1, linestyle="--")
        axis.grid(True, alpha=0.2)
    residual_grid.tight_layout(rect=(0, 0, 0.74, 1))
    legend_handles = [
        Line2D(
            [0], [0], marker="o", linestyle="", markersize=7,
            markerfacecolor=active_residual_plot_config["palette"][site],
            markeredgecolor="none", label=site,
        )
        for site in active_residual_plot_config["color_order"]
    ]
    residual_grid.figure.legend(
        handles=legend_handles,
        labels=active_residual_plot_config["color_order"],
        title=active_residual_plot_config["legend_title"],
        bbox_to_anchor=(0.77, 0.5),
        loc="center left",
        frameon=False,
    )
    display_collapsible_figure(
        residual_grid.figure,
        f"Open {active_residual_plot_config['residual_label']} plot vs. {x_label} · "
        f"{active_residual_plot_config['metadata']['study'].nunique()} studies",
    )

# %% [markdown]
# ### Against Age
#
# Age is included as a continuous model term in this fit.

# %%
plot_residuals(
    gene_samples["pearson_residual"], gene_samples["age"], "Age (years)",
)

# %% [markdown]
# ### Against Depth
#
# Depth is shown as `log10(total_counts)`, the library-depth covariate used in
# the fitted model.

# %%
plot_residuals(
    gene_samples["pearson_residual"],
    gene_samples["log10_total_counts"],
    "log10(total_counts)",
)

# %% [markdown]
# ### Correlated genes
#
# The table starts with the selected gene itself (r = 1), followed by up to five
# strongest positive and five strongest negative residual correlates across
# included samples. It also shows each gene's mean normalized count and final
# dispersion. The scatter plots show the two strongest correlates of each sign.
# These are descriptive residual associations from this fitted model.

# %%
plot_correlations = pd.concat([
    residual_correlations.loc[residual_correlations["pearson_r"] > 0].nlargest(
        2, "pearson_r"
    ),
    residual_correlations.loc[residual_correlations["pearson_r"] < 0].nsmallest(
        2, "pearson_r"
    ),
], ignore_index=True)
if top_gene_correlations.empty:
    display(Markdown("_No other genes had finite residual correlations._"))
else:
    display(top_gene_correlations[[
        "gene", "correlation_direction", "pearson_r",
        "mean_normalized_count", "dispersions",
    ]].round({
        "pearson_r": 3,
        "mean_normalized_count": 2,
        "dispersions": 4,
    }))
    figure, axes = plt.subplots(
        2, 2, figsize=(12, 9), sharex=True, sharey=False,
    )
    axes = axes.ravel()
    for index, (axis, correlated) in enumerate(
        zip(axes, plot_correlations.itertuples(index=False), strict=False),
    ):
        rows = top_correlated_residuals.loc[
            top_correlated_residuals["correlated_gene"] == correlated.gene
        ]
        sns.scatterplot(
            data=rows,
            x="target_gene_pearson_residual",
            y="correlated_gene_pearson_residual",
            hue="study",
            hue_order=summary["studies"],
            palette=study_palette,
            s=36,
            alpha=0.8,
            legend="auto" if index == 0 else False,
            ax=axis,
        )
        axis.axhline(0, color="#777777", linewidth=0.8, linestyle="--")
        axis.axvline(0, color="#777777", linewidth=0.8, linestyle="--")
        axis.set_title(f"{correlated.gene} (r={correlated.pearson_r:.2f})")
        axis.set_xlabel(f"{gene} Pearson residual")
        axis.set_ylabel("Correlated gene Pearson residual")
        axis.grid(True, alpha=0.2)
    for axis in axes[len(plot_correlations):]:
        axis.set_visible(False)
    figure.tight_layout()
    plt.show()

# %% [markdown]
# ## Sample-level normalized counts
#
# Points show DESeq2 size-factor normalized counts on a log scale, colored by
# study. This is a descriptive view of the selected gene across included
# pseudobulk samples.

# %%
figure, axis = plt.subplots(figsize=(8.5, 5.7))
for study, rows in gene_samples.groupby("study", observed=True, sort=True):
    axis.scatter(
        rows["age"], np.log10(rows["normalized_count"] + 1),
        s=36, alpha=0.3, label=str(study),
    )
axis.set_xlabel("Age (years)")
axis.set_ylabel("log10(normalized count + 1)")
axis.legend(title="Study", bbox_to_anchor=(1.02, 1), loc="upper left")
axis.grid(True, alpha=0.2)
figure.tight_layout()
plt.show()
display(Markdown(
    "Download [sample-level raw and normalized counts](gene_sample_counts.csv), "
    "including the per-sample VST value."
))

# %% [markdown]
# ## VST matrix for downstream modeling
#
# The compressed matrix contains all genes in the merged fit gene set, with one
# row per included pseudobulk. VST values are transformed data for downstream
# exploration or modeling; use raw integer counts for DESeq2 differential-
# expression inference.

# %%
display(Markdown(
    "Download the [full compressed VST matrix](vst_normalized_counts.csv.gz) "
    "and [included sample metadata](fit_sample_metadata.csv). The VST was fit "
    "with the selected cell type's DESeq2 model."
))

# %% [markdown]
# # Naive normalization
#
# All naive models use total-count size factors followed by `log(normalized +
# 1)`. The age-bin fit calculates its geometric-mean reference across all
# cell-type samples before applying the age-bin model's sample filters, so
# samples at lower ages contribute to its normalization scale.
# %% [markdown]
# ## Normalization procedure
#
# For each sample, divide raw counts by `total_counts / geometric_mean`. The
# continuous-age models use the geometric mean among their included samples;
# the age-bin model calculates its geometric mean across all samples in this
# cell type first, then applies model eligibility filters. Thus samples below
# age 20 affect the age-bin scale even if any samples are later excluded from
# the fit. The pseudocount is added after normalization, so `1` is one unit on
# the geometric-mean library scale.
# %%
display(Markdown(
    f"**Geometric mean for the continuous-age models:** "
    f"{summary['geometric_mean_total_counts']:.2e} counts  \n"
    f"**Geometric mean for the age-bin model:** "
    f"{summary['age_bin_model']['geometric_mean_total_counts']:.2e} counts "
    f"(across all {summary['age_bin_model']['normalization_n_samples']:,} "
    "cell-type samples before model filters; includes lower-age samples)"
))

# %% [markdown]
# ### Distribution of normalized counts
#
# The histogram shows target-gene counts after normalization and before the
# log transform and pseudocount are applied.
# %%
figure, axis = plt.subplots(figsize=(8.5, 5.0))
axis.hist(
    gene_samples["naive_normalized_count"], bins="auto",
    color="#4c78a8", edgecolor="white",
)
axis.set_xlabel("Naive normalized count")
axis.set_ylabel("Number of samples")
axis.set_title(f"{gene}: normalized counts")
axis.grid(True, axis="y", alpha=0.2)
figure.tight_layout()
plt.show()

# %% [markdown]
# ### Naive normalized expression versus VST
#
# Each point is the selected gene in one sample. The x axis shows naive
# normalized log expression and the y axis shows PyDESeq2 VST expression.
# Color indicates sample library depth.
# %%
figure, axis = plt.subplots(figsize=(8.5, 6.0))
scatter = axis.scatter(
    gene_samples["naive_log_expression"], gene_samples["vst_count"],
    c=gene_samples["log10_total_counts"], cmap="viridis", s=42, alpha=0.3,
    edgecolors="none",
)
axis.set_xlabel("Naive log(normalized count + 1)")
axis.set_ylabel("PyDESeq2 VST expression")
axis.grid(True, alpha=0.2)
colorbar = figure.colorbar(scatter, ax=axis)
colorbar.set_label("log10(total_counts)")
figure.tight_layout()
plt.show()

# %% [markdown]
# # Naive linear age model
#
# OLS of the selected gene's normalized log expression against the same
# covariates as the PyDESeq2 model.
# %% [markdown]
# ## Model and coefficient results
#
# This fit uses the continuous-age model's included samples and configured
# merged design.
# %%
naive_model_result = pd.read_csv(profile_dir / "naive_linear_model_result.csv")
if naive_available:
    display(Markdown(f"**Design:** `{summary['design']}`"))
    display_fit_diagnostics("Naive linear age model")
    display(format_model_results(naive_model_result))
else:
    display(Markdown("_Naive linear age model unavailable: " + summary["naive_linear_model"]["reason"] + "_"))

# %% [markdown]
# ## Residuals
#
# OLS residuals are observed minus fitted normalized log expression. Panels
# split by study and points are colored by study site.
# %%
if naive_available:
    active_residual_plot_config = residual_plot_configs["Naive linear age model"]

# %% [markdown]
# ### Against Age
# %%
if naive_available:
    plot_residuals(
        gene_samples["naive_residual"], gene_samples["age"], "Age (years)",
    )

# %% [markdown]
# ### Against Depth
# %%
if naive_available:
    plot_residuals(
        gene_samples["naive_residual"],
        gene_samples["log10_total_counts"],
        "log10(total_counts)",
    )

# %% [markdown]
# # Naive age-bin model
#
# OLS with configured-width age bins as categorical levels and the other
# varying terms from the merged DE design. This fit includes all valid ages,
# including samples under 20.
# %% [markdown]
# ## Model and gene result
# %%
if age_bin_available:
    display(Markdown(
        f"**Design:** `{summary['age_bin_model']['design']}`  \n"
        f"**Samples:** {summary['age_bin_model']['n_samples']:,}  \n"
        f"**Bin width:** {summary['age_bin_model']['bin_width_years']} years  \n"
        f"**Reference bin:** {summary['age_bin_model']['reference_bin']}"
    ))
    display_fit_diagnostics("Naive age-bin model")
    display(format_model_results(age_bin_model_result))
    display(Markdown(
        "Residual correlations below use the fitted categorical age-bin design and the same "
        "`log(normalized count + 1)` scale. They are exploratory associations; the DESeq2 age "
        "coefficient and adjusted p-value are included to help identify correlated age-DE genes."
    ))
    if age_bin_residual_correlations.empty:
        display(Markdown("_No finite age-bin residual correlations were available._"))
    else:
        display(format_model_results(age_bin_residual_correlations[[
            "gene", "correlation_direction", "pearson_r",
            "log2FoldChange", "pvalue", "padj",
        ]]))

else:
    display(Markdown("_Age-bin model unavailable: " + summary["age_bin_model"]["reason"] + "_"))

# %% [markdown]
# ## Residuals
#
# Age-bin OLS residuals are observed minus fitted normalized log expression.
# Each panel is a study, with points colored by study site.
# %%
if age_bin_available:
    active_residual_plot_config = residual_plot_configs["Naive age-bin model"]

# %% [markdown]
# ### Against Age
# %%
if age_bin_available:
    plot_residuals(age_bin_samples["residual"], age_bin_samples["age"], "Age (years)")

# %% [markdown]
# ### Against Depth
# %%
if age_bin_available:
    plot_residuals(
        age_bin_samples["residual"], age_bin_samples["log10_total_counts"],
        "log10(total_counts)",
    )

# %% [markdown]
# ## Sample-level expression and age-bin levels
#
# Points show sample expression, colored by study. Horizontal segments and
# confidence bars show age-bin fitted values standardized over the observed
# non-age covariate distribution.
# %%
if age_bin_available:
    figure, axis = plt.subplots(figsize=(10, 6.0))
    for study, rows in age_bin_samples.groupby("study", observed=True, sort=True):
        axis.scatter(
            rows["age"], rows["naive_log_expression"],
            color=study_palette.get(str(study)), s=32, alpha=0.3, label=str(study),
        )
    for prediction in age_bin_predictions.itertuples(index=False):
        midpoint = (prediction.age_bin_start + prediction.age_bin_end) / 2
        half_width = summary["age_bin_model"]["bin_width_years"] * 0.38
        axis.hlines(
            prediction.fitted_expression, midpoint - half_width, midpoint + half_width,
            color="#222222", linewidth=2.4, zorder=4,
        )
        axis.vlines(
            midpoint, prediction.ci_lower, prediction.ci_upper,
            color="#222222", linewidth=1.2, zorder=4,
        )
    axis.set_xlabel("Age (years)")
    axis.set_ylabel("log(naive normalized count + 1)")
    axis.legend(title="Study", bbox_to_anchor=(1.02, 1), loc="upper left")
    axis.grid(True, alpha=0.2)
    figure.tight_layout()
    plt.show()
    display(age_bin_predictions.round({
        "fitted_expression": 3, "ci_lower": 3, "ci_upper": 3,
    }))

# %% [markdown]
# # Age-bin model with within-bin age
#
# This OLS model adds a common linear within-bin slope to the categorical
# age-bin model. Position is age minus the bin midpoint, so age 22 in 20–30
# has position -3. Bin coefficients describe differences at bin midpoints;
# the within-bin coefficient is the change per year on the log normalized
# count scale. Samples and other covariates match the age-bin model.
# %%
within_summary = summary.get("within_bin_model", {"status": "skipped", "reason": "Artifacts were generated before this model was added."})
if within_summary["status"] == "complete":
    within_samples = pd.read_csv(profile_dir / "within_bin_samples.csv")
    within_coefficients = pd.read_csv(profile_dir / "within_bin_model_result.csv")
    within_correlations = pd.read_csv(profile_dir / "within_bin_residual_correlations.csv")
    display(Markdown(f"**Design:** `{within_summary['design']}`  \n**Samples:** {within_summary['n_samples']:,}"))
    display_fit_diagnostics("Age-bin within-bin age model")
    display(format_model_results(within_coefficients))
    display(Markdown("Residual correlations are exploratory Pearson associations after fitting this design to each gene."))
    display(format_model_results(within_correlations))
    display(Markdown("Full paired residuals: [within_bin_correlated_gene_residuals.csv](within_bin_correlated_gene_residuals.csv)."))
else:
    display(Markdown("_Within-bin model unavailable: " + within_summary.get("reason", "unknown reason") + "_"))

# %% [markdown]
# ## Residuals
# %%
if within_summary["status"] == "complete":
    active_residual_plot_config = make_residual_plot_config(within_samples, "Within-bin OLS residual")
    for column, label in (("age", "Age (years)"), ("within_bin_age", "Position within bin (years)"), ("log10_total_counts", "log10(total_counts)")):
        display(Markdown(f"### Against {label}"))
        plot_residuals(within_samples["residual"], within_samples[column], label)

# %% [markdown]
# ## Sample-level expression and fitted values
# %%
if within_summary["status"] == "complete":
    figure, axis = plt.subplots(figsize=(10, 5.5))
    for study, rows in within_samples.groupby("study", observed=True, sort=True):
        color = study_palette.get(str(study))
        axis.scatter(rows["age"], rows["naive_log_expression"], color=color, alpha=0.3, label=f"{study}: observed")
        axis.scatter(rows["age"], rows["fitted_expression"], color=color, marker="x", label=f"{study}: fitted")
    axis.set_xlabel("Age (years)")
    axis.set_ylabel("log(naive normalized count + 1)")
    axis.legend(fontsize=8, bbox_to_anchor=(1.02, 1), loc="upper left")
    figure.tight_layout()
    plt.show()
    display(pd.read_csv(profile_dir / "within_bin_predictions.csv"))
    display(Markdown("Predictions in the table are standardized to observed covariates at each bin midpoint."))

# %% [markdown]
# # Naive age model with study-specific slopes
#
# This linear model allows a different age slope and intercept for each study.
# Study site is omitted because sites are nested within studies; sex and library
# depth remain as covariates.
# %% [markdown]
# ## Per-study age slopes
# %%
if study_slope_available:
    display(Markdown(f"**Design:** `{summary['study_slope_model']['design']}`"))
    display_fit_diagnostics("Naive age model with study-specific slopes")
    display(Markdown(
        "The slopes above are direct fitted contrasts. In the full coefficient table below, "
        "`age` is the reference-study slope and every `age:study[...]` row is that study's "
        "deviation from the reference—not its standalone slope. The `parameter_role` and "
        "`interpretation` columns make this coding explicit."
    ))
    display(format_model_results(study_slopes))

else:
    display(Markdown("_Study-specific slope model unavailable: " + summary["study_slope_model"]["reason"] + "_"))

# %% [markdown]
# ## Residuals
#
# These are OLS residuals from the model with separate age slopes and
# intercepts for each study. Panels are split by study and colored by site.
# %%
if study_slope_available:
    active_residual_plot_config = residual_plot_configs[
        "Naive age model with study-specific slopes"
    ]

# %% [markdown]
# ### Against Age
# %%
if study_slope_available:
    plot_residuals(
        gene_samples["study_slope_residual"], gene_samples["age"], "Age (years)",
    )

# %% [markdown]
# ### Against Depth
# %%
if study_slope_available:
    plot_residuals(
        gene_samples["study_slope_residual"],
        gene_samples["log10_total_counts"], "log10(total_counts)",
    )

# %% [markdown]
# ## Sample-level expression and fitted slopes
#
# Points show each sample, colored by study. Lines show fitted expression over
# the observed age range for each study, evaluated at the reference sex and
# mean log library depth. Slopes are on the log(normalized count + 1) scale.
# %%
if study_slope_available:
    figure, axis = plt.subplots(figsize=(10, 6.0))
    for study, rows in gene_samples.groupby("study", observed=True, sort=True):
        color = study_palette.get(str(study))
        axis.scatter(
            rows["age"], rows["naive_log_expression"],
            color=color, s=32, alpha=0.3, label=str(study),
        )
        predictions = study_slope_predictions.loc[
            study_slope_predictions["study"].astype(str) == str(study)
        ]
        axis.plot(
            predictions["age"], predictions["fitted_expression"],
            color=color, linewidth=2.2,
        )
    axis.set_xlabel("Age (years)")
    axis.set_ylabel("log(naive normalized count + 1)")
    axis.legend(title="Study", bbox_to_anchor=(1.02, 1), loc="upper left")
    axis.grid(True, alpha=0.2)
    figure.tight_layout()
    plt.show()
    display(format_model_results(study_slope_model_result))
    display(Markdown(
        "Sample-level normalized counts, expression, fitted values, and residuals "
        "are available in [gene_sample_counts.csv](gene_sample_counts.csv). The "
        "age-bin sample data and adjusted levels are in "
        "[naive_age_bin_samples.csv](naive_age_bin_samples.csv) and "
        "[naive_age_bin_predictions.csv](naive_age_bin_predictions.csv)."
    ))

# %% [markdown]
# # Naive mixed age model with study fixed intercepts and random slopes
#
# This model keeps study intercepts as fixed effects and partially pools the
# study-specific age slopes around a shared mean slope. The random-slope
# variance describes between-study slope variation. With few studies, treat
# this variance and the conditional per-study slopes as exploratory.
# %% [markdown]
# ## Fixed effects and fit diagnostics
#
# The age coefficient is the across-study mean slope. Study fixed effects are
# intercept contrasts at the mean sample age. Conditional study slopes add the
# estimated random-slope deviation to the shared slope; they are partially
# pooled estimates, not independent study-by-study fits.
# %%
if mixed_available:
    mixed_diagnostics = summary["mixed_model"]
    display_fit_diagnostics("Naive mixed age model")
    display(Markdown(
        f"**Design:** `{mixed_diagnostics['design']}`  \n"
        f"**Samples / studies:** {mixed_diagnostics['n_samples']:,} / "
        f"{mixed_diagnostics['n_studies']}  \n"
        f"**Converged:** {mixed_diagnostics['converged']}  \n"
        f"**Random-slope SD:** {mixed_diagnostics['random_slope_sd_per_year']:.4g} "
        "log-expression units per year  \n"
        f"**Residual SD:** {mixed_diagnostics['residual_sd']:.4g}  \n"
        f"**Fixed-effect uncertainty:** {mixed_diagnostics['fixed_effect_uncertainty']}"
    ))
    display(format_model_results(mixed_model_fixed_effects))
    display(mixed_model_study_slopes.round({
        "fixed_age_slope": 4,
        "random_slope_deviation": 4,
        "conditional_age_slope": 4,
    }))

else:
    display(Markdown("_Mixed age model unavailable: " + summary["mixed_model"]["reason"] + "_"))

# %% [markdown]
# ## Residuals
#
# Residuals use the fitted fixed effects plus each study's estimated random
# slope deviation. Panels are split by study and colored by study site.
# %%
if mixed_available:
    active_residual_plot_config = residual_plot_configs["Naive mixed age model"]

# %% [markdown]
# ### Against Age
# %%
if mixed_available:
    plot_residuals(
        gene_samples["mixed_model_residual"], gene_samples["age"], "Age (years)",
    )

# %% [markdown]
# ### Against Depth
# %%
if mixed_available:
    plot_residuals(
        gene_samples["mixed_model_residual"],
        gene_samples["log10_total_counts"], "log10(total_counts)",
    )

# %% [markdown]
# ## Sample-level expression and partially pooled slopes
#
# Points show each sample. Lines show the fitted study intercept and
# conditional slope at reference categorical covariates and mean library depth.
# %%
if mixed_available:
    figure, axis = plt.subplots(figsize=(10, 6.0))
    for study, rows in gene_samples.groupby("study", observed=True, sort=True):
        color = study_palette.get(str(study))
        axis.scatter(
            rows["age"], rows["naive_log_expression"],
            color=color, s=32, alpha=0.3, label=str(study),
        )
        predictions = mixed_model_predictions.loc[
            mixed_model_predictions["study"].astype(str) == str(study)
        ]
        axis.plot(
            predictions["age"], predictions["fitted_expression"],
            color=color, linewidth=2.2,
        )
    axis.set_xlabel("Age (years)")
    axis.set_ylabel("log(naive normalized count + 1)")
    axis.legend(title="Study", bbox_to_anchor=(1.02, 1), loc="upper left")
    axis.grid(True, alpha=0.2)
    figure.tight_layout()
    plt.show()

# %% [markdown]
# # limma-voom
#
# TODO: implement R execution.

# %% [markdown]
# # DESeq2
#
# TODO: implement R execution.
