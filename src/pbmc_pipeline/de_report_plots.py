"""Plotting helpers for prepared differential-expression report tables."""

from __future__ import annotations

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from IPython.display import Markdown


def plot_residual_pca_and_pc_umaps(
    pc_scores: pd.DataFrame | None,
    coordinates: pd.DataFrame,
    *,
    display,
    display_figure,
) -> None:
    """Plot prepared residual PCA scores against each other and residual UMAP."""
    if pc_scores is None or not {"PC1", "PC2", "residual_cluster"}.issubset(pc_scores):
        display(Markdown("_Residual PCA scores are unavailable for these samples._"))
        return
    plot_data = coordinates.merge(
        pc_scores[["sample_key", "residual_cluster", "PC1", "PC2"]],
        on=["sample_key", "residual_cluster"],
        how="inner",
        validate="one_to_one",
        suffixes=("", "_pc"),
    ).dropna(subset=["PC1", "PC2"])
    if plot_data.empty:
        display(Markdown("_At least two residual PCs are needed for PCA plots._"))
        return

    figure, axes = plt.subplots(
        1, 3, figsize=(18, 5.2), layout="constrained",
    )
    sns.scatterplot(
        data=plot_data, x="PC1", y="PC2", hue="residual_cluster",
        palette="tab20", s=42, alpha=0.85, linewidth=0, ax=axes[0],
    )
    axes[0].set_title("Residual PCA: PC1 vs. PC2")
    if axes[0].legend_ is not None:
        handles, labels = axes[0].get_legend_handles_labels()
        axes[0].legend(
            handles, labels, title="Residual cluster", loc="best",
            ncol=2 if len(labels) > 6 else 1,
            fontsize=7, title_fontsize=8, framealpha=0.9,
            borderpad=0.35, labelspacing=0.25, handletextpad=0.35,
        )
    for axis, component in zip(axes[1:], ("PC1", "PC2"), strict=True):
        values = plot_data.dropna(subset=["umap_1", "umap_2", component])
        points = axis.scatter(
            values["umap_1"], values["umap_2"], c=values[component],
            cmap="viridis", s=42, alpha=0.85, linewidths=0,
        )
        axis.set_title(f"Residual UMAP colored by {component}")
        axis.set_xlabel("UMAP 1")
        axis.set_ylabel("UMAP 2")
        figure.colorbar(points, ax=axis, label=f"{component} score")
    display_figure(figure, "Residual PCA and PC scores over UMAP")
