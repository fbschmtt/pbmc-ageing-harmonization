"""Helpers for diagnostics from fitted PyDESeq2 datasets."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import f


def fitted_means_from_final_coefficients(dds) -> np.ndarray:
    """Reconstruct sample-by-gene means from the fitted dataset's current LFCs."""
    design_matrix = dds.obsm["design_matrix"]
    coefficients = dds.varm["LFC"]
    if isinstance(design_matrix, pd.DataFrame):
        design_columns = design_matrix.columns
        design = design_matrix.to_numpy(dtype=float)
    else:
        design = np.asarray(design_matrix, dtype=float)
        design_columns = None
    if isinstance(coefficients, pd.DataFrame):
        if design_columns is not None:
            coefficients = coefficients.reindex(columns=design_columns)
        beta = coefficients.to_numpy(dtype=float)
    else:
        beta = np.asarray(coefficients, dtype=float)
    if beta.shape != (dds.n_vars, design.shape[1]):
        raise ValueError("PyDESeq2 LFC coefficients do not align with genes and design columns")
    size_factors = np.asarray(dds.obs["size_factors"], dtype=float)
    # Match DeseqStats.run_wald_test: reconstruct means from the final beta and
    # size factors. The cached _mu_LFC may still hold pre-Cook-refit means.
    return np.exp(design @ beta.T) * size_factors[:, None]


def _cooks_inputs(dds) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    cooks = np.asarray(dds.layers["cooks"], dtype=float)
    n_samples = cooks.shape[0]
    design = dds.obsm["design_matrix"]
    n_coefficients = design.shape[1]
    cutoff = float(f.ppf(0.99, n_coefficients, n_samples - n_coefficients))
    replaceable = np.asarray(dds.obs.get("replaceable", np.zeros(n_samples)), dtype=bool)
    outliers = np.isfinite(cooks) & (cooks > cutoff)
    replaced_samples = outliers & replaceable[:, None]
    # Gene-profile caches are reloaded as plain AnnData, which preserves the
    # refit flags in `var` but not DeseqDataSet's `refit_cooks` attribute.
    refit_cooks = getattr(dds, "refit_cooks", None)
    if refit_cooks is None:
        refit_cooks = "replaced" in dds.var.columns
    if not refit_cooks:
        replaced_samples[:] = False
    return cooks, outliers, replaced_samples, cutoff


def cook_replacement_counts(dds) -> pd.DataFrame:
    """Summarize Cook outlier and replacement counts for each fitted gene."""
    _, outliers, replaced_samples, _ = _cooks_inputs(dds)
    gene_metadata = dds.var
    return pd.DataFrame({
        "gene": pd.Index(dds.var_names).astype(str),
        "n_cook_outlier_samples": outliers.sum(axis=0).astype(int),
        "n_cook_replaced": replaced_samples.sum(axis=0).astype(int),
        "cook_refitted": np.asarray(
            gene_metadata.get("refitted", np.zeros(dds.n_vars)), dtype=bool,
        ),
    })


def cook_gene_sample_diagnostics(dds, gene: str) -> pd.DataFrame:
    """Return sample-level Cook distance and replacement details for one gene."""
    genes = pd.Index(dds.var_names.astype(str))
    if gene not in genes:
        raise ValueError(f"Gene {gene!r} is absent from the fitted PyDESeq2 dataset")
    position = int(genes.get_loc(gene))
    cooks, outliers, replaced_samples, cutoff = _cooks_inputs(dds)
    counts = np.asarray(dds.X[:, position], dtype=float).reshape(-1)
    size_factors = np.asarray(dds.obs["size_factors"], dtype=float)
    # PyDESeq2 replaces flagged counts with a 20% trimmed normalized mean,
    # rescaled to each sample and converted to int by truncation.
    normalized = counts / size_factors
    ordered = np.sort(normalized)
    trim = int(np.floor(len(ordered) * 0.2))
    kept = ordered[trim : len(ordered) - trim] if trim else ordered
    replacement_counts = (
        (float(kept.mean()) * size_factors).astype(int)
        if len(kept) else np.zeros(len(counts), dtype=int)
    )
    was_replaced = replaced_samples[:, position]
    frame = dds.obs.copy().reset_index(names="pseudobulk_id")
    frame["raw_count"] = counts.astype(int)
    frame["replacement_count"] = np.where(was_replaced, replacement_counts, np.nan)
    frame["cooks_distance"] = cooks[:, position]
    frame["cooks_cutoff"] = cutoff
    frame["cook_outlier"] = outliers[:, position]
    frame["count_replaced"] = was_replaced
    frame["gene_refitted"] = bool(
        np.asarray(dds.var.get("refitted", np.zeros(dds.n_vars)), dtype=bool)[position]
    )
    return frame
