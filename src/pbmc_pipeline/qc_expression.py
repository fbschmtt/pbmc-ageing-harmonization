"""Prepare sample-level expression diagnostics for study QC."""
from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def prepare_xist_sample_expression(input_path: Path) -> tuple[pd.DataFrame, str]:
    """Sum XIST and library counts across cells in each unambiguous-sex sample."""
    columns = ["sample", "sex", "n_cells", "xist_counts", "total_counts", "xist_log2_cpm"]
    data = ad.read_h5ad(input_path, backed="r")
    try:
        if "XIST" not in data.var_names:
            return pd.DataFrame(columns=columns), "XIST is absent from the harmonized features."
        if not {"sample", "sex", "total_counts"}.issubset(data.obs.columns):
            return pd.DataFrame(columns=columns), "Sample, sex, or total-count metadata are unavailable."
        if data.var_names.tolist().count("XIST") != 1:
            return pd.DataFrame(columns=columns), "XIST is not a unique harmonized feature."
        values = data[:, ["XIST"]].X
        counts = values.toarray().ravel() if sparse.issparse(values) else np.asarray(values).ravel()
        cells = data.obs[["sample", "sex", "total_counts"]].copy()
        cells["sample"] = cells["sample"].astype("string").str.strip()
        cells["sex"] = cells["sex"].astype("string").str.strip().str.lower()
        cells["xist_counts"] = counts
        cells["total_counts"] = pd.to_numeric(cells["total_counts"], errors="coerce")
        cells = cells.loc[cells["sample"].notna() & cells["sample"].ne("")].copy()
        groups = []
        for sample, rows in cells.groupby("sample", observed=True, sort=True):
            sex = rows["sex"]
            totals = rows["total_counts"]
            if not sex.isin(["female", "male"]).all() or sex.nunique() != 1:
                continue
            if totals.isna().any() or not np.isfinite(totals).all() or totals.sum() <= 0:
                continue
            total = float(totals.sum())
            xist = float(rows["xist_counts"].sum())
            groups.append({"sample": sample, "sex": str(sex.iloc[0]), "n_cells": len(rows),
                           "xist_counts": xist, "total_counts": total,
                           "xist_log2_cpm": np.log2(1 + 1_000_000 * xist / total)})
        result = pd.DataFrame(groups, columns=columns)
        reason = "" if not result.empty else "No samples have consistent sex and usable count totals."
        return result, reason
    finally:
        data.file.close()
