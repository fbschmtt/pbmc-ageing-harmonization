"""Shared normalization and presentation rules for categorical covariates."""
from __future__ import annotations

import numpy as np
import pandas as pd

_UNKNOWN = {"", "not_provided", "heterogeneous during bulk", "unknown", "nan", "none"}
_CONTINUOUS = {"age", "bmi", "pmi", "log10_total_counts", "adult_age", "juvenile_age"}


def normalize_cmv_status(values: pd.Series) -> pd.Series:
    """Normalize observed negative/positive CMV labels to no/yes."""
    normalized = values.astype("string").str.strip().str.lower()
    return normalized.replace({"negative": "no", "positive": "yes"})


def normalize_smoking_status(values: pd.Series) -> pd.Series:
    """Keep only the canonical yes/no smoking statuses; treat other labels as missing."""
    normalized = values.astype("string").str.strip().str.lower()
    return normalized.where(normalized.isin({"yes", "no"}))


def select_covariates(
    metadata: pd.DataFrame,
    candidates: list[str],
    *,
    minimum_coverage: float,
) -> tuple[list[str], list[dict]]:
    """Select varying covariates meeting coverage and report every decision."""
    if not 0 < minimum_coverage <= 1:
        raise ValueError("minimum_coverage must be in (0, 1]")
    selected = []
    decisions = []
    for column in candidates:
        record = {
            "covariate": column,
            "n_eligible_samples": len(metadata),
            "n_observed": 0,
            "coverage": 0.0 if len(metadata) else None,
            "n_unique_observed": 0,
            "selected": False,
        }
        if column not in metadata:
            record["reason"] = "column_absent"
            decisions.append(record)
            continue

        values = metadata[column]
        if column in _CONTINUOUS:
            values = pd.to_numeric(values, errors="coerce")
            valid = values.notna() & np.isfinite(values)
        elif column == "cmv":
            values = normalize_cmv_status(values)
            valid = values.notna() & ~values.isin(_UNKNOWN)
        elif column == "smoking_status":
            values = normalize_smoking_status(values)
            valid = values.notna()
        else:
            values = values.astype("string").str.strip().str.casefold()
            valid = values.notna() & ~values.isin(_UNKNOWN)

        observed = values.loc[valid]
        coverage = len(observed) / len(metadata) if len(metadata) else 0.0
        n_unique = int(observed.nunique())
        record.update({
            "n_observed": len(observed),
            "coverage": float(coverage),
            "n_unique_observed": n_unique,
        })
        if coverage < minimum_coverage:
            record["reason"] = "below_minimum_coverage"
        elif n_unique < 2:
            record["reason"] = "no_observed_variation"
        else:
            record["selected"] = True
            record["reason"] = "included"
            selected.append(column)
        decisions.append(record)
    return selected, decisions


def categorical_levels(covariate: str, values: pd.Series) -> list[str]:
    """Return treatment levels with the intended reference level first."""
    levels = sorted(values.astype("string").dropna().unique().tolist())
    if covariate == "age_bin":
        levels.sort(key=lambda value: int(value.split("-", maxsplit=1)[0]))
        return levels
    preferred = {
        "sex": "female", "cmv": "no", "smoking_status": "no",
        "alzheimer_disease": "control",
    }.get(covariate)
    if preferred not in levels and covariate == "cmv" and "negative" in levels:
        preferred = "negative"
    if preferred in levels:
        return [preferred, *(level for level in levels if level != preferred)]
    return levels


def categorical_contrast_label(covariate: str, level: str, reference: str) -> str:
    """Format a categorical coefficient with its explicit reference group."""
    label = covariate.replace("_", " ").upper()
    return f"{label}: {level} vs {reference}"
