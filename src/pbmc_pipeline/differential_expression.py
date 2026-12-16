"""Run sample-level covariate differential expression on pseudobulk counts."""
from __future__ import annotations

import argparse
import copy
import json
import logging
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

from .age_trajectory import (
    age_trajectory_design,
    attach_trajectory_statistics,
    prepare_age_trajectory_metadata,
)
from .config import (
    AgeTrajectorySettings,
    config_digest,
    load_analysis_configuration,
    tissue_settings,
)
from .covariates import (
    categorical_levels,
    normalize_cmv_status,
    normalize_smoking_status,
    select_covariates,
)
from .pydeseq2_diagnostics import cook_replacement_counts, fitted_means_from_final_coefficients
from .reference_expression import reference_expression
from .sample_inclusion import positive_diagnosis_mask
from .utils import slugify

LOGGER = logging.getLogger(__name__)
_UNKNOWN = {"", "not_provided", "heterogeneous during bulk", "nan", "none", "unknown"}
_TEST_MODE_WARNING = (
    "TEST MODE: the configured minimum cells per pseudobulk was bypassed so the "
    "small fixture can exercise model fitting. These results are for software "
    "validation only and must not be interpreted as biological evidence."
)
_SYNTHETIC_DATA_WARNING = (
    "SYNTHETIC TEST DATA: pseudobulk counts and sample metadata were generated "
    "deterministically to exercise the DE workflow. These results are not biological evidence."
)
_CONTINUOUS_DESIGN_COLUMNS = ("age", "bmi", "pmi", "log10_total_counts", "juvenile_age")


class _NonEstimableModel(ValueError):
    """Expected design or sample-size condition that prevents a DE fit."""


def _center_continuous_design_columns(design_matrix: pd.DataFrame) -> pd.DataFrame:
    """Center numeric covariates so the negative-binomial intercept is in range.

    With no interactions, this changes only the intercept parameterization. It
    avoids an artificial age-zero or zero-depth intercept that can destabilize
    PyDESeq2's IRLS initialization for high-count genes.
    """
    centered = design_matrix.copy()
    for column in _CONTINUOUS_DESIGN_COLUMNS:
        if column not in centered:
            continue
        values = pd.to_numeric(centered[column], errors="coerce")
        if not np.isfinite(values).all():
            raise _NonEstimableModel(
                f"design matrix contains non-finite values for {column!r}"
            )
        centered[column] = values - float(values.mean())
    return centered


def _matrix_to_counts(matrix, *, context: str) -> np.ndarray:
    values = matrix.toarray() if sparse.issparse(matrix) else np.asarray(matrix)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(f"{context}: counts must be finite and non-negative")
    if not np.equal(values, np.floor(values)).all():
        raise ValueError(f"{context}: PyDESeq2 requires integer raw counts")
    return values.astype(np.int64, copy=False)


def _prepare_metadata(
    obs: pd.DataFrame, inclusion: dict, *, test_mode: bool = False,
) -> tuple[pd.DataFrame, dict[str, int], list[dict]]:
    diagnosis_fields = inclusion.get("exclude_positive_diagnosis_fields_by_study", {})
    configured_diagnosis_columns = list(dict.fromkeys(
        column for columns in diagnosis_fields.values() for column in columns
    ))
    fixed_columns = {
        "study", "tissue", "study_site", "sample", "subject", "age", "sex",
        "n_cells", "total_counts", "library_size", "detected_genes",
        "study_celltype", "harmonized_celltype",
    }
    residual_metadata_columns = [
        column for column in obs.columns
        if column not in fixed_columns
        and not column.startswith(("celltypist_", "harmonized_"))
    ]
    residual_metadata_columns = list(dict.fromkeys(
        [*residual_metadata_columns, *configured_diagnosis_columns]
    ))
    residual_metadata_columns = [column for column in residual_metadata_columns if column in obs]
    metadata = obs[[
        "study", "study_site", "sample", "age", "sex", "n_cells", "total_counts",
        *( ["subject"] if "subject" in obs else [] ),
        *( ["tissue"] if "tissue" in obs else [] ),
        *residual_metadata_columns,
    ]].copy()
    metadata["study"] = metadata["study"].astype("string").str.strip()
    metadata["study_site"] = metadata["study_site"].astype("string").str.strip()
    metadata["sample"] = metadata["sample"].astype("string").str.strip()
    metadata["sex"] = metadata["sex"].astype("string").str.strip().str.lower()
    metadata["age"] = pd.to_numeric(metadata["age"], errors="coerce")
    metadata["n_cells"] = pd.to_numeric(metadata["n_cells"], errors="coerce")
    metadata["total_counts"] = pd.to_numeric(metadata["total_counts"], errors="coerce")
    positive_total_counts = metadata["total_counts"].where(metadata["total_counts"] > 0)
    metadata["log10_total_counts"] = np.log10(positive_total_counts)
    if "bmi" in metadata:
        metadata["bmi"] = pd.to_numeric(metadata["bmi"], errors="coerce")
    if "pmi" in metadata:
        metadata["pmi"] = pd.to_numeric(metadata["pmi"], errors="coerce")
    if "cmv" in metadata:
        metadata["cmv"] = normalize_cmv_status(metadata["cmv"])
    if "smoking_status" in metadata:
        metadata["smoking_status"] = normalize_smoking_status(metadata["smoking_status"])
    excluded_by_subject_prefix = pd.Series(False, index=metadata.index)
    excluded_subject_prefixes = inclusion.get("exclude_subject_prefixes_by_study", {})
    if excluded_subject_prefixes:
        if "subject" not in obs.columns:
            configured_studies_present = metadata["study"].isin(excluded_subject_prefixes)
            if configured_studies_present.any():
                raise ValueError(
                    "subject metadata is required to apply configured DE sample exclusions"
                )
        else:
            subject = obs["subject"].astype("string").str.strip().str.upper()
            for study, prefixes in excluded_subject_prefixes.items():
                study_mask = metadata["study"] == study
                if study_mask.any():
                    normalized_prefixes = tuple(str(prefix).upper() for prefix in prefixes)
                    excluded_by_subject_prefix |= study_mask & subject.str.startswith(
                        normalized_prefixes, na=False
                    )
    excluded_by_positive_diagnosis = positive_diagnosis_mask(obs, metadata['study'], diagnosis_fields)
    minimum_age = inclusion["minimum_age_years_inclusive"]
    minimum_cells = inclusion["minimum_cells_per_pseudobulk_inclusive"]
    valid_study = metadata["study"].notna() & ~metadata["study"].str.lower().isin(_UNKNOWN)
    valid_study_site = (
        metadata["study_site"].notna()
        & ~metadata["study_site"].str.lower().isin(_UNKNOWN)
    )
    valid_sample = metadata["sample"].notna() & ~metadata["sample"].str.lower().isin(_UNKNOWN)
    valid_age = metadata["age"].notna() & np.isfinite(metadata["age"])
    adult = valid_age & (metadata["age"] >= minimum_age)
    valid_sex = metadata["sex"].notna() & ~metadata["sex"].str.lower().isin(_UNKNOWN)
    valid_cells = metadata["n_cells"].notna() & np.isfinite(metadata["n_cells"])
    valid_total_counts = (
        metadata["total_counts"].notna()
        & np.isfinite(metadata["total_counts"])
        & (metadata["total_counts"] > 0)
    )
    enough_cells = valid_cells & (metadata["n_cells"] >= minimum_cells)
    valid_other_metadata = (
        valid_study & valid_study_site & valid_sample & adult & valid_sex & valid_cells
        & valid_total_counts
    )
    valid = (valid_other_metadata & (enough_cells | test_mode)
             & ~excluded_by_subject_prefix & ~excluded_by_positive_diagnosis)
    excluded = []
    for position in np.flatnonzero(~valid.to_numpy(dtype=bool)):
        row = metadata.iloc[position]
        reasons = []
        if not valid_study.iloc[position]:
            reasons.append("missing_or_unknown_study")
        if not valid_study_site.iloc[position]:
            reasons.append("missing_or_unknown_study_site")
        if not valid_sample.iloc[position]:
            reasons.append("missing_or_unknown_sample")
        if not valid_age.iloc[position]:
            reasons.append("missing_or_non_numeric_age")
        elif not adult.iloc[position]:
            reasons.append("age_below_minimum")
        if not valid_sex.iloc[position]:
            reasons.append("missing_or_unknown_sex")
        if not valid_cells.iloc[position]:
            reasons.append("missing_or_non_numeric_n_cells")
        elif not enough_cells.iloc[position] and not test_mode:
            reasons.append("n_cells_below_minimum")
        if not valid_total_counts.iloc[position]:
            reasons.append("missing_or_nonpositive_total_counts")
        if excluded_by_subject_prefix.iloc[position]:
            reasons.append("configured_sample_exclusion")
        if excluded_by_positive_diagnosis.iloc[position]:
            reasons.append("positive_diagnosis")
        excluded.append(
            {
                "pseudobulk_id": str(metadata.index[position]),
                "study": None if pd.isna(row["study"]) else str(row["study"]),
                "sample": None if pd.isna(row["sample"]) else str(row["sample"]),
                "reasons": reasons,
            }
        )
    exclusion_counts = {
        "missing_or_unknown_study": int((~valid_study).sum()),
        "missing_or_unknown_study_site": int((~valid_study_site).sum()),
        "missing_or_unknown_sample": int((~valid_sample).sum()),
        "missing_or_non_numeric_age": int((~valid_age).sum()),
        "age_below_minimum": int((valid_age & ~adult).sum()),
        "missing_or_unknown_sex": int((~valid_sex).sum()),
        "missing_or_non_numeric_n_cells": int((~valid_cells).sum()),
        "missing_or_nonpositive_total_counts": int((~valid_total_counts).sum()),
        "n_cells_below_minimum": int((valid_cells & ~enough_cells).sum()),
        "n_cells_filter_bypassed": int(
            (valid_other_metadata & ~enough_cells).sum() if test_mode else 0
        ),
        "configured_sample_exclusion": int(excluded_by_subject_prefix.sum()),
        "positive_diagnosis": int(excluded_by_positive_diagnosis.sum()),
        "eligible_before_duplicate_check": int(valid.sum()),
    }
    metadata = metadata.loc[valid].copy()
    duplicate = metadata.duplicated(["study", "sample"], keep=False)
    if duplicate.any():
        keys = metadata.loc[duplicate, ["study", "sample"]].astype(str).to_dict("records")
        raise ValueError(f"Pseudobulk must have one row per study/sample: {keys[:5]}")
    return metadata, exclusion_counts, excluded


def _availability_mask(var: pd.DataFrame, studies: list[str], *, context: str) -> np.ndarray:
    columns = [f"available_in_{study}" for study in studies]
    missing = sorted(set(columns) - set(var.columns))
    if missing:
        raise ValueError(f"{context}: gene-availability flags are missing: {missing}")
    availability = var[columns].fillna(False).astype(bool)
    return availability.all(axis=1).to_numpy()


def _has_covariate_variation(metadata: pd.DataFrame, covariate: str) -> bool:
    values = metadata[covariate]
    if covariate in {"age", "bmi", "pmi", "log10_total_counts", "juvenile_age"}:
        values = pd.to_numeric(values, errors="coerce")
    return values.nunique() >= 2


def _maximal_per_study_covariates(
    metadata: pd.DataFrame,
    selected_optional_covariates: list[str],
) -> list[str]:
    """Build a study's age-model design from its shared covariate decision."""
    core_covariates = [
        covariate for covariate in ("age", "sex", "log10_total_counts")
        if covariate in metadata and _has_covariate_variation(metadata, covariate)
    ]
    return [*core_covariates, *selected_optional_covariates]


def _select_study_optional_covariates(
    sample_metadata: pd.DataFrame,
    inclusion: dict,
    optional_covariates: list[str],
    *,
    minimum_coverage: float,
) -> tuple[dict[str, list[str]], dict[str, list[dict]]]:
    """Resolve one optional-covariate set per study on shared adult samples."""
    metadata = sample_metadata.copy()
    metadata["study"] = metadata["study"].astype("string").str.strip()
    metadata["sample"] = metadata["sample"].astype("string").str.strip()
    metadata["age"] = pd.to_numeric(metadata["age"], errors="coerce")
    valid = (
        metadata["study"].notna()
        & ~metadata["study"].str.casefold().isin(_UNKNOWN)
        & metadata["sample"].notna()
        & ~metadata["sample"].str.casefold().isin(_UNKNOWN)
        & metadata["age"].notna()
        & np.isfinite(metadata["age"])
        & metadata["age"].ge(inclusion["minimum_age_years_inclusive"])
    )
    if "study_site" in metadata:
        site = metadata["study_site"].astype("string").str.strip().str.casefold()
        valid &= site.notna() & ~site.isin(_UNKNOWN)
    if "sex" in metadata:
        sex = metadata["sex"].astype("string").str.strip().str.casefold()
        valid &= sex.notna() & ~sex.isin(_UNKNOWN)
    subject_exclusions = inclusion.get("exclude_subject_prefixes_by_study", {})
    for study, prefixes in subject_exclusions.items():
        if not prefixes or study not in metadata["study"].astype(str).unique():
            continue
        if "subject" not in metadata:
            raise ValueError(f"{study}: subject metadata is required for configured DE exclusions")
        subjects = metadata["subject"].astype("string")
        matching = pd.Series(False, index=metadata.index)
        for prefix in prefixes:
            matching |= subjects.str.startswith(prefix, na=False)
        valid &= ~((metadata["study"] == study) & matching)
    valid &= ~positive_diagnosis_mask(
        metadata, metadata['study'], inclusion.get('exclude_positive_diagnosis_fields_by_study', {})
    )

    eligible = metadata.loc[valid]
    selected_by_study = {}
    decisions_by_study = {}
    for study in sorted(metadata["study"].dropna().astype(str).unique()):
        study_metadata = eligible.loc[eligible["study"].astype(str) == study]
        selected, decisions = select_covariates(
            study_metadata,
            optional_covariates,
            minimum_coverage=minimum_coverage,
        )
        selected_by_study[study] = selected
        decisions_by_study[study] = decisions
    return selected_by_study, decisions_by_study


def _design_with_covariates(base_design: str, covariates: list[str]) -> str:
    """Append selected optional covariates once, preserving configured term order."""
    configured_terms = [
        term.strip() for term in base_design.removeprefix("~").split("+") if term.strip()
    ]
    optional_terms = [term for term in covariates if term not in configured_terms]
    return "~ " + " + ".join([*configured_terms, *optional_terms])


def _fit_covariate_model(
    counts: np.ndarray,
    genes: pd.Index,
    metadata: pd.DataFrame,
    *,
    design: str,
    covariates: list[str],
    alpha: float,
    cpus: int,
    pearson_residuals_path: Path | None = None,
    cook_replacement_counts_path: Path | None = None,
    additional_contrasts: dict[str, dict[str, float]] | None = None,
) -> dict[str, pd.DataFrame]:
    from formulaic_contrasts import FormulaicContrasts
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    counts_df = pd.DataFrame(counts, index=metadata.index, columns=genes)
    model_metadata = metadata.copy()
    for column in (
        "study_site", "sex", "cmv", "smoking_status", "age_bin", "juvenile",
        "alzheimer_disease",
    ):
        if column in design and column in model_metadata:
            model_metadata[column] = pd.Categorical(
                model_metadata[column],
                categories=categorical_levels(column, model_metadata[column]),
            )

    design_matrix = _center_continuous_design_columns(
        FormulaicContrasts(model_metadata, design).design_matrix,
    )
    numeric_design = design_matrix.to_numpy(dtype=float)
    rank = int(np.linalg.matrix_rank(numeric_design))
    if rank < numeric_design.shape[1]:
        raise _NonEstimableModel("design matrix is rank deficient for the available samples")
    if numeric_design.shape[0] <= rank:
        raise _NonEstimableModel(
            f"{numeric_design.shape[0]} samples for {rank} design coefficients; "
            "positive residual degrees of freedom are required"
        )

    dds = DeseqDataSet(
        counts=counts_df,
        metadata=model_metadata,
        design=design_matrix,
        n_cpus=cpus,
        quiet=True,
    )
    dds.deseq2()
    design_matrix = dds.obsm["design_matrix"]
    if cook_replacement_counts_path is not None:
        cook_counts = cook_replacement_counts(dds)
        cook_replacement_counts_path.parent.mkdir(parents=True, exist_ok=True)
        cook_counts.to_csv(cook_replacement_counts_path, index=False)
    if pearson_residuals_path is not None:
        # PyDESeq2's fitted means use the complete bins-model design, including
        # age_bin, sex, study_site when estimable, and log10_total_counts.
        # Reconstruct them from the final coefficients, as DeseqStats does for
        # Wald tests; _mu_LFC can remain cached from before a Cook's refit.
        fitted_means = fitted_means_from_final_coefficients(dds)
        dispersions = pd.to_numeric(dds.var["dispersions"], errors="coerce").to_numpy()
        observed_counts = np.asarray(dds.X, dtype=float)
        variance = fitted_means + dispersions[None, :] * np.square(fitted_means)
        valid_genes = (
            np.isfinite(dispersions) & (dispersions >= 0)
            & np.isfinite(fitted_means).all(axis=0)
            & np.isfinite(variance).all(axis=0) & (variance > 0).all(axis=0)
        )
        if not valid_genes.any():
            raise ValueError("bins-model did not produce finite Pearson residuals for any gene")
        pearson_residuals = (
            (observed_counts[:, valid_genes] - fitted_means[:, valid_genes])
            / np.sqrt(variance[:, valid_genes])
        )
        pearson_residuals_path.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            pearson_residuals_path,
            residuals=pearson_residuals.astype(np.float32),
            pseudobulk_id=np.asarray(metadata.index.astype(str), dtype=np.str_),
            genes=np.asarray(genes[valid_genes].astype(str), dtype=np.str_),
        )
        residual_metadata_columns = [
            "study", "study_site", "sample",
            *( ["subject"] if "subject" in metadata else [] ),
            "age", "sex", "total_counts", "log10_total_counts",
            *( ["tissue"] if "tissue" in metadata else [] ),
            *[column for column in metadata if column not in {
                "study", "study_site", "sample", "subject", "age", "sex", "n_cells",
                "total_counts", "library_size", "detected_genes", "log10_total_counts",
            }],
        ]
        sample_metadata = metadata[residual_metadata_columns].copy()
        sample_metadata.insert(0, "pseudobulk_id", metadata.index.astype(str))
        sample_metadata.to_csv(
            pearson_residuals_path.with_name("age_bin_pearson_residuals_samples.csv"),
            index=False,
        )
    coefficient_results = {}
    for covariate in covariates:
        if covariate in {"age", "bmi", "pmi", "log10_total_counts", "adult_age", "juvenile_age"}:
            if covariate == "adult_age":
                terms = ["age"]
            elif covariate == "juvenile_age":
                terms = ["age", "juvenile_age"]
            else:
                terms = [covariate]
            terms = [term for term in terms if term in design_matrix.columns]
            levels = []
        else:
            terms = [
                term for term in design_matrix.columns
                if term.startswith(f"{covariate}[T.")
            ]
            levels = categorical_levels(covariate, model_metadata[covariate])
        if not terms:
            raise _NonEstimableModel(
                f"no estimable coefficient was found for {covariate!r} in "
                f"design columns {list(design_matrix.columns)}"
            )
        pieces = []
        result_terms = terms[:1] if covariate == "juvenile_age" else terms
        for term in result_terms:
            contrast = np.zeros(design_matrix.shape[1], dtype=float)
            contrast_terms = terms if covariate == "juvenile_age" else [term]
            for contrast_term in contrast_terms:
                contrast[list(design_matrix.columns).index(contrast_term)] = 1.0
            stats = DeseqStats(
                dds,
                contrast=contrast,
                alpha=alpha,
                n_cpus=cpus,
                quiet=True,
            )
            stats.summary()
            result = stats.results_df.copy()
            if covariate in {"age", "bmi", "pmi", "log10_total_counts", "adult_age", "juvenile_age"}:
                contrast_label = {
                    "age": "per year",
                    "bmi": "per BMI unit",
                    "pmi": "per hour",
                    "log10_total_counts": "per log10(total_counts) unit",
                    "adult_age": "adult age effect per year (age ≥20)",
                    "juvenile_age": "juvenile age effect per year (age <20)",
                }[covariate]
            else:
                level = term.removeprefix(f"{covariate}[T.").removesuffix("]")
                contrast_label = f"{level} vs {levels[0]}"
            result["covariate"] = covariate
            result["contrast"] = contrast_label
            if covariate == "age_bin":
                result["age_bin"] = level
            pieces.append(result)
        combined = pd.concat(pieces).rename_axis("gene").reset_index()
        if covariate == "age_bin":
            combined = attach_trajectory_statistics(combined, dds, design_matrix, levels)
        coefficient_results[covariate] = combined
    for covariate, weights in (additional_contrasts or {}).items():
        missing_terms = sorted(set(weights) - set(design_matrix.columns))
        if missing_terms:
            raise _NonEstimableModel(
                f"contrast {covariate!r} requires design terms that are absent: {missing_terms}"
            )
        contrast = np.zeros(design_matrix.shape[1], dtype=float)
        for term, weight in weights.items():
            contrast[list(design_matrix.columns).index(term)] = weight
        stats = DeseqStats(
            dds,
            contrast=contrast,
            alpha=alpha,
            n_cpus=cpus,
            quiet=True,
        )
        stats.summary()
        result = stats.results_df.copy()
        result["covariate"] = covariate
        result["contrast"] = "predicted age 25 vs age 5"
        coefficient_results[covariate] = result.rename_axis("gene").reset_index()
    return coefficient_results


def _run_model(
    *,
    adata,
    obs: pd.DataFrame,
    metadata: pd.DataFrame,
    cell_type: str,
    model_name: str,
    study: str | None,
    design: str,
    covariates: list[str],
    alpha: float,
    cpus: int,
    output_dir: Path,
    test_mode: bool,
    synthetic_test_data: bool,
    save_pearson_residuals: bool = False,
    additional_contrasts: dict[str, dict[str, float]] | None = None,
) -> dict:
    details: dict = {
        "model": model_name,
        "study": study,
        "design": design,
        "covariates": covariates,
        "n_samples": len(metadata),
        "status": "skipped",
    }
    if metadata.empty:
        details["reason"] = "no samples pass the configured inclusion filters"
        return details

    design_covariates = [
        column.strip()
        for column in design.removeprefix("~").split("+")
        if column.strip() and column.strip() != "study_site"
    ]
    has_site_term = "study_site" in design
    n_samples_before_complete_case_filter = len(metadata)
    valid = pd.Series(True, index=metadata.index)
    missing_by_covariate = {}
    if has_site_term:
        site_values = metadata["study_site"].astype("string").str.strip().str.lower()
        site_observed = site_values.notna() & ~site_values.isin(_UNKNOWN)
        missing_by_covariate["study_site"] = int((~site_observed).sum())
        valid &= site_observed
    for column in design_covariates:
        if column in {"age", "bmi", "pmi", "log10_total_counts", "juvenile_age"}:
            values = pd.to_numeric(metadata[column], errors="coerce")
            observed = values.notna() & np.isfinite(values)
        else:
            values = metadata[column].astype("string").str.strip().str.lower()
            observed = values.notna() & ~values.isin(_UNKNOWN)
        missing_by_covariate[column] = int((~observed).sum())
        valid &= observed
    metadata = metadata.loc[valid].copy()
    details.update({
        "n_samples_before_complete_case_filter": n_samples_before_complete_case_filter,
        "n_samples_excluded_missing_design_covariates": int((~valid).sum()),
        "missing_values_by_design_covariate": missing_by_covariate,
    })
    for covariate in covariates:
        support_covariate = "age" if covariate in {"adult_age", "juvenile_age"} else covariate
        if not _has_covariate_variation(metadata, support_covariate):
            details["reason"] = f"{covariate} has fewer than two observed values"
            return details
    if metadata.empty:
        details["reason"] = "no samples have complete values for this model"
        return details
    if has_site_term and metadata["study_site"].nunique() < 2:
        # A single-site fit remains estimable without a redundant batch term.
        has_site_term = False
    design_covariates = [
        covariate for covariate in design_covariates
        if covariate in covariates or _has_covariate_variation(metadata, covariate)
    ]
    design_terms = (["study_site"] if has_site_term else []) + design_covariates
    design = "~ " + " + ".join(design_terms)
    details["design"] = design

    zero_library_samples = []
    while True:
        studies = sorted(metadata["study"].astype(str).unique())
        study_sample_counts = {
            str(key): int(value)
            for key, value in metadata.groupby("study", observed=True).size().items()
        }
        study_site_sample_counts = {
            str(key): int(value)
            for key, value in metadata.groupby("study_site", observed=True).size().items()
        }
        details.update({
            "studies": studies,
            "study_sample_counts": study_sample_counts,
            "study_sites": sorted(metadata["study_site"].astype(str).unique()),
            "study_site_sample_counts": study_site_sample_counts,
            "n_samples": len(metadata),
        })
        var_mask = _availability_mask(adata.var, studies, context=f"{cell_type}/{model_name}")
        genes = adata.var_names[var_mask]
        if len(genes) == 0:
            details["reason"] = "no genes are available in every study included in this fit"
            return details

        # The order of pseudobulk rows in the AnnData object matches obs/metadata.
        row_positions = obs.index.get_indexer(metadata.index)
        col_positions = adata.var_names.get_indexer(genes)
        count_values = _matrix_to_counts(
            adata.X[row_positions, :][:, col_positions], context=f"{cell_type}/{model_name}"
        )
        nonzero_gene = count_values.sum(axis=0) > 0
        count_values = count_values[:, nonzero_gene]
        genes = genes[nonzero_gene]
        if len(genes) == 0:
            details["reason"] = "all genes in the analysis universe have zero counts"
            return details
        nonzero_library = count_values.sum(axis=1) > 0
        if nonzero_library.all():
            details["n_all_zero_genes_excluded"] = int((~nonzero_gene).sum())
            break
        zero_library_metadata = metadata.iloc[np.flatnonzero(~nonzero_library)]
        zero_library_samples.extend(
            {
                "pseudobulk_id": str(index),
                "study": str(row["study"]),
                "sample": str(row["sample"]),
            }
            for index, row in zero_library_metadata.iterrows()
        )
        metadata = metadata.iloc[np.flatnonzero(nonzero_library)].copy()
        if metadata.empty:
            details["reason"] = "all samples have zero counts over the fit's gene universe"
            return details
    if zero_library_samples:
        details["n_zero_library_samples_excluded"] = len(zero_library_samples)
        details["zero_library_samples_excluded"] = zero_library_samples
    if has_site_term and metadata["study_site"].nunique() < 2:
        design = "~ " + " + ".join(design_covariates)
        details["design"] = design
    try:
        residuals_path = (
            output_dir / slugify(cell_type) / "combined" / "age_bin_pearson_residuals.npz"
            if save_pearson_residuals else None
        )
        cook_counts_path = (
            output_dir / slugify(cell_type) / "combined" / "cook_replacement_counts.csv"
            if model_name == "merged" else None
        )
        results_by_covariate = _fit_covariate_model(
            count_values,
            genes,
            metadata,
            design=design,
            covariates=covariates,
            alpha=alpha,
            cpus=cpus,
            pearson_residuals_path=residuals_path,
            cook_replacement_counts_path=cook_counts_path,
            additional_contrasts=additional_contrasts,
        )
    except _NonEstimableModel as exc:
        details.update({"status": "skipped", "reason": str(exc)})
        return details
    except Exception as exc:  # noqa: BLE001 - report one failed fit and continue other models
        details.update({"status": "failed", "error": f"{type(exc).__name__}: {exc}"})
        return details

    cell_type_dir = output_dir / slugify(cell_type)
    paths = {}
    test_only = test_mode or synthetic_test_data
    for covariate, result in results_by_covariate.items():
        result.insert(0, "cell_type", cell_type)
        result.insert(1, "model", model_name)
        result.insert(2, "study", study if study is not None else "all")
        result.insert(3, "analysis_mode", "test_only" if test_only else "standard")
        result.insert(
            4,
            "interpretation_warning",
            _SYNTHETIC_DATA_WARNING if synthetic_test_data else (
                _TEST_MODE_WARNING if test_mode else ""
            ),
        )
        result["studies_included"] = ";".join(studies)
        result["study_sample_counts"] = json.dumps(study_sample_counts, sort_keys=True)
        result["study_sites_included"] = ";".join(
            sorted(metadata["study_site"].astype(str).unique())
        )
        result["study_site_sample_counts"] = json.dumps(
            study_site_sample_counts, sort_keys=True
        )
        result["design"] = design
        result["n_samples_model"] = len(metadata)
        result["n_samples_before_complete_case_filter"] = n_samples_before_complete_case_filter
        result["n_samples_excluded_missing_design_covariates"] = int((~valid).sum())
        destination = _model_result_path(
            cell_type_dir, model_name=model_name, covariate=covariate, study=study
        )
        destination.parent.mkdir(parents=True, exist_ok=True)
        result.to_csv(destination, index=False)
        paths[covariate] = str(destination.relative_to(output_dir))

    # Keep the established age-result path in the summary fields while
    # indexing every fitted contrast explicitly for reports and downstream tools.
    primary_covariate = "age" if "age" in paths else next(iter(paths), None)
    details["results_by_covariate"] = paths
    if cook_counts_path is not None:
        details["cook_replacement_counts"] = str(cook_counts_path.relative_to(output_dir))
    if model_name == "developmental":
        support_columns = [
            column for column in ("sample", "study", "study_site", "age", "sex")
            if column in metadata
        ]
        support_samples = metadata[support_columns].copy()
        support_samples.insert(0, "pseudobulk_id", metadata.index.astype(str))
        support_path = cell_type_dir / "developmental" / "age_support_samples.csv"
        support_path.parent.mkdir(parents=True, exist_ok=True)
        support_samples.to_csv(support_path, index=False)
        details["age_support_samples"] = str(support_path.relative_to(output_dir))
    if save_pearson_residuals and residuals_path is not None:
        details["pearson_residuals"] = str(residuals_path.relative_to(output_dir))
        details["pearson_residual_sample_metadata"] = str(
            residuals_path.with_name("age_bin_pearson_residuals_samples.csv")
            .relative_to(output_dir)
        )
    details["results"] = paths.get(primary_covariate) if primary_covariate else None
    if not paths:
        return details
    significant = {}
    for covariate, result in results_by_covariate.items():
        significant[covariate] = int((result["padj"] < alpha).sum())
    details.update(
        {
            "status": "complete",
            "n_genes": len(genes),
            "n_significant_adjusted_p_lt_alpha": significant.get(primary_covariate, 0),
            "n_significant_by_covariate": significant,
        }
    )
    return details


def _model_result_path(
    cell_type_dir: Path,
    *,
    model_name: str,
    covariate: str,
    study: str | None = None,
) -> Path:
    """Return a model-specific path so parallel fits cannot overwrite results."""
    if model_name == "per_study":
        study_slug = slugify(study or "unknown-study")
        if covariate == "age":
            return cell_type_dir / "per_study" / f"{study_slug}.csv"
        return cell_type_dir / "per_study" / covariate / f"{study_slug}.csv"
    if model_name == "merged":
        if covariate == "age":
            return cell_type_dir / "merged.csv"
        return cell_type_dir / "combined" / f"{covariate}.csv"
    if model_name == "developmental":
        if covariate == "age":
            return cell_type_dir / "developmental.csv"
        return cell_type_dir / "developmental" / f"{covariate}.csv"
    if covariate == "age":
        return cell_type_dir / f"{model_name}.csv"
    return cell_type_dir / "combined" / f"{covariate}.csv"


def _write_age_model_diagnostics(
    *, adata, obs: pd.DataFrame, metadata: pd.DataFrame, cell_type: str, output_dir: Path
) -> Path | None:
    """Write the sample-level inputs needed for one shared-age-fit diagnostic figure."""
    if metadata.empty:
        return None
    studies = sorted(metadata["study"].astype(str).unique())
    var_mask = _availability_mask(adata.var, studies, context=f"{cell_type}/merged diagnostics")
    genes = adata.var_names[var_mask]
    if len(genes) == 0:
        return None
    row_positions = obs.index.get_indexer(metadata.index)
    col_positions = adata.var_names.get_indexer(genes)
    counts = _matrix_to_counts(
        adata.X[row_positions, :][:, col_positions], context=f"{cell_type}/merged diagnostics"
    )
    diagnostic_columns = [
        "study", "study_site", "sample", "age", "sex", "n_cells", "total_counts",
        "log10_total_counts",
        *[column for column in metadata if column not in {
            "study", "study_site", "sample", "subject", "age", "sex", "n_cells",
            "total_counts", "library_size", "detected_genes", "log10_total_counts",
        }],
    ]
    diagnostics = metadata[diagnostic_columns].copy()
    diagnostics.insert(0, "pseudobulk_id", diagnostics.index.astype(str))
    diagnostics["counts_in_age_gene_intersection"] = counts.sum(axis=1, dtype=np.int64)
    diagnostics["genes_in_age_intersection"] = len(genes)
    destination = output_dir / slugify(cell_type) / "age_model_diagnostics.csv"
    destination.parent.mkdir(parents=True, exist_ok=True)
    diagnostics.to_csv(destination, index=False)
    return destination


def _prepare_developmental_metadata(
    obs: pd.DataFrame,
    inclusion: dict,
    comparison: dict,
    *,
    test_mode: bool,
    retain_adults: bool = False,
) -> tuple[pd.DataFrame, dict, dict[str, int], list[dict]]:
    """Apply ordinary DE eligibility to the juvenile/adult age comparison."""
    developmental_inclusion = {
        **inclusion,
        "minimum_age_years_inclusive": comparison["minimum_age_years_inclusive"],
    }
    metadata, exclusions, excluded = _prepare_metadata(
        obs, developmental_inclusion, test_mode=test_mode
    )
    maximum_age = comparison["maximum_age_years_exclusive"]
    at_or_above_maximum = metadata["age"] >= maximum_age
    support = {
        "minimum_age_years_inclusive": comparison["minimum_age_years_inclusive"],
        "maximum_age_years_exclusive": maximum_age,
        "n_samples_before_maximum_age_filter": len(metadata),
        "n_samples_excluded_at_or_above_maximum_age": int(
            0 if retain_adults else at_or_above_maximum.sum()
        ),
        "n_samples_retained": int(len(metadata) if retain_adults else (~at_or_above_maximum).sum()),
    }
    if retain_adults:
        support.update({
            "n_juvenile_samples": int((~at_or_above_maximum).sum()),
            "n_adult_samples": int(at_or_above_maximum.sum()),
            "model_scope": "all eligible ages with shared study-site intercepts",
        })
        return metadata, support, exclusions, excluded
    return metadata.loc[~at_or_above_maximum].copy(), support, exclusions, excluded


def _prepare_alzheimer_metadata(
    obs: pd.DataFrame,
    inclusion: dict,
    *,
    test_mode: bool,
    age_trajectory_settings: AgeTrajectorySettings,
) -> tuple[pd.DataFrame, dict]:
    """Prepare adult brain samples, using explicit AD positives as the case group.

    Studies without any reported Alzheimer status are excluded. Once a study has
    reported status, only explicit positive values define AD; other sample values
    are treated as the comparison group as requested for this analysis.
    """
    if "alzheimer_disease_status" not in obs.columns:
        return pd.DataFrame(index=obs.index), {
            "n_studies_with_reported_status": 0,
            "n_eligible_samples_in_supported_studies": 0,
            "n_ad_samples": 0,
            "n_comparison_samples": 0,
            "reason": "no study reports Alzheimer disease status",
        }

    observed_ages = pd.to_numeric(obs["age"], errors="coerce")
    finite_ages = observed_ages.loc[np.isfinite(observed_ages)]
    minimum_observed_age = min(0.0, float(finite_ages.min())) if not finite_ages.empty else 0.0
    adult_inclusion = {
        **inclusion,
        "minimum_age_years_inclusive": minimum_observed_age,
        "exclude_positive_diagnosis_fields_by_study": {},
    }
    metadata, _, _ = _prepare_metadata(obs, adult_inclusion, test_mode=test_mode)
    raw_status = obs["alzheimer_disease_status"].astype("string").str.strip().str.casefold()
    unreported_status = _UNKNOWN | {"na", "n/a", "not assessed", "not available", "not reported"}
    reported = raw_status.notna() & ~raw_status.isin(unreported_status)
    studies_with_status = {
        str(study)
        for study in obs.loc[reported, "study"].dropna().astype(str).unique()
    }
    eligible_studies = metadata["study"].astype(str).isin(studies_with_status)
    metadata = metadata.loc[eligible_studies].copy()
    n_status_eligible_samples = len(metadata)
    n_excluded_at_or_below_20 = int((metadata["age"] <= 20).sum())
    metadata = metadata.loc[metadata["age"] > 20].copy()
    age_ceiling = float(age_trajectory_settings.strict_age_cutoff_exclusive)
    n_excluded_at_or_above_ceiling = int((metadata["age"] >= age_ceiling).sum())
    metadata = metadata.loc[metadata["age"] < age_ceiling].copy()
    explicit_positive = raw_status.isin({"yes", "positive", "true", "1"})
    metadata["alzheimer_disease"] = pd.Categorical(
        np.where(explicit_positive.reindex(metadata.index).fillna(False), "ad", "control"),
        categories=["control", "ad"],
    )
    bin_width = int(age_trajectory_settings.bin_width_years)
    age_bin_starts = (np.floor(metadata["age"] / bin_width) * bin_width).astype(int)
    metadata["age_bin"] = age_bin_starts.map(
        lambda start: f"{start}-{start + bin_width}"
    )
    observed_bins = sorted(
        metadata["age_bin"].astype(str).unique(),
        key=lambda age_bin: int(age_bin.split("-", maxsplit=1)[0]),
    )
    metadata["age_bin"] = pd.Categorical(
        metadata["age_bin"], categories=observed_bins, ordered=True,
    )
    age_bin_counts = {
        str(age_bin): int(count)
        for age_bin, count in metadata["age_bin"].value_counts(sort=False).items()
    }
    support = {
        "n_studies_with_reported_status": len(studies_with_status),
        "studies_with_reported_status": sorted(studies_with_status),
        "n_studies_in_model": int(metadata["study"].nunique()),
        "n_samples_before_age_filter_in_supported_studies": n_status_eligible_samples,
        "n_eligible_samples_in_supported_studies": len(metadata),
        "n_samples_excluded_at_age_20_or_below": n_excluded_at_or_below_20,
        "n_samples_excluded_at_or_above_age_ceiling": n_excluded_at_or_above_ceiling,
        "n_samples_with_explicit_status": int(
            reported.reindex(metadata.index).fillna(False).sum()
        ),
        "n_ad_samples": int((metadata["alzheimer_disease"] == "ad").sum()),
        "n_comparison_samples": int((metadata["alzheimer_disease"] == "control").sum()),
        "model_scope": (
            "eligible ages >20 and <"
            f"{age_ceiling:g} in studies with reported Alzheimer status"
        ),
        "comparison_rule": "explicit positive status is AD; all other eligible sample values are control",
        "age_bin_support": {
            "status": "ready" if not metadata.empty else "skipped",
            "reason": None if not metadata.empty else "no eligible samples fall in the adult age range",
            "bin_width_years": bin_width,
            "strict_age_cutoff_exclusive": age_ceiling,
            "age_bin_counts": age_bin_counts,
            "retained_bins": observed_bins,
            "n_samples_retained": len(metadata),
        },
    }
    if not studies_with_status:
        support["reason"] = "no study has any reported Alzheimer disease status"
    elif metadata["alzheimer_disease"].nunique() < 2:
        support["reason"] = "both AD-positive and comparison samples are required"
    return metadata, support


def _load_pseudobulk(input_path: Path, pipeline: dict, *, backed: bool = False):
    """Load and validate the merged pseudobulk input and its configured labels."""
    import anndata as ad

    spec = {**pipeline["differential_expression"], "split_by": "harmonized_celltype"}
    if spec["method"] != "pydeseq2":
        raise ValueError("Only the configured PyDESeq2 method is supported")
    split_by = "harmonized_celltype"
    adata = ad.read_h5ad(input_path, backed="r") if backed else ad.read_h5ad(input_path)
    try:
        required = {
            "study", "study_site", "sample", "age", "sex", "n_cells", "total_counts", split_by,
        }
        missing = sorted(required - set(adata.obs.columns))
        if missing:
            raise ValueError(f"{input_path}: pseudobulk metadata columns are missing: {missing}")
        if not adata.obs_names.is_unique:
            raise ValueError(f"{input_path}: pseudobulk identifiers must be unique")
        if not adata.var_names.is_unique:
            raise ValueError(f"{input_path}: gene identifiers must be unique")
        labels = adata.obs[split_by].astype("string")
        if labels.isna().any() or (labels.str.strip() == "").any():
            raise ValueError(f"{input_path}: split column {split_by!r} contains missing labels")
    except Exception:
        if backed:
            adata.file.close()
        raise
    return adata, spec, labels


def _cell_type_index(labels: pd.Series) -> list[tuple[str, str]]:
    """Return sorted cell-type labels with unique, stable output slugs."""
    used_slugs: dict[str, str] = {}
    cell_types = []
    for cell_type in sorted(labels.unique().tolist()):
        label = str(cell_type)
        slug = slugify(label)
        if slug in used_slugs and used_slugs[slug] != label:
            raise ValueError(
                f"AIFI L2 labels collide as output names: {used_slugs[slug]!r} and {label!r}"
            )
        used_slugs[slug] = label
        cell_types.append((slug, label))
    return cell_types


def _sample_abundance_input(
    obs: pd.DataFrame, parent_map: dict[str, str], cell_type: str,
    label_column: str = "harmonized_celltype",
    additional_metadata_columns: list[str] | None = None,
) -> pd.DataFrame:
    """Create one abundance row per observed sample, including zero-count types."""
    required = {"study", "sample", "age", "n_cells", label_column}
    missing = required - set(obs)
    if missing:
        raise ValueError(f"Pseudobulk observations lack abundance metadata: {sorted(missing)}")
    columns = required | {
        column for column in ("tissue", "study_site", "subject", "sex", "bmi", "pmi", "cmv",
                              "smoking_status", "genetic_ancestry")
        if column in obs
    }
    columns.update(
        column for column in (additional_metadata_columns or []) if column in obs
    )
    result = obs.loc[:, sorted(columns)].copy()
    l2 = result[label_column].astype(str)
    parents = l2.map(parent_map)
    if parents.isna().any():
        unknown = sorted(l2.loc[parents.isna()].unique())
        raise ValueError(f"Missing parent mapping for cell types: {unknown}")
    result["cell_type_parent"] = parents.astype(str)
    result["n_cells"] = pd.to_numeric(result["n_cells"], errors="raise")
    sample_keys = ["study", "sample"]
    parent = parent_map.get(cell_type)
    if parent is None:
        raise ValueError(f"Missing parent mapping for: {[cell_type]}")

    metadata_columns = [
        column for column in ("tissue", "age", "study_site", "subject", "sex", "bmi", "pmi", "cmv",
                              "smoking_status", "genetic_ancestry",
                              *(additional_metadata_columns or []))
        if column in result
    ]
    grouped_samples = result.groupby(sample_keys, observed=True)
    for column in metadata_columns:
        inconsistent = grouped_samples[column].nunique(dropna=False) > 1
        if inconsistent.any():
            raise ValueError(f"{column} must be constant within each study × sample")
    sample_metadata = grouped_samples[metadata_columns].first()
    sample_metadata["n_cells_in_sample"] = grouped_samples["n_cells"].sum().astype(int)

    parent_counts = (
        result.loc[result["cell_type_parent"] == parent]
        .groupby(sample_keys, observed=True)["n_cells"]
        .sum().astype(int).rename("n_cells_in_sample_l1_parent")
    )
    type_counts = (
        result.loc[l2 == cell_type]
        .groupby(sample_keys, observed=True)["n_cells"]
        .sum().astype(int).rename("n_cells")
    )
    abundance = sample_metadata.join(parent_counts).join(type_counts)
    abundance[["n_cells_in_sample_l1_parent", "n_cells"]] = abundance[
        ["n_cells_in_sample_l1_parent", "n_cells"]
    ].fillna(0).astype(int)
    abundance[label_column] = cell_type
    abundance["cell_type_parent"] = parent
    return abundance.reset_index()


def _abundance_parent_map(
    pipeline: dict, tissue: str, labels: pd.Series, hierarchy: dict[str, str],
) -> dict[str, str]:
    """Resolve the configured compartment denominator for one tissue."""
    settings = tissue_settings(pipeline, tissue).get(
        "abundance_parent", {"mode": "cell_type_hierarchy"},
    )
    mode = settings["mode"]
    if mode == "cell_type_hierarchy":
        mapping_name = settings.get("mapping")
        if mapping_name is None:
            return hierarchy
        mapping = pipeline.get("cell_type_analysis", {}).get(mapping_name)
        if not isinstance(mapping, dict):
            raise ValueError(
                f"{tissue!r} abundance parent mapping is not configured: {mapping_name!r}"
            )
        missing = sorted(set(labels.dropna().astype(str).unique()) - set(mapping))
        if missing:
            raise ValueError(
                f"{tissue!r} abundance parent mapping lacks cell types: {missing}"
            )
        return mapping
    if mode == "tissue":
        label = str(settings["label"])
        return {str(cell_type): label for cell_type in labels.dropna().unique()}
    raise ValueError(f"Unsupported abundance parent mode for {tissue!r}: {mode!r}")


def list_pseudobulk_cell_types(input_path: Path, pipeline: dict) -> list[tuple[str, str]]:
    """List configured split labels without loading the expression matrix."""
    adata, _, labels = _load_pseudobulk(input_path, pipeline, backed=True)
    try:
        return _cell_type_index(labels)
    finally:
        adata.file.close()


def _fit_per_study_age_models(
    *,
    adata,
    obs: pd.DataFrame,
    metadata: pd.DataFrame,
    cell_type: str,
    spec: dict,
    optional_covariates: list[str],
    selected_optional_covariates_by_study: dict[str, list[str]],
    optional_covariate_selection_by_study: dict[str, list[dict]],
    cpus: int,
    output_dir: Path,
    test_mode: bool,
    synthetic_test_data: bool,
) -> list[dict]:
    """Fit each study's maximal supported age model in stable study order."""
    models = []
    for study in sorted(metadata["study"].astype(str).unique()):
        study_metadata = metadata.loc[metadata["study"].astype(str) == study].copy()
        selected_optional = selected_optional_covariates_by_study.get(study, [])
        covariates = _maximal_per_study_covariates(study_metadata, selected_optional)
        model = _run_model(
            adata=adata,
            obs=obs,
            metadata=study_metadata,
            cell_type=cell_type,
            model_name="per_study",
            study=study,
            design=_design_with_covariates(spec["per_study_design"], covariates),
            covariates=covariates,
            alpha=spec["alpha"],
            cpus=cpus,
            output_dir=output_dir,
            test_mode=test_mode,
            synthetic_test_data=synthetic_test_data,
        )
        model["optional_covariates"] = [
            covariate for covariate in optional_covariates
            if covariate in covariates
        ]
        model["optional_covariate_selection"] = optional_covariate_selection_by_study.get(
            study, []
        )
        models.append(model)
    return models


def _run_cell_type_differential_expression(
    adata,
    spec: dict,
    labels: pd.Series,
    output_dir: Path,
    *,
    pipeline: dict,
    cell_type: str,
    parent_map: dict[str, str],
    cpus: int,
    test_mode: bool,
    synthetic_test_data: bool,
) -> dict:
    """Fit one maximal per-study model and covariate-specific combined models."""
    slug = slugify(cell_type)
    selected = labels == cell_type
    type_adata = adata[selected.to_numpy(), :]
    type_obs = type_adata.obs.copy()
    type_output_dir = output_dir / slug
    type_output_dir.mkdir(parents=True, exist_ok=True)
    label_column = spec["split_by"]
    tissues = type_obs["tissue"].astype(str).unique() if "tissue" in type_obs else []
    if len(tissues) > 1:
        raise ValueError(f"{cell_type!r}: expected a single tissue, found {sorted(tissues)}")
    tissue = str(tissues[0]) if len(tissues) else "blood"
    parent_map = _abundance_parent_map(pipeline, tissue, labels, parent_map)
    sample_inclusion = spec["sample_inclusion"]
    diagnosis_columns = list(dict.fromkeys(
        column for columns in sample_inclusion.get(
            "exclude_positive_diagnosis_fields_by_study", {}
        ).values() for column in columns
    ))
    abundance_obs = _sample_abundance_input(
        adata.obs, parent_map, cell_type, label_column,
        additional_metadata_columns=diagnosis_columns,
    )
    abundance_obs.to_csv(type_output_dir / "abundance_input.tsv", sep="\t", index=False)
    per_study_expression, balanced_expression = reference_expression(
        type_adata, spec, cell_type=cell_type, test_mode=test_mode
    )
    per_study_expression.to_csv(type_output_dir / "reference_expression_per_study.csv", index=False)
    balanced_expression.to_csv(type_output_dir / "reference_expression.csv", index=False)
    (type_output_dir / "reference_expression_metadata.json").write_text(json.dumps({
        "reference_bin_start_age": spec["age_trajectory"]["reference_bin_start_age"],
        "bin_width_years": spec["age_trajectory"]["bin_width_years"],
        "method": "expm1(equal-study mean of per-study mean log1p(CPM))",
        "denominator": "sum of measured pseudobulk gene counts per sample",
        "pseudocount_cpm": 1,
        "sample_inclusion": spec["sample_inclusion"],
        "minimum_cells_filter_enabled": not test_mode,
    }, indent=2) + "\n", encoding="utf-8")
    metadata, exclusions, excluded_samples = _prepare_metadata(
        type_obs, spec["sample_inclusion"], test_mode=test_mode
    )
    optional_covariates = spec["optional_covariates_by_tissue"][tissue]
    minimum_covariate_coverage = float(spec["optional_covariate_minimum_coverage"])
    selected_optional_covariates_by_study, optional_covariate_selection_by_study = (
        _select_study_optional_covariates(
            abundance_obs,
            sample_inclusion,
            optional_covariates,
            minimum_coverage=minimum_covariate_coverage,
        )
    )
    item = {
        "cell_type": cell_type,
        "slug": slug,
        "tissue": str(type_obs["tissue"].astype(str).iloc[0]) if "tissue" in type_obs else "blood",
        "optional_covariates": optional_covariates,
        "optional_covariate_minimum_coverage": minimum_covariate_coverage,
        "optional_covariate_selection_population": (
            "adult study samples with valid study, sample, study_site, and sex, "
            "after configured subject and positive-diagnosis exclusions; before "
            "cell-type cell-count filtering"
        ),
        "n_pseudobulks": int(type_adata.n_obs),
        "metadata_exclusions": exclusions,
        "excluded_samples": excluded_samples,
        "models": [],
    }
    diagnostics_path = _write_age_model_diagnostics(
        adata=type_adata,
        obs=type_obs,
        metadata=metadata,
        cell_type=cell_type,
        output_dir=output_dir,
    )
    if diagnostics_path is not None:
        item["age_model_diagnostics"] = str(diagnostics_path.relative_to(output_dir))
    missing_configured_covariates = set(optional_covariates) - set(type_obs.columns)
    if missing_configured_covariates:
        raise ValueError(
            f"{tissue!r} optional covariates are absent from pseudobulk metadata: "
            f"{sorted(missing_configured_covariates)}"
        )
    item["models"].extend(_fit_per_study_age_models(
        adata=type_adata,
        obs=type_obs,
        metadata=metadata,
        cell_type=cell_type,
        spec=spec,
        optional_covariates=optional_covariates,
        selected_optional_covariates_by_study=selected_optional_covariates_by_study,
        optional_covariate_selection_by_study=optional_covariate_selection_by_study,
        cpus=cpus,
        output_dir=output_dir,
        test_mode=test_mode,
        synthetic_test_data=synthetic_test_data,
    ))
    core_covariates = [
        covariate for covariate in ("age", "sex", "log10_total_counts")
        if _has_covariate_variation(metadata, covariate)
    ] or ["age", "sex"]
    item["models"].append(
        _run_model(
            adata=type_adata,
            obs=type_obs,
            metadata=metadata,
            cell_type=cell_type,
            model_name="merged",
            study=None,
            design=spec["merged_design"],
            covariates=core_covariates,
            alpha=spec["alpha"],
            cpus=cpus,
            output_dir=output_dir,
            test_mode=test_mode,
            synthetic_test_data=synthetic_test_data,
        )
    )
    comparison = spec["developmental_adult_comparison"]
    developmental_metadata, developmental_support, _, _ = _prepare_developmental_metadata(
        type_obs,
        spec["sample_inclusion"],
        comparison,
        test_mode=test_mode,
        retain_adults=True,
    )
    developmental_metadata["juvenile"] = pd.Categorical(
        np.where(
            developmental_metadata["age"] < comparison["maximum_age_years_exclusive"],
            "juvenile", "adult",
        ),
        categories=["adult", "juvenile"],
    )
    juvenile_age_boundary = float(comparison["maximum_age_years_exclusive"])
    developmental_metadata["juvenile_age"] = (
        (developmental_metadata["age"] - juvenile_age_boundary)
        * (developmental_metadata["juvenile"] == "juvenile").astype(float)
    )
    developmental_covariates = ["adult_age", "juvenile_age"]
    age_25_vs_5_contrast = {
        "age": 20.0,
        "juvenile[T.juvenile]": -1.0,
        "juvenile_age": juvenile_age_boundary - 5.0,
    }
    developmental_fit = _run_model(
        adata=type_adata,
        obs=type_obs,
        metadata=developmental_metadata,
        cell_type=cell_type,
        model_name="developmental",
        study=None,
        design=f"{spec['merged_design']} + juvenile + juvenile_age",
        covariates=developmental_covariates,
        alpha=spec["alpha"],
        cpus=cpus,
        output_dir=output_dir,
        test_mode=test_mode,
        synthetic_test_data=synthetic_test_data,
        additional_contrasts={
            "age_25_vs_5": age_25_vs_5_contrast,
        },
    )
    developmental_fit.update({
        "purpose": "developmental_adult_effect_comparison",
        "developmental_age_range": developmental_support,
    })
    item["models"].append(developmental_fit)
    if tissue == "brain":
        alzheimer_metadata, alzheimer_support = _prepare_alzheimer_metadata(
            type_obs,
            spec["sample_inclusion"],
            test_mode=test_mode,
            age_trajectory_settings=AgeTrajectorySettings.from_mapping(
                spec["age_trajectory"]
            ),
        )
        alzheimer_fit = _run_model(
            adata=type_adata,
            obs=type_obs,
            metadata=alzheimer_metadata,
            cell_type=cell_type,
            model_name="alzheimer_disease",
            study=None,
            design=f"{age_trajectory_design(spec)} + alzheimer_disease",
            covariates=["alzheimer_disease"],
            alpha=spec["alpha"],
            cpus=cpus,
            output_dir=output_dir,
            test_mode=test_mode,
            synthetic_test_data=synthetic_test_data,
        )
        alzheimer_fit.update({
            "purpose": "alzheimer_disease_effect",
            "alzheimer_disease_support": alzheimer_support,
        })
        if alzheimer_support.get("reason") and alzheimer_fit["status"] == "skipped":
            alzheimer_fit["reason"] = alzheimer_support["reason"]
        item["models"].append(alzheimer_fit)
    for covariate in optional_covariates:
        if covariate not in metadata:
            continue
        item["models"].append(
            _run_model(
                adata=type_adata,
                obs=type_obs,
                metadata=metadata,
                cell_type=cell_type,
                model_name="combined",
                study=None,
                design=f"{spec['merged_design']} + {covariate}",
                covariates=[covariate],
                alpha=spec["alpha"],
                cpus=cpus,
                output_dir=output_dir,
                test_mode=test_mode,
                synthetic_test_data=synthetic_test_data,
            )
        )
    trajectory_settings = AgeTrajectorySettings.from_mapping(spec["age_trajectory"])
    trajectory_metadata, trajectory_support = prepare_age_trajectory_metadata(
        metadata, trajectory_settings
    )
    if trajectory_metadata is None:
        trajectory_fit = {
            "model": "combined",
            "purpose": "age_trajectory",
            "study": None,
            "design": age_trajectory_design(spec),
            "covariates": ["age_bin"],
            "n_samples": trajectory_support["n_samples_retained"],
            "status": "skipped",
            "reason": trajectory_support["reason"],
        }
    else:
        trajectory_fit = _run_model(
            adata=type_adata,
            obs=type_obs,
            metadata=trajectory_metadata,
            cell_type=cell_type,
            model_name="combined",
            study=None,
            design=age_trajectory_design(spec),
            covariates=["age_bin"],
            alpha=spec["alpha"],
            cpus=cpus,
            output_dir=output_dir,
            test_mode=test_mode,
            synthetic_test_data=synthetic_test_data,
            save_pearson_residuals=True,
        )
        trajectory_fit["purpose"] = "age_trajectory"
        if trajectory_fit["status"] == "complete":
            trajectory_support["status"] = "complete"
        else:
            trajectory_support["status"] = "skipped"
            trajectory_support["reason"] = trajectory_fit.get("reason", "age-bin model did not fit")
    trajectory_fit.update({
        key: value for key, value in trajectory_support.items()
        if key not in {"status", "reason"}
    })
    item["models"].append(trajectory_fit)
    item["age_trajectory"] = {
        key: trajectory_support.get(key)
        for key in (
            "status", "reason", "reference_bin", "bin_width_years",
            "strict_age_cutoff_exclusive", "samples_excluded_by_age_cutoff",
            "n_samples_after_age_cutoff", "manually_excluded_age_bins",
            "samples_in_manually_excluded_bins", "age_bin_counts_before_filtering",
            "minimum_samples_per_bin", "minimum_bins", "age_bin_counts",
            "retained_bins", "dropped_bins", "samples_in_dropped_bins",
            "n_samples_retained", "reference_samples_by_study",
            "samples_by_study_and_bin",
        )
        if key in trajectory_support
    }
    type_metadata = {
        "kind": "pseudobulk_differential_expression_cell_type_metadata",
        "cell_type": cell_type,
        "tissue": str(type_obs["tissue"].astype(str).iloc[0]) if "tissue" in type_obs else "blood",
        "optional_covariates": optional_covariates,
        "optional_covariate_minimum_coverage": minimum_covariate_coverage,
        "optional_covariate_selection_population": item[
            "optional_covariate_selection_population"
        ],
        "optional_covariate_selection_by_study": optional_covariate_selection_by_study,
        "analysis_mode": "test_only" if test_mode or synthetic_test_data else "standard",
        "test_mode": test_mode,
        "synthetic_test_data": synthetic_test_data,
        "interpretation_warning": (
            _SYNTHETIC_DATA_WARNING if synthetic_test_data else (
                _TEST_MODE_WARNING if test_mode else None
            )
        ),
        "sample_inclusion_configured": spec["sample_inclusion"],
        "sample_inclusion_applied": {
            **spec["sample_inclusion"],
            "minimum_cells_filter_enabled": not test_mode,
        },
        "age_trajectory": item.get("age_trajectory"),
        "metadata_exclusions": exclusions,
        "models": [
            {
                **model,
                "results_by_covariate": {
                    covariate: str(Path(path).relative_to(slug))
                    for covariate, path in model.get("results_by_covariate", {}).items()
                },
                **({
                    key: str(Path(model[key]).relative_to(slug))
                    for key in (
                        "pearson_residuals", "pearson_residual_sample_metadata",
                        "age_support_samples", "cook_replacement_counts",
                    ) if model.get(key)
                }),
            }
            for model in item["models"]
        ],
    }
    cell_type_dir = output_dir / slug
    (cell_type_dir / "run_metadata.json").write_text(json.dumps(type_metadata, indent=2) + "\n")
    (cell_type_dir / "cell_type_result.json").write_text(json.dumps(item, indent=2) + "\n")
    return item


def _write_differential_expression_manifest(
    input_path: Path,
    output_dir: Path,
    pipeline: dict,
    records: list[dict],
    *,
    test_mode: bool,
    synthetic_test_data: bool,
    per_type_output_dir: Path | None = None,
    allow_partial_results: bool = False,
) -> dict:
    """Write the stable top-level DE index after all cell-type tasks finish."""
    spec = pipeline["differential_expression"]
    split_by = "harmonized_celltype"
    output_dir.mkdir(parents=True, exist_ok=True)
    records = sorted(records, key=lambda item: item["cell_type"])
    if per_type_output_dir is not None:
        def published_path(slug: str, tissue: str, value: str) -> str:
            relative = Path(value)
            try:
                relative = relative.relative_to(slug)
            except ValueError:
                pass
            return (
                Path("../../per_type") / f"{tissue}-{slug}" / "differential_expression" / relative
            ).as_posix()

        published_records = copy.deepcopy(records)
        for item in published_records:
            slug = item["slug"]
            tissue = str(item["tissue"])
            for model in item.get("models", []):
                for key in ("results_by_covariate",):
                    model[key] = {
                        covariate: published_path(slug, tissue, value)
                        for covariate, value in model.get(key, {}).items()
                    }
                if model.get("results"):
                    model["results"] = published_path(slug, tissue, model["results"])
                for key in (
                    "pearson_residuals", "pearson_residual_sample_metadata",
                    "age_model_diagnostics", "age_support_samples",
                ):
                    if model.get(key):
                        model[key] = published_path(slug, tissue, model[key])
        records = published_records

    report = {
        "schema_version": 1,
        "kind": "pseudobulk_differential_expression",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "input": str(input_path),
        "configuration_sha256": config_digest(pipeline),
        "method": "PyDESeq2",
        "method_version": version("pydeseq2"),
        "split_by": split_by,
        "alpha": spec["alpha"],
        "analysis_mode": "test_only" if test_mode or synthetic_test_data else "standard",
        "test_mode": test_mode,
        "synthetic_test_data": synthetic_test_data,
        "interpretation_warning": (
            _SYNTHETIC_DATA_WARNING if synthetic_test_data else (
                _TEST_MODE_WARNING if test_mode else None
            )
        ),
        "gene_universe": {
            "per_study": "genes available in that study",
            "merged": "intersection of genes available in all studies included in each cell-type fit",
        },
        "optional_covariates": spec["optional_covariates_by_tissue"][
            str(item["tissue"])
        ],
        "optional_covariate_minimum_coverage": spec[
            "optional_covariate_minimum_coverage"
        ],
        "sample_inclusion": spec["sample_inclusion"],
        "sample_inclusion_applied": {
            **spec["sample_inclusion"],
            "minimum_cells_filter_enabled": not test_mode,
        },
        "models": {
            "per_study": (
                "One maximal complete-case design per study: study_site when it varies, "
                "the configured age/sex terms, log10_total_counts, and configured optional "
                "covariates that meet the coverage threshold and vary among eligible adult "
                "study samples before cell-type filtering. The per-study selection is reused "
                "by both fraction model families."
            ),
            "merged": spec["merged_design"],
            "combined": (
                "One combined model per target covariate, adjusted for study_site, age, sex, "
                "and log10_total_counts; it uses complete cases from studies with recorded "
                "target values."
            ),
            "missing_values": (
                "A model excludes only samples missing a term in that model's design; exclusion "
                "counts are recorded with each fit."
            ),
        },
        "effect_scales": {
            "age": "log2 fold change per one-year increase",
            "bmi": "log2 fold change per one-unit increase in BMI",
            "log10_total_counts": "log2 fold change per one-unit increase in log10 pseudobulk total counts",
            "sex": "log2 fold change for the listed level versus female",
            "cmv": "log2 fold change for yes versus no CMV status",
        },
        "cell_types": records,
        "results_by_cell_type": {
            item["slug"]: {
                "cell_type": item["cell_type"],
                **({"directory": f"../../per_type/{item['tissue']}-{item['slug']}/differential_expression"}
                   if per_type_output_dir is not None else {}),
                "analysis_mode": "test_only" if test_mode or synthetic_test_data else "standard",
                "test_mode": test_mode,
                "synthetic_test_data": synthetic_test_data,
                "interpretation_warning": (
                    _SYNTHETIC_DATA_WARNING if synthetic_test_data else (
                        _TEST_MODE_WARNING if test_mode else None
                    )
                ),
                "per_study": [
                    {
                        "study": study,
                        "paths": {
                            covariate: path
                            for model in item["models"]
                            if model["model"] == "per_study"
                            and model.get("study") == study
                            and model.get("status") == "complete"
                            for covariate, path in model.get("results_by_covariate", {}).items()
                        },
                    }
                    for study in sorted({
                        model["study"] for model in item["models"]
                        if model["model"] == "per_study"
                    })
                ],
                "combined": {
                    covariate: path
                    for model in item["models"]
                    if model["model"] in {"merged", "combined"}
                    and model.get("status") == "complete"
                    for covariate, path in model.get("results_by_covariate", {}).items()
                },
                "merged": next(
                    (
                        model.get("results_by_covariate", {}).get("age")
                        for model in item["models"]
                        if model["model"] == "merged" and model.get("status") == "complete"
                    ), None,
                ),
                "fit_status": (
                    "complete"
                    if any(model.get("status") == "complete" for model in item["models"])
                    else "failed"
                    if any(model.get("status") == "failed" for model in item["models"])
                    else "no_estimable_models"
                ),
            }
            for item in records
        },
    }
    completed = sum(
        model["status"] == "complete"
        for cell_type in records
        for model in cell_type["models"]
    )
    failed = sum(
        model["status"] == "failed"
        for cell_type in records
        for model in cell_type["models"]
    )
    if completed:
        status = "partial" if failed else "complete"
    elif failed:
        status = "failed"
    else:
        status = "no_estimable_models"
    report.update(
        {"status": status, "models_completed": int(completed), "models_failed": int(failed)}
    )
    (output_dir / "differential_expression.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )
    if per_type_output_dir is not None:
        tissues = {str(item["tissue"]) for item in records}
        if len(tissues) != 1:
            raise ValueError(f"Expected one tissue in a per-tissue DE run, found {sorted(tissues)}")
        tissue = next(iter(tissues))
        per_type_output_dir.mkdir(parents=True, exist_ok=True)
        site_index = {
            "schema_version": 1,
            "kind": "site_differential_expression_index",
            "tissue": tissue,
            "cell_types": [
                {
                    "id": f"{tissue}-{item['slug']}",
                    "label": item["cell_type"],
                    "tissue": tissue,
                    "directory": f"{tissue}-{item['slug']}/differential_expression",
                }
                for item in records
            ],
        }
        manifest_dir = per_type_output_dir / "manifests"
        manifest_dir.mkdir(parents=True, exist_ok=True)
        (manifest_dir / f"{tissue}.json").write_text(
            json.dumps(site_index, indent=2) + "\n"
        )
    if not completed:
        raise RuntimeError("No per-study or merged differential-expression model completed")
    if failed and not allow_partial_results:
        raise RuntimeError(
            f"{failed} differential-expression model(s) failed; "
            "pass --allow-partial-results to accept partial output"
        )
    return report


def run_differential_expression(
    input_path: Path,
    output_dir: Path,
    pipeline: dict,
    *,
    cpus: int = 1,
    test_mode: bool = False,
    synthetic_test_data: bool = False,
    allow_partial_results: bool = False,
) -> dict:
    """Fit all cell types serially; retained for direct CLI/API use."""
    adata, spec, labels = _load_pseudobulk(input_path, pipeline)
    records = [
        _run_cell_type_differential_expression(
            adata, spec, labels, output_dir,
            pipeline=pipeline,
            cell_type=cell_type,
            parent_map=pipeline["cell_type_analysis"]["l2_parent_l1"],
            cpus=cpus,
            test_mode=test_mode,
            synthetic_test_data=synthetic_test_data,
        )
        for _, cell_type in _cell_type_index(labels)
    ]
    return _write_differential_expression_manifest(
        input_path, output_dir, pipeline, records,
        test_mode=test_mode,
        synthetic_test_data=synthetic_test_data,
        allow_partial_results=allow_partial_results,
    )


def run_cell_type_differential_expression(
    input_path: Path,
    output_dir: Path,
    pipeline: dict,
    *,
    cell_type: str,
    cpus: int = 1,
    test_mode: bool = False,
    synthetic_test_data: bool = False,
) -> dict:
    """Load the merged pseudobulk H5AD and fit one cell type in this task."""
    adata, spec, labels = _load_pseudobulk(input_path, pipeline)
    available = dict(_cell_type_index(labels))
    if cell_type not in available.values():
        raise ValueError(f"{input_path}: requested cell type is absent: {cell_type!r}")
    return _run_cell_type_differential_expression(
        adata, spec, labels, output_dir,
        pipeline=pipeline,
        cell_type=cell_type,
        parent_map=pipeline["cell_type_analysis"]["l2_parent_l1"],
        cpus=cpus,
        test_mode=test_mode,
        synthetic_test_data=synthetic_test_data,
    )


def combine_cell_type_differential_expression(
    input_path: Path,
    output_dir: Path,
    pipeline: dict,
    result_dirs: list[Path],
    *,
    test_mode: bool = False,
    synthetic_test_data: bool = False,
    per_type_output_dir: Path | None = None,
    allow_partial_results: bool = False,
) -> dict:
    """Collect parallel task results into the established DE output contract."""
    import shutil

    expected = dict(list_pseudobulk_cell_types(input_path, pipeline))
    records = []
    seen_slugs = set()
    output_dir.mkdir(parents=True, exist_ok=True)
    if per_type_output_dir is not None:
        per_type_output_dir.mkdir(parents=True, exist_ok=True)
    for result_dir in result_dirs:
        record_path = result_dir / "cell_type_result.json"
        if not record_path.is_file():
            raise FileNotFoundError(f"{result_dir}: missing cell_type_result.json")
        item = json.loads(record_path.read_text())
        slug = item.get("slug")
        cell_type = item.get("cell_type")
        if slug not in expected or expected[slug] != cell_type:
            raise ValueError(f"{result_dir}: unexpected cell-type result {cell_type!r}/{slug!r}")
        if slug in seen_slugs:
            raise ValueError(f"Duplicate cell-type result for {slug!r}")
        seen_slugs.add(slug)
        tissue = str(item["tissue"])
        item["tissue"] = tissue
        destination = (
            per_type_output_dir / f"{tissue}-{slug}" / "differential_expression"
            if per_type_output_dir is not None else output_dir / slug
        )
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copytree(result_dir, destination)
        records.append(item)
    missing = sorted(set(expected) - seen_slugs)
    if missing:
        raise ValueError(f"Missing cell-type DE results: {missing}")
    return _write_differential_expression_manifest(
        input_path, output_dir, pipeline, records,
        test_mode=test_mode,
        synthetic_test_data=synthetic_test_data,
        per_type_output_dir=per_type_output_dir,
        allow_partial_results=allow_partial_results,
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run per-study and combined PyDESeq2 covariate models on merged pseudobulk"
    )
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument(
        "--per-type-output-dir", type=Path,
        help="destination for collected per-cell-type DE artifacts when combining task results",
    )
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--tissue", required=True)
    parser.add_argument("--cpus", type=int, default=1)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--list-cell-types",
        action="store_true",
        help="write the configured pseudobulk cell-type labels and slugs as TSV",
    )
    mode.add_argument(
        "--cell-type",
        help="fit only this cell type after loading and subsetting the merged pseudobulk H5AD",
    )
    mode.add_argument(
        "--combine-cell-type-results",
        type=Path,
        nargs="+",
        metavar="DIRECTORY",
        help="combine directories emitted by parallel --cell-type tasks",
    )
    parser.add_argument(
        "--cell-types-output",
        type=Path,
        help="TSV destination required with --list-cell-types",
    )
    parser.add_argument(
        "--test-mode",
        action="store_true",
        help=(
            "bypass only the minimum-cells-per-pseudobulk filter to exercise "
            "small test fixtures; all outputs are marked test-only"
        ),
    )
    parser.add_argument(
        "--synthetic-test-data",
        action="store_true",
        help="label results as synthetic test data without bypassing production inclusion filters",
    )
    parser.add_argument(
        "--allow-partial-results",
        action="store_true",
        help="succeed when at least one DE model completes and some others fail",
    )
    args = parser.parse_args()
    if args.cpus < 1:
        parser.error("--cpus must be positive")
    pipeline = load_analysis_configuration(args.config)
    pipeline["differential_expression"]["split_by"] = tissue_settings(
        pipeline, args.tissue
    )["cell_type_column"]
    if args.list_cell_types:
        if args.cell_types_output is None:
            parser.error("--list-cell-types requires --cell-types-output")
        records = list_pseudobulk_cell_types(args.input, pipeline)
        args.cell_types_output.write_text(
            "".join(f"{slug}\t{cell_type}\n" for slug, cell_type in records)
        )
        LOGGER.info("Wrote %s pseudobulk cell types to %s", len(records), args.cell_types_output)
        return
    if args.output_dir is None:
        parser.error("--output-dir is required when fitting or combining DE results")
    if args.combine_cell_type_results is not None:
        combine_cell_type_differential_expression(
            args.input,
            args.output_dir,
            pipeline,
            args.combine_cell_type_results,
            test_mode=args.test_mode,
            synthetic_test_data=args.synthetic_test_data,
            per_type_output_dir=args.per_type_output_dir,
            allow_partial_results=args.allow_partial_results,
        )
    elif args.cell_type:
        run_cell_type_differential_expression(
            args.input,
            args.output_dir,
            pipeline,
            cell_type=args.cell_type,
            cpus=args.cpus,
            test_mode=args.test_mode,
            synthetic_test_data=args.synthetic_test_data,
        )
    else:
        run_differential_expression(
            args.input,
            args.output_dir,
            pipeline,
            cpus=args.cpus,
            test_mode=args.test_mode,
            synthetic_test_data=args.synthetic_test_data,
            allow_partial_results=args.allow_partial_results,
        )
    LOGGER.info("Differential-expression results written to %s", args.output_dir)


if __name__ == "__main__":
    main()
