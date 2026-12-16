"""Refit the merged DESeq2 model for one cell type and profile one gene."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import warnings
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.stats import t as student_t

from pbmc_pipeline.config import load_analysis_configuration
from pbmc_pipeline.covariates import categorical_levels
from pbmc_pipeline.differential_expression import (
    _UNKNOWN,
    _availability_mask,
    _center_continuous_design_columns,
    _has_covariate_variation,
    _load_pseudobulk,
    _matrix_to_counts,
    _prepare_metadata,
)
from pbmc_pipeline.gene_profile_report import generate_gene_profile_report
from pbmc_pipeline.pydeseq2_diagnostics import (
    cook_gene_sample_diagnostics,
    fitted_means_from_final_coefficients,
)
from pbmc_pipeline.utils import slugify

_AGE_BIN_PATTERN = re.compile(r"(-?\d+)-(-?\d+)")


def _age_bin_bounds(value: str) -> tuple[int, int]:
    """Parse signed age-bin bounds, including prenatal bins such as ``-10-0``."""
    match = _AGE_BIN_PATTERN.fullmatch(str(value))
    if match is None:
        raise ValueError(f"Invalid age-bin label: {value!r}")
    return int(match.group(1)), int(match.group(2))


@dataclass(frozen=True)
class ResidualCorrelationTables:
    """Correlation ranking and sample residuals for one target gene."""

    target_residuals: np.ndarray
    correlations: pd.DataFrame
    top_correlated: pd.DataFrame
    top_correlated_residuals: pd.DataFrame


def _summarize_residual_correlations(
    residual_matrix: np.ndarray,
    residual_gene_names: pd.Index,
    target_gene: str,
    model_metadata: pd.DataFrame,
) -> ResidualCorrelationTables:
    """Rank genes by Pearson-residual correlation with the target gene."""
    target_position = residual_gene_names.get_loc(target_gene)
    target_residuals = residual_matrix[:, target_position]
    centered_residuals = residual_matrix - residual_matrix.mean(axis=0)
    centered_target = target_residuals - target_residuals.mean()
    denominators = np.sqrt(
        np.sum(np.square(centered_target))
        * np.sum(np.square(centered_residuals), axis=0)
    )
    correlations = np.full(len(residual_gene_names), np.nan, dtype=float)
    np.divide(
        centered_target @ centered_residuals,
        denominators,
        out=correlations,
        where=denominators > 0,
    )
    correlations[target_position] = np.nan
    correlation_table = pd.DataFrame({
        "gene": residual_gene_names.astype(str),
        "pearson_r": correlations,
    }).dropna(subset=["pearson_r"])
    correlation_table["absolute_pearson_r"] = correlation_table["pearson_r"].abs()
    correlation_table = correlation_table.sort_values(
        "absolute_pearson_r", ascending=False,
    ).reset_index(drop=True)
    top_positive = correlation_table.loc[correlation_table["pearson_r"] > 0].nlargest(
        5, "pearson_r"
    )
    top_negative = correlation_table.loc[correlation_table["pearson_r"] < 0].nsmallest(
        5, "pearson_r"
    )
    top_correlated = pd.concat([top_positive, top_negative], ignore_index=True)
    top_correlated["correlation_direction"] = np.where(
        top_correlated["pearson_r"] > 0, "positive", "negative"
    )
    top_residual_tables = []
    for correlated in top_correlated.itertuples(index=False):
        correlated_position = residual_gene_names.get_loc(correlated.gene)
        sample_residuals = model_metadata.copy()
        sample_residuals.insert(0, "pseudobulk_id", sample_residuals.index.astype(str))
        sample_residuals["target_gene_pearson_residual"] = target_residuals
        sample_residuals["correlated_gene"] = correlated.gene
        sample_residuals["correlated_gene_pearson_residual"] = (
            residual_matrix[:, correlated_position]
        )
        sample_residuals["pearson_r"] = correlated.pearson_r
        top_residual_tables.append(sample_residuals)
    top_correlated_residuals = (
        pd.concat(top_residual_tables, ignore_index=True)
        if top_residual_tables else pd.DataFrame()
    )
    return ResidualCorrelationTables(
        target_residuals=target_residuals,
        correlations=correlation_table,
        top_correlated=top_correlated,
        top_correlated_residuals=top_correlated_residuals,
    )


def _ols_result_table(fit, term_names: list[str]) -> pd.DataFrame:
    confidence_intervals = np.asarray(fit.conf_int(), dtype=float)
    return pd.DataFrame({
        "term": term_names,
        "coefficient": np.asarray(fit.params, dtype=float),
        "standard_error": np.asarray(fit.bse, dtype=float),
        "t_value": np.asarray(fit.tvalues, dtype=float),
        "p_value": np.asarray(fit.pvalues, dtype=float),
        "ci_lower": confidence_intervals[:, 0],
        "ci_upper": confidence_intervals[:, 1],
    })


def _in_sample_r_squared(observed, fitted) -> float | None:
    observed = np.asarray(observed, dtype=float)
    fitted = np.asarray(fitted, dtype=float)
    valid = np.isfinite(observed) & np.isfinite(fitted)
    observed = observed[valid]
    fitted = fitted[valid]
    total_sum_squares = float(np.sum(np.square(observed - observed.mean())))
    if len(observed) < 2 or total_sum_squares <= 0:
        return None
    residual_sum_squares = float(np.sum(np.square(observed - fitted)))
    return 1.0 - residual_sum_squares / total_sum_squares


def _residual_sd(residuals) -> float | None:
    residuals = np.asarray(residuals, dtype=float)
    residuals = residuals[np.isfinite(residuals)]
    return float(np.std(residuals, ddof=1)) if len(residuals) > 1 else None


def _finite_or_none(value) -> float | None:
    """Convert finite estimates to JSON-safe floats."""
    number = float(value)
    return number if np.isfinite(number) else None


def _annotate_study_slope_coefficients(
    coefficients: pd.DataFrame, study_slopes: pd.DataFrame, study_levels: list[str],
) -> pd.DataFrame:
    """Explain the reference-plus-deviation coding and check derived slopes."""
    annotated = coefficients.copy()
    annotated["parameter_role"] = "Other model coefficient"
    annotated["study"] = ""
    annotated["interpretation"] = ""
    reference_study = str(study_levels[0])
    age_row = annotated.loc[annotated["term"] == "age"]
    if len(age_row) != 1:
        raise ValueError("Study-slope model must contain exactly one age coefficient")
    reference_slope = float(age_row["coefficient"].iloc[0])
    annotated.loc[annotated["term"] == "age", [
        "parameter_role", "study", "interpretation",
    ]] = [
        "Per-year slope for the reference study", reference_study,
        "This is the complete slope for the reference study.",
    ]

    reported = study_slopes.set_index("study")["slope"]
    for study in study_levels:
        study = str(study)
        if study not in reported:
            raise ValueError(f"The per-study slope table is missing {study!r}")
        if study == reference_study:
            expected_slope = reference_slope
        else:
            term = f"age:study[T.{study}]"
            interaction = annotated.loc[annotated["term"] == term, "coefficient"]
            if len(interaction) != 1:
                raise ValueError(f"Study-slope model is missing interaction {term!r}")
            deviation = float(interaction.iloc[0])
            expected_slope = reference_slope + deviation
            annotated.loc[annotated["term"] == term, [
                "parameter_role", "study", "interpretation",
            ]] = [
                "Difference from the reference-study per-year slope", study,
                f"Add this deviation to the {reference_study!r} age coefficient; it is not a standalone slope.",
            ]
        if not np.isclose(float(reported.loc[study]), expected_slope, rtol=1e-10, atol=1e-12):
            raise ValueError(
                f"Reported slope for {study!r} does not equal its fitted coefficient contrast"
            )
    return annotated


_CROSS_TRAJECTORY_COLUMNS = [
    "tissue", "cell_type", "gene", "age_bin", "log2FoldChange", "lfcSE", "pvalue", "padj",
    "omnibus_padj",
]
_CROSS_TRAJECTORY_SUPPORT_COLUMNS = ["cell_type", "status", "reason", "source"]


_STUDY_AGE_BIN_COLUMNS = [
    "study", "age_bin", "age_bin_start", "n_samples", "mean_expression",
    "ci_lower", "ci_upper", "alignment_bin", "alignment_offset",
    "aligned_expression", "aligned_ci_lower", "aligned_ci_upper",
]
_STUDY_AGE_BIN_SUPPORT_COLUMNS = [
    "study", "age_bin", "n_samples", "status", "reason",
]


def _fit_study_age_bin_trajectories(
    metadata: pd.DataFrame,
    expression,
    *,
    minimum_samples_per_bin: int,
    reference_bin_start_age: int,
    bin_width: int,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Estimate per-study age-bin means and align studies to the reference bin.

    Estimates remain on one pooled log(normalized count + 1) scale. When a
    Each study's observed reference-bin mean is shifted to the equally weighted
    mean reference-bin level across studies. When a study lacks a sufficiently
    supported reference bin, its youngest supported bin is used as the anchor
    instead. This changes only the intercept, preserving trajectory amplitude
    and direction.
    """
    if minimum_samples_per_bin < 2 or bin_width < 1:
        raise ValueError("Age-bin sample minimum must be at least 2 and width must be positive")
    values = np.asarray(expression, dtype=float)
    if len(values) != len(metadata):
        raise ValueError("Expression values and age-bin metadata must have matching rows")
    if not np.isfinite(values).all():
        raise ValueError("Study age-bin fitting requires finite expression values")

    data = metadata.reset_index(drop=True).copy()
    if data.empty:
        return (
            pd.DataFrame(columns=_STUDY_AGE_BIN_COLUMNS),
            pd.DataFrame(columns=_STUDY_AGE_BIN_SUPPORT_COLUMNS),
        )
    data["_expression"] = values
    data["_study"] = data["study"].astype(str)
    data["_age_bin_start"] = data["age_bin"].astype(str).map(
        lambda value: _age_bin_bounds(value)[0]
    )
    observed_starts = data["_age_bin_start"].astype(int)
    all_age_bin_starts = list(range(
        int(observed_starts.min()), int(observed_starts.max()) + bin_width,
        bin_width,
    ))
    estimates = []
    support = []
    for study, study_rows in data.groupby("_study", sort=True):
        study_bins = []
        for age_bin_start in all_age_bin_starts:
            rows = study_rows.loc[study_rows["_age_bin_start"] == age_bin_start]
            count = len(rows)
            age_bin = f"{age_bin_start}-{age_bin_start + bin_width}"
            if count < minimum_samples_per_bin:
                support.append({
                    "study": study, "age_bin": age_bin, "n_samples": count,
                    "status": "missing" if count == 0 else "below minimum",
                    "reason": (
                        "No samples in this age bin."
                        if count == 0 else
                        f"Requires at least {minimum_samples_per_bin} samples per bin."
                    ),
                })
                continue
            mean = float(rows["_expression"].mean())
            if count > 1:
                margin = float(student_t.ppf(0.975, count - 1) * rows["_expression"].std(ddof=1) / np.sqrt(count))
            else:
                margin = np.nan
            study_bins.append({
                "study": study, "age_bin": age_bin,
                "age_bin_start": int(age_bin_start), "n_samples": count,
                "mean_expression": mean,
                "ci_lower": mean - margin if np.isfinite(margin) else np.nan,
                "ci_upper": mean + margin if np.isfinite(margin) else np.nan,
            })
        if not study_bins:
            support.append({
                "study": study, "age_bin": "", "n_samples": 0,
                "status": "unavailable",
                "reason": "No age bin met the per-bin sample minimum.",
            })
            continue
        estimates.extend(study_bins)

    result = pd.DataFrame(estimates)
    if result.empty:
        return (
            pd.DataFrame(columns=_STUDY_AGE_BIN_COLUMNS),
            pd.DataFrame(support, columns=_STUDY_AGE_BIN_SUPPORT_COLUMNS),
        )
    reference_bin = f"{reference_bin_start_age}-{reference_bin_start_age + bin_width}"
    reference_studies = result.loc[
        result["age_bin"] == reference_bin, "study",
    ].unique()
    if len(reference_studies) == 0:
        for study in result["study"].unique():
            support.append({
                "study": study, "age_bin": reference_bin, "n_samples": 0,
                "status": "unaligned",
                "reason": f"No study has {reference_bin} with sufficient support; alignment is unavailable.",
            })
        return (
            pd.DataFrame(columns=_STUDY_AGE_BIN_COLUMNS),
            pd.DataFrame(support, columns=_STUDY_AGE_BIN_SUPPORT_COLUMNS),
        )

    reference_level = float(result.loc[
        result["age_bin"] == reference_bin, "mean_expression",
    ].mean())
    result["alignment_bin"] = reference_bin
    offsets = {}
    for study, rows in result.groupby("study", sort=True):
        reference_rows = rows.loc[rows["age_bin"] == reference_bin]
        if not reference_rows.empty:
            anchor = float(reference_rows["mean_expression"].iloc[0])
            alignment_bin = reference_bin
        else:
            youngest = rows.sort_values("age_bin_start", kind="stable").iloc[0]
            anchor = float(youngest["mean_expression"])
            alignment_bin = str(youngest["age_bin"])
        offsets[study] = reference_level - anchor
        result.loc[result["study"] == study, "alignment_bin"] = alignment_bin
        support.append({
            "study": study, "age_bin": alignment_bin,
            "n_samples": int(rows.loc[rows["age_bin"] == alignment_bin, "n_samples"].iloc[0]),
            "status": "aligned",
            "reason": (
                f"{reference_bin} aligned to the equal-weighted mean level across studies."
                if alignment_bin == reference_bin else
                f"{reference_bin} unavailable; youngest supported bin aligned to the mean reference-bin level."
            ),
        })
    result["alignment_offset"] = result["study"].map(offsets)
    result["aligned_expression"] = result["mean_expression"] + result["alignment_offset"]
    result["aligned_ci_lower"] = result["ci_lower"] + result["alignment_offset"]
    result["aligned_ci_upper"] = result["ci_upper"] + result["alignment_offset"]
    result = result.reindex(columns=_STUDY_AGE_BIN_COLUMNS).sort_values(
        ["study", "age_bin_start"], kind="stable",
    ).reset_index(drop=True)
    return result, pd.DataFrame(support, columns=_STUDY_AGE_BIN_SUPPORT_COLUMNS)


def _collect_cross_cell_type_trajectories(
    differential_expression_dir: Path | None, gene: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read the completed per-type age-bin DE outputs for one selected gene."""
    if differential_expression_dir is None:
        return (
            pd.DataFrame(columns=_CROSS_TRAJECTORY_COLUMNS),
            pd.DataFrame([{
                "cell_type": "", "status": "unavailable",
                "reason": "No differential-expression directory was supplied.", "source": "",
            }]),
        )
    if not differential_expression_dir.is_dir():
        return (
            pd.DataFrame(columns=_CROSS_TRAJECTORY_COLUMNS),
            pd.DataFrame([{
                "cell_type": "", "status": "unavailable",
                "reason": "The differential-expression directory does not exist.",
                "source": str(differential_expression_dir),
            }]),
        )

    trajectories = []
    support = []
    for metadata_path in sorted(differential_expression_dir.rglob("run_metadata.json")):
        metadata = json.loads(metadata_path.read_text())
        cell_type = str(metadata.get("cell_type", metadata_path.parent.parent.name))
        tissue = metadata.get("tissue")
        fit = next(
            (model for model in metadata.get("models", [])
             if model.get("purpose") == "age_trajectory"),
            None,
        )
        if fit is None:
            support.append({
                "cell_type": cell_type, "status": "unavailable",
                "reason": "No age-trajectory fit is recorded.", "source": str(metadata_path),
            })
            continue
        if fit.get("status") != "complete":
            support.append({
                "cell_type": cell_type, "status": "unavailable",
                "reason": str(fit.get("reason", "Age-trajectory fit did not complete.")),
                "source": str(metadata_path),
            })
            continue
        relative_path = fit.get("results_by_covariate", {}).get("age_bin")
        result_path = metadata_path.parent / relative_path if relative_path else (
            metadata_path.parent / "combined" / "age_bin.csv"
        )
        if not result_path.is_file():
            support.append({
                "cell_type": cell_type, "status": "unavailable",
                "reason": "Completed age-trajectory CSV is missing.", "source": str(result_path),
            })
            continue
        result = pd.read_csv(result_path)
        required = {"gene", "age_bin", "log2FoldChange", "omnibus_padj"}
        if not required.issubset(result):
            support.append({
                "cell_type": cell_type, "status": "unavailable",
                "reason": "Age-trajectory CSV has an unsupported schema.", "source": str(result_path),
            })
            continue
        selected = result.loc[result["gene"].astype(str) == gene].copy()
        if selected.empty:
            support.append({
                "cell_type": cell_type, "status": "gene not tested",
                "reason": "The selected gene is absent from this cell type's age-bin fit.",
                "source": str(result_path),
            })
            continue
        # Age-bin output is produced both before and after the cell-type field
        # was added to the DE result schema.  The result directory's metadata is
        # authoritative, so normalize either schema to the same value.
        selected["tissue"] = tissue
        if "cell_type" in selected.columns:
            selected["cell_type"] = cell_type
        else:
            selected.insert(0, "cell_type", cell_type)
        selected = selected.reindex(columns=_CROSS_TRAJECTORY_COLUMNS)
        trajectories.append(selected)
        support.append({
            "cell_type": cell_type, "status": "complete", "reason": "",
            "source": str(result_path),
        })
    trajectory_table = (
        pd.concat(trajectories, ignore_index=True)
        if trajectories else pd.DataFrame(columns=_CROSS_TRAJECTORY_COLUMNS)
    )
    if not trajectory_table.empty:
        starts = trajectory_table["age_bin"].map(
            lambda value: _age_bin_bounds(value)[0]
        )
        trajectory_table = trajectory_table.assign(_age_bin_start=starts).sort_values(
            ["cell_type", "_age_bin_start"], kind="stable",
        ).drop(columns="_age_bin_start")
    return trajectory_table, pd.DataFrame(support, columns=_CROSS_TRAJECTORY_SUPPORT_COLUMNS)


def _exploratory_infant_adult_contrast(
    metadata: pd.DataFrame,
    design: str,
    observed_age_bins: list[str],
    fit,
    *,
    bin_width: int,
) -> dict | None:
    """Contrast the age-bin groups centered near ages 5 and 25, if supported."""
    age_5_start = (5 // bin_width) * bin_width
    age_25_start = (25 // bin_width) * bin_width
    if age_5_start == age_25_start:
        return None
    age_5_bin = f"{age_5_start}-{age_5_start + bin_width}"
    age_25_bin = f"{age_25_start}-{age_25_start + bin_width}"
    if age_5_bin not in observed_age_bins or age_25_bin not in observed_age_bins:
        return None

    from formulaic_contrasts import FormulaicContrasts

    reference = metadata.iloc[[0]].copy()
    design_rows = []
    for age_bin in (age_5_bin, age_25_bin):
        row = reference.copy()
        row["age_bin"] = pd.Categorical(
            [age_bin], categories=observed_age_bins, ordered=True,
        )
        design_rows.append(
            FormulaicContrasts(row, design).design_matrix.to_numpy(dtype=float)[0]
        )
    contrast = design_rows[1] - design_rows[0]
    test = fit.t_test(contrast[None, :])
    confidence_interval = np.asarray(test.conf_int(), dtype=float)[0]
    scale = float(np.log(2.0))
    return {
        "comparison": f"{age_25_bin} versus {age_5_bin} (approximate ages 25 versus 5)",
        "age_5_bin": age_5_bin,
        "age_25_bin": age_25_bin,
        "age_bin_effect_log2_count_plus_1": float(np.asarray(test.effect).reshape(-1)[0]) / scale,
        "age_bin_standard_error_log2_count_plus_1": float(np.asarray(test.sd).reshape(-1)[0]) / scale,
        "age_bin_ci_lower_log2_count_plus_1": float(confidence_interval[0]) / scale,
        "age_bin_ci_upper_log2_count_plus_1": float(confidence_interval[1]) / scale,
        "age_bin_p_value": float(np.asarray(test.pvalue).reshape(-1)[0]),
    }


def _load_or_fit_deseq2_model(
    *, input_path: Path, config_path: Path, cache_parent: Path, cell_type: str,
    genes: pd.Index, counts_df: pd.DataFrame, metadata: pd.DataFrame,
    design_matrix: pd.DataFrame, alpha: float, cpus: int,
    prepared_model_dir: Path | None = None,
):
    """Fit once per exact cell-type input/design and reuse serialized model arrays."""
    import anndata as ad
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    digest = hashlib.sha256()
    digest.update(config_path.read_bytes())
    digest.update(cell_type.encode())
    digest.update(design_matrix.to_csv(index=True).encode())
    digest.update("\0".join(map(str, genes)).encode())
    digest.update("\0".join(map(str, metadata.index)).encode())
    digest.update(counts_df.to_numpy(dtype=np.int64, copy=False).tobytes())
    try:
        from importlib.metadata import version

        digest.update(version("pydeseq2").encode())
    except Exception:  # noqa: BLE001 - cache misses safely if package metadata is unavailable
        digest.update(b"pydeseq2-version-unknown")
    cache_key = digest.hexdigest()
    cache_dir = prepared_model_dir if prepared_model_dir is not None else cache_parent / cache_key
    model_path = cache_dir / "fitted_model.h5ad"
    results_path = cache_dir / "age_results.csv"
    manifest_path = cache_dir / "manifest.json"

    if all(path.is_file() for path in (model_path, results_path, manifest_path)):
        manifest = json.loads(manifest_path.read_text())
        if manifest.get("cache_key") == cache_key:
            return ad.read_h5ad(model_path), pd.read_csv(
                results_path, index_col="gene"
            ), cache_key, True

    if prepared_model_dir is not None:
        raise ValueError(f"{prepared_model_dir}: prepared gene-profile model does not match the inputs")

    dds = DeseqDataSet(
        counts=counts_df,
        metadata=metadata,
        design=design_matrix,
        n_cpus=cpus,
        quiet=True,
    )
    dds.deseq2()
    if "age" not in dds.obsm["design_matrix"].columns:
        raise ValueError("The configured merged model did not produce an age coefficient")
    age_contrast = np.zeros(dds.obsm["design_matrix"].shape[1], dtype=float)
    age_contrast[list(dds.obsm["design_matrix"].columns).index("age")] = 1.0
    age_stats = DeseqStats(
        dds, contrast=age_contrast, alpha=alpha, n_cpus=cpus, quiet=True,
    )
    age_stats.summary()
    age_results = age_stats.results_df.copy()
    age_results.index = age_results.index.astype(str)
    age_results.index.name = "gene"
    dds.vst()

    cache_parent.mkdir(parents=True, exist_ok=True)
    temporary_dir = cache_parent / f".{cache_key}.tmp-{os.getpid()}"
    temporary_dir.mkdir(parents=True, exist_ok=True)
    # DeseqDataSet is an AnnData subclass.  Persisting the fitted object avoids
    # repeating dispersion fitting for every requested gene; the cached VST,
    # fitted means, and size factors are all used by the profile plots below.
    _prepare_model_for_cache(dds)
    dds.write_h5ad(temporary_dir / "fitted_model.h5ad")
    age_results.to_csv(temporary_dir / "age_results.csv", index_label="gene")
    (temporary_dir / "manifest.json").write_text(json.dumps({
        "cache_key": cache_key,
        "cell_type": cell_type,
        "n_samples": len(metadata),
        "n_genes": len(genes),
        "design": [str(column) for column in design_matrix.columns],
    }, indent=2) + "\n")
    try:
        temporary_dir.rename(cache_dir)
    except FileExistsError:
        # Another worker completed the same deterministic fit first.
        for path in temporary_dir.iterdir():
            path.unlink()
        temporary_dir.rmdir()
    return dds, age_results, cache_key, False


def _prepare_model_for_cache(dds) -> None:
    """Drop PyDESeq2 metadata that the fitted-profile cache does not consume."""
    # Categorical strings preserve missing values, including entirely missing
    # columns, without passing pd.NA objects to HDF5's variable-length strings.
    for frame in (dds.obs, dds.var):
        for column in frame.columns:
            values = frame[column]
            if isinstance(values.dtype, pd.StringDtype) or (
                pd.api.types.is_object_dtype(values.dtype)
                and values.dropna().map(lambda value: isinstance(value, str)).all()
            ):
                frame[column] = pd.Categorical(values.astype(object))
    # PyDESeq2 stores trend_coeffs and vst_trend_coeffs as pandas Series in
    # ``uns``. AnnData cannot serialize Series values there. The profile cache
    # uses fitted values from ``var``, ``obsm``, ``layers``, and ``obs`` only.
    dds.uns.clear()


def _resolve_cell_type_label(requested: str, available_types: list[str]) -> str:
    """Resolve an H5AD label from its plain or tissue-qualified slug."""
    if requested in available_types:
        return requested

    requested_slug = slugify(requested)
    matches = [label for label in available_types if slugify(label) == requested_slug]
    if not matches:
        matches = [
            label for label in available_types
            if requested_slug.endswith(f"-{slugify(label)}")
        ]
    if len(matches) == 1:
        return matches[0]
    return requested


def _prepare_profile_inputs(*, input_path: Path, config_path: Path, cell_type: str, gene: str | None = None):
    """Prepare the unchanged merged design once for fitting or a focused profile."""
    from formulaic_contrasts import FormulaicContrasts

    pipeline = load_analysis_configuration(config_path)
    adata, spec, labels = _load_pseudobulk(input_path, pipeline)
    available_types = sorted(labels.astype(str).unique())
    cell_type = _resolve_cell_type_label(cell_type, available_types)
    if cell_type not in available_types:
        raise ValueError(f"Cell type {cell_type!r} is not present in {input_path}")
    if gene is not None and gene not in adata.var_names:
        raise ValueError(f"Gene {gene!r} is not present in {input_path}")

    type_positions = np.flatnonzero(labels.astype(str).to_numpy() == cell_type)
    type_adata = adata[type_positions, :]
    obs = type_adata.obs.copy()
    all_type_total_counts = pd.to_numeric(
        obs["total_counts"], errors="coerce",
    ).to_numpy(dtype=float)
    valid_all_type_totals = (
        np.isfinite(all_type_total_counts) & (all_type_total_counts > 0)
    )
    if not valid_all_type_totals.any():
        raise ValueError("No positive finite total_counts are available for this cell type")
    all_samples_geometric_mean_total_counts = float(np.exp(
        np.mean(np.log(all_type_total_counts[valid_all_type_totals]))
    ))
    metadata, exclusions, _ = _prepare_metadata(obs, spec["sample_inclusion"])
    if metadata.empty:
        raise ValueError(f"No samples for {cell_type!r} pass configured inclusion filters")

    configured_design = spec["merged_design"]
    design_terms = [
        term.strip()
        for term in configured_design.removeprefix("~").split("+")
        if term.strip()
    ]
    core_covariates = [
        covariate for covariate in ("age", "sex", "log10_total_counts")
        if _has_covariate_variation(metadata, covariate)
    ] or ["age", "sex"]
    required_terms = [term for term in design_terms if term != "study_site"]
    valid = pd.Series(True, index=metadata.index)
    for term in design_terms:
        values = metadata[term]
        if term in {"age", "log10_total_counts", "bmi"}:
            values = pd.to_numeric(values, errors="coerce")
            valid &= values.notna() & np.isfinite(values)
        else:
            values = values.astype("string").str.strip().str.lower()
            valid &= values.notna() & ~values.isin(_UNKNOWN)
    metadata = metadata.loc[valid].copy()
    if metadata.empty:
        raise ValueError("No samples have complete metadata for the configured merged design")
    for covariate in core_covariates:
        if not _has_covariate_variation(metadata, covariate):
            raise ValueError(f"The merged design is not estimable: {covariate!r} does not vary")

    while True:
        studies = sorted(metadata["study"].astype(str).unique())
        gene_mask = _availability_mask(
            type_adata.var, studies, context=f"{cell_type}/merged"
        )
        fit_genes = type_adata.var_names[gene_mask]
        if gene is not None and gene not in fit_genes:
            raise ValueError(
                f"Gene {gene!r} is not available in every study used by the merged model "
                f"({', '.join(studies)})"
            )
        row_positions = obs.index.get_indexer(metadata.index)
        col_positions = type_adata.var_names.get_indexer(fit_genes)
        counts = _matrix_to_counts(
            type_adata.X[row_positions, :][:, col_positions],
            context=f"{cell_type}/merged profile",
        )
        nonzero_genes = counts.sum(axis=0) > 0
        counts = counts[:, nonzero_genes]
        fit_genes = fit_genes[nonzero_genes]
        if gene is not None and gene not in fit_genes:
            raise ValueError(f"Gene {gene!r} has zero counts across included samples")
        nonzero_libraries = counts.sum(axis=1) > 0
        if nonzero_libraries.all():
            break
        metadata = metadata.iloc[np.flatnonzero(nonzero_libraries)].copy()
        if metadata.empty:
            raise ValueError("All samples have zero counts over the merged model gene universe")

    varying_terms = [
        term for term in required_terms
        if term in core_covariates or _has_covariate_variation(metadata, term)
    ]
    use_site = "study_site" in design_terms and metadata["study_site"].nunique() > 1
    design = "~ " + " + ".join((["study_site"] if use_site else []) + varying_terms)

    model_metadata = metadata.copy()
    for column in ("study_site", "sex", "cmv"):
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
    if rank < numeric_design.shape[1] or numeric_design.shape[0] <= rank:
        raise ValueError(
            f"Merged design {design!r} is not estimable for {len(model_metadata)} samples"
        )
    return SimpleNamespace(
        pipeline=pipeline,
        adata=adata,
        spec=spec,
        cell_type=cell_type,
        type_adata=type_adata,
        obs=obs,
        all_samples_geometric_mean_total_counts=all_samples_geometric_mean_total_counts,
        metadata=metadata,
        exclusions=exclusions,
        studies=studies,
        fit_genes=fit_genes,
        counts=counts,
        model_metadata=model_metadata,
        design=design,
        design_matrix=design_matrix,
        numeric_design=numeric_design,
        design_terms=design_terms,
        required_terms=required_terms,
        varying_terms=varying_terms,
        valid_all_type_totals=valid_all_type_totals,
    )


def prepare_profile_model(*, input_path: Path, config_path: Path, cell_type: str, output_dir: Path, cpus: int) -> Path:
    """Publish an immutable fitted model for every selected gene in one cell type."""
    prepared = _prepare_profile_inputs(input_path=input_path, config_path=config_path, cell_type=cell_type)
    cache_parent = output_dir.parent / ".model_fit_cache"
    _, _, key, _ = _load_or_fit_deseq2_model(
        input_path=input_path, config_path=config_path, cache_parent=cache_parent,
        cell_type=prepared.cell_type, genes=prepared.fit_genes,
        counts_df=pd.DataFrame(prepared.counts, index=prepared.metadata.index, columns=prepared.fit_genes),
        metadata=prepared.model_metadata, design_matrix=prepared.design_matrix,
        alpha=float(prepared.spec["alpha"]), cpus=cpus,
    )
    shutil.copytree(cache_parent / key, output_dir, dirs_exist_ok=True)
    return output_dir


def _skip_profile_comparison(result, reason: str):
    result.summary.update(status="skipped", reason=reason)
    if hasattr(result, 'study_support') and result.study_support.empty:
        result.study_support = pd.DataFrame([{
            'study': None, 'age_bin': None, 'n_samples': 0,
            'status': 'skipped', 'reason': reason,
        }], columns=_STUDY_AGE_BIN_SUPPORT_COLUMNS)
    return result


def _run_optional_profile_model(name, fit, empty_result):
    """Record numerical failures while leaving input/configuration errors fatal."""
    try:
        return fit()
    except (np.linalg.LinAlgError, ArithmeticError, RuntimeError) as exc:
        result = empty_result()
        result.summary.update(status="failed", reason=f"{name} failed: {type(exc).__name__}: {exc}")
        if hasattr(result, "diagnostic"):
            result.diagnostic = None
        return result


def _fit_profile_ols(expression, design):
    """Classify errors raised by the OLS fitting operation as model failures."""
    import statsmodels.api as sm

    try:
        return sm.OLS(expression, design).fit()
    except ValueError as exc:
        raise RuntimeError(f"OLS fitting failed: {exc}") from exc


def _fit_age_bin_profile(prepared, gene: str, *, within_bin: bool = False):
    """Fit an exploratory age-bin model without losing sibling results on failure."""
    partial = []
    def empty_result():
        if partial:
            return partial[0]
        reason = "Age-bin model failed before per-study trajectories were available."
        return SimpleNamespace(
            summary={"bin_width_years": int(prepared.spec["age_trajectory"]["bin_width_years"]),
                     "geometric_mean_total_counts": prepared.all_samples_geometric_mean_total_counts,
                     "normalization_n_samples": int(prepared.valid_all_type_totals.sum())},
            diagnostic=None,
            comparison=None,
            samples=pd.DataFrame(columns=[*prepared.obs.columns, "pseudobulk_id", "age_bin", "within_bin_age", "raw_count", "naive_normalized_count", "naive_log_expression", "fitted_expression", "residual"]),
            coefficients=pd.DataFrame(columns=["term", "coefficient", "standard_error", "t_value", "p_value", "ci_lower", "ci_upper"]),
            predictions=pd.DataFrame(columns=["age_bin", "age_bin_start", "age_bin_end", "n_samples", "fitted_expression", "ci_lower", "ci_upper"]),
            correlations=pd.DataFrame(columns=["gene", "pearson_r", "correlation_direction"]),
            correlated_residuals=pd.DataFrame(columns=[*prepared.obs.columns, "pseudobulk_id", "age_bin", "target_gene", "target_gene_residual", "correlated_gene", "correlated_gene_residual", "pearson_r"]),
            study_trajectories=pd.DataFrame(columns=_STUDY_AGE_BIN_COLUMNS),
            study_support=pd.DataFrame([{"study": None, "age_bin": None, "n_samples": 0,
                                        "status": "failed", "reason": reason}], columns=_STUDY_AGE_BIN_SUPPORT_COLUMNS),
        )
    def fit():
        try:
            return _fit_age_bin_profile_impl(prepared, gene, within_bin=within_bin, partial=partial)
        except ValueError as exc:
            if len(partial) < 2:
                raise
            raise RuntimeError(f"Age-bin fitting or diagnostics failed: {exc}") from exc
    return _run_optional_profile_model("Within-bin model" if within_bin else "Age-bin model", fit, empty_result)


def _fit_age_bin_profile_impl(prepared, gene: str, *, within_bin: bool = False, partial=None):
    """Fit optional pooled bins, retaining independent per-study trajectories."""
    from formulaic_contrasts import FormulaicContrasts

    pipeline, spec = prepared.pipeline, prepared.spec
    cell_type, type_adata, obs = prepared.cell_type, prepared.type_adata, prepared.obs
    design_terms, required_terms = prepared.design_terms, prepared.required_terms
    all_samples_geometric_mean_total_counts = prepared.all_samples_geometric_mean_total_counts
    valid_all_type_totals = prepared.valid_all_type_totals
    bin_width = int(spec["age_trajectory"]["bin_width_years"])
    coefficient_columns = ["term", "coefficient", "standard_error", "t_value", "p_value", "ci_lower", "ci_upper"]
    result = SimpleNamespace(
        summary={
            "status": "skipped", "design": None, "n_samples": 0,
            "bin_width_years": bin_width, "bins": [], "reference_bin": None,
            "geometric_mean_total_counts": all_samples_geometric_mean_total_counts,
            "normalization_n_samples": int(valid_all_type_totals.sum()),
            "metadata_exclusions": {},
        },
        diagnostic=None, comparison=None,
        samples=pd.DataFrame(columns=[*obs.columns, "pseudobulk_id", "age_bin", "raw_count",
                                      "naive_normalized_count", "naive_log_expression",
                                      "fitted_expression", "residual"]),
        coefficients=pd.DataFrame(columns=coefficient_columns),
        predictions=pd.DataFrame(columns=["age_bin", "age_bin_start", "age_bin_end", "n_samples",
                                          "fitted_expression", "ci_lower", "ci_upper"]),
        correlations=pd.DataFrame(columns=["gene", "pearson_r", "correlation_direction"]),
        correlated_residuals=pd.DataFrame(columns=[*obs.columns, "pseudobulk_id", "age_bin", "target_gene",
                                                   "target_gene_residual", "correlated_gene",
                                                   "correlated_gene_residual", "pearson_r"]),
        study_trajectories=pd.DataFrame(columns=_STUDY_AGE_BIN_COLUMNS),
        study_support=pd.DataFrame(columns=_STUDY_AGE_BIN_SUPPORT_COLUMNS),
    )
    if partial is not None:
        partial.append(result)
    # Fit an age-bin model on all otherwise eligible samples, including those
    # below the configured continuous-age model's minimum age.
    age_bin_inclusion = {
        **spec["sample_inclusion"], "minimum_age_years_inclusive": -np.inf,
    }
    age_bin_metadata, age_bin_exclusions, _ = _prepare_metadata(obs, age_bin_inclusion)
    result.summary["metadata_exclusions"] = age_bin_exclusions
    if age_bin_metadata.empty:
        return _skip_profile_comparison(result, "No samples have valid metadata for the age-bin model")
    age_bin_starts = (
        np.floor(age_bin_metadata["age"] / bin_width).astype(int) * bin_width
    )
    age_bin_metadata["age_bin"] = age_bin_starts.map(
        lambda start: f"{start}-{start + bin_width}"
    )

    while True:
        age_bin_studies = sorted(age_bin_metadata["study"].astype(str).unique())
        age_bin_gene_mask = _availability_mask(
            type_adata.var, age_bin_studies, context=f"{cell_type}/age-bin profile",
        )
        age_bin_genes = type_adata.var_names[age_bin_gene_mask]
        if gene not in age_bin_genes:
            return _skip_profile_comparison(result,
                f"Gene {gene!r} is not available in every study used by the age-bin model "
                f"({', '.join(age_bin_studies)})"
            )
        age_bin_rows = obs.index.get_indexer(age_bin_metadata.index)
        age_bin_columns = type_adata.var_names.get_indexer(age_bin_genes)
        age_bin_counts = _matrix_to_counts(
            type_adata.X[age_bin_rows, :][:, age_bin_columns],
            context=f"{cell_type}/age-bin profile",
        )
        nonzero_age_bin_genes = age_bin_counts.sum(axis=0) > 0
        age_bin_counts = age_bin_counts[:, nonzero_age_bin_genes]
        age_bin_genes = age_bin_genes[nonzero_age_bin_genes]
        if gene not in age_bin_genes:
            return _skip_profile_comparison(result, f"Gene {gene!r} has zero counts in the age-bin model samples")
        nonzero_age_bin_libraries = age_bin_counts.sum(axis=1) > 0
        if nonzero_age_bin_libraries.all():
            break
        age_bin_metadata = age_bin_metadata.iloc[
            np.flatnonzero(nonzero_age_bin_libraries)
        ].copy()
        if age_bin_metadata.empty:
            return _skip_profile_comparison(result, "All samples have zero counts over the age-bin model gene universe")

    observed_age_bins = sorted(
        age_bin_metadata["age_bin"].astype(str).unique(),
        key=lambda value: _age_bin_bounds(value)[0],
    )
    age_bin_model_metadata = age_bin_metadata.copy()
    if within_bin:
        age_bin_model_metadata["within_bin_age"] = (
            age_bin_model_metadata["age"] - age_bin_starts - bin_width / 2
        )
    age_bin_model_metadata["age_bin"] = pd.Categorical(
        age_bin_model_metadata["age_bin"], categories=observed_age_bins, ordered=True,
    )
    age_bin_terms = ["age_bin"]
    if within_bin:
        age_bin_terms.append("within_bin_age")
    if "study_site" in design_terms and _has_covariate_variation(
        age_bin_model_metadata, "study_site",
    ):
        age_bin_terms.insert(0, "study_site")
    age_bin_terms.extend(
        term for term in required_terms
        if term != "age" and _has_covariate_variation(age_bin_model_metadata, term)
    )
    age_bin_design = "~ " + " + ".join(age_bin_terms)
    for column in ("study_site", "sex", "cmv"):
        if column in age_bin_design and column in age_bin_model_metadata:
            age_bin_model_metadata[column] = pd.Categorical(
                age_bin_model_metadata[column],
                categories=categorical_levels(column, age_bin_model_metadata[column]),
            )
    age_bin_design_matrix = FormulaicContrasts(
        age_bin_model_metadata, age_bin_design,
    ).design_matrix
    age_bin_numeric_design = age_bin_design_matrix.to_numpy(dtype=float)
    age_bin_total_counts = pd.to_numeric(
        age_bin_model_metadata["total_counts"], errors="coerce",
    ).to_numpy(dtype=float)
    if not np.isfinite(age_bin_total_counts).all() or (age_bin_total_counts <= 0).any():
        raise ValueError("Age-bin normalization requires positive finite sample total_counts")
    # Estimate the size-factor reference across every cell-type sample first;
    # only then restrict to samples that pass the age-bin model filters.
    age_bin_geometric_mean = all_samples_geometric_mean_total_counts
    age_bin_size_factors = age_bin_total_counts / age_bin_geometric_mean
    age_bin_target_counts = age_bin_counts[:, age_bin_genes.get_loc(gene)]
    age_bin_normalized_counts = age_bin_target_counts / age_bin_size_factors
    age_bin_log_expression = np.log(age_bin_normalized_counts + 1.0)
    study_trajectory_settings = pipeline["differential_expression"]["age_trajectory"]
    study_age_bin_trajectories, study_age_bin_trajectory_support = (
        _fit_study_age_bin_trajectories(
            age_bin_model_metadata,
            age_bin_log_expression,
            minimum_samples_per_bin=int(
                pipeline["differential_expression"][
                    "study_comparison_minimum_samples_per_bin"
                ]
            ),
            reference_bin_start_age=int(
                study_trajectory_settings["reference_bin_start_age"]
            ),
            bin_width=bin_width,
        )
    )

    result.summary.update({
        "design": age_bin_design,
        "bin_width_years": bin_width,
        "bins": observed_age_bins,
        "reference_bin": observed_age_bins[0],
        "study_trajectory_minimum_samples_per_bin": int(
            pipeline["differential_expression"][
                "study_comparison_minimum_samples_per_bin"
            ]
        ),
        "study_trajectory_reference_bin": (
            f"{study_trajectory_settings['reference_bin_start_age']}-"
            f"{int(study_trajectory_settings['reference_bin_start_age']) + bin_width}"
        ),
        "n_samples": len(age_bin_model_metadata),
        "geometric_mean_total_counts": age_bin_geometric_mean,
        "normalization_n_samples": int(valid_all_type_totals.sum()),
        "metadata_exclusions": age_bin_exclusions,
    })
    result.study_trajectories = study_age_bin_trajectories
    result.study_support = study_age_bin_trajectory_support
    if partial is not None:
        partial.append(True)
    age_bin_rank = int(np.linalg.matrix_rank(age_bin_numeric_design))
    if age_bin_rank < age_bin_numeric_design.shape[1] or len(age_bin_model_metadata) <= age_bin_rank:
        return _skip_profile_comparison(result,
            f"Age-bin design {age_bin_design!r} is not estimable for "
            f"{len(age_bin_model_metadata)} samples"
        )
    age_bin_fit = _fit_profile_ols(age_bin_log_expression, age_bin_numeric_design)
    age_bin_residuals = np.asarray(age_bin_fit.resid, dtype=float)
    # Exploratory gene-to-gene residual correlations under the categorical
    # age-bin model. Refit the same design to each gene on the same normalized
    # log-count scale, then compare residuals across the included samples.
    age_bin_log_matrix = np.log(
        age_bin_counts.astype(float) / age_bin_size_factors[:, None] + 1.0
    )
    age_bin_coefficients = np.linalg.lstsq(
        age_bin_numeric_design, age_bin_log_matrix, rcond=None
    )[0]
    age_bin_residual_matrix = (
        age_bin_log_matrix - age_bin_numeric_design @ age_bin_coefficients
    )
    age_bin_target_position = age_bin_genes.get_loc(gene)
    centered_bin_residuals = age_bin_residual_matrix - age_bin_residual_matrix.mean(
        axis=0
    )
    centered_bin_target = centered_bin_residuals[:, age_bin_target_position]
    bin_correlation_denominators = np.sqrt(
        np.sum(np.square(centered_bin_target))
        * np.sum(np.square(centered_bin_residuals), axis=0)
    )
    age_bin_correlations = np.full(len(age_bin_genes), np.nan, dtype=float)
    np.divide(
        centered_bin_target @ centered_bin_residuals,
        bin_correlation_denominators,
        out=age_bin_correlations,
        where=bin_correlation_denominators > 0,
    )
    age_bin_correlations[age_bin_target_position] = np.nan
    age_bin_correlation_table = pd.DataFrame({
        "gene": age_bin_genes.astype(str),
        "pearson_r": age_bin_correlations,
    }).dropna(subset=["pearson_r"])
    age_bin_top_positive = age_bin_correlation_table.loc[
        age_bin_correlation_table["pearson_r"] > 0
    ].nlargest(5, "pearson_r")
    age_bin_top_negative = age_bin_correlation_table.loc[
        age_bin_correlation_table["pearson_r"] < 0
    ].nsmallest(5, "pearson_r")
    age_bin_top_correlations = pd.concat(
        [age_bin_top_positive, age_bin_top_negative], ignore_index=True
    )
    age_bin_top_correlations["correlation_direction"] = np.where(
        age_bin_top_correlations["pearson_r"] > 0, "positive", "negative"
    )
    age_bin_correlated_residuals = []
    for correlated in age_bin_top_correlations.itertuples(index=False):
        correlated_position = age_bin_genes.get_loc(correlated.gene)
        rows = age_bin_model_metadata.copy()
        rows.insert(0, "pseudobulk_id", rows.index.astype(str))
        rows["target_gene"] = gene
        rows["target_gene_residual"] = age_bin_residual_matrix[:, age_bin_target_position]
        rows["correlated_gene"] = correlated.gene
        rows["correlated_gene_residual"] = age_bin_residual_matrix[:, correlated_position]
        rows["pearson_r"] = correlated.pearson_r
        age_bin_correlated_residuals.append(rows)
    age_bin_correlated_residuals = (
        pd.concat(age_bin_correlated_residuals, ignore_index=True)
        if age_bin_correlated_residuals else pd.DataFrame()
    )
    result.diagnostic = {
        "model": "Age-bin within-bin age model" if within_bin else "Naive age-bin model",
        "n_samples": len(age_bin_log_expression),
        "residual_sd": _residual_sd(age_bin_residuals),
        "residual_sd_scale": "log(normalized count + 1)",
        "r_squared": float(age_bin_fit.rsquared),
        "r_squared_label": "In-sample R²",
        "fixed_effects_r_squared": np.nan,
    }
    age_bin_model_result = _ols_result_table(
        age_bin_fit, age_bin_design_matrix.columns.astype(str).tolist(),
    )
    age_bin_samples = age_bin_model_metadata.copy()
    age_bin_samples.insert(0, "pseudobulk_id", age_bin_samples.index.astype(str))
    age_bin_samples["raw_count"] = age_bin_target_counts
    age_bin_samples["naive_normalized_count"] = age_bin_normalized_counts
    age_bin_samples["naive_log_expression"] = age_bin_log_expression
    age_bin_samples["fitted_expression"] = np.asarray(age_bin_fit.fittedvalues, dtype=float)
    age_bin_samples["residual"] = np.asarray(age_bin_fit.resid, dtype=float)
    age_bin_predictions = []
    for age_bin in observed_age_bins:
        standardized = age_bin_model_metadata.copy()
        standardized["age_bin"] = pd.Categorical(
            [age_bin] * len(standardized), categories=observed_age_bins, ordered=True,
        )
        if within_bin:
            standardized["within_bin_age"] = 0.0
        standardized_design = FormulaicContrasts(
            standardized, age_bin_design,
        ).design_matrix.to_numpy(dtype=float)
        average_design = standardized_design.mean(axis=0)
        prediction = age_bin_fit.t_test(average_design[None, :])
        interval = np.asarray(prediction.conf_int(), dtype=float)[0]
        age_bin_predictions.append({
            "age_bin": age_bin,
            "age_bin_start": _age_bin_bounds(age_bin)[0],
            "age_bin_end": _age_bin_bounds(age_bin)[1],
            "n_samples": int((age_bin_samples["age_bin"].astype(str) == age_bin).sum()),
            "fitted_expression": float(np.asarray(prediction.effect).reshape(-1)[0]),
            "ci_lower": float(interval[0]),
            "ci_upper": float(interval[1]),
        })
    age_bin_predictions = pd.DataFrame(age_bin_predictions)

    result.summary['status'] = 'complete'
    result.samples = age_bin_samples
    result.coefficients = age_bin_model_result
    result.predictions = age_bin_predictions
    result.correlations = age_bin_top_correlations
    result.correlated_residuals = age_bin_correlated_residuals
    result.comparison = _exploratory_infant_adult_contrast(
        age_bin_model_metadata, age_bin_design, observed_age_bins, age_bin_fit,
        bin_width=bin_width,
    )
    return result


def _fit_study_slope_profile(prepared, naive_log_expression):
    fit_ready = []
    def empty_result():
        return SimpleNamespace(
            summary={}, diagnostic=None, residuals=np.full(len(prepared.model_metadata), np.nan),
            coefficients=pd.DataFrame(columns=["term", "coefficient", "standard_error", "t_value", "p_value", "ci_lower", "ci_upper", "parameter_role", "study", "interpretation"]),
            slopes=pd.DataFrame(columns=["study", "slope", "standard_error", "t_value", "p_value", "ci_lower", "ci_upper"]),
            predictions=pd.DataFrame(columns=["study", "age", "fitted_expression"]),
        )
    def fit():
        try:
            return _fit_study_slope_profile_impl(prepared, naive_log_expression, fit_ready=fit_ready)
        except ValueError as exc:
            if not fit_ready:
                raise
            raise RuntimeError(f"Study-slope fitting or diagnostics failed: {exc}") from exc
    return _run_optional_profile_model("Study-slope model", fit, empty_result)


def _fit_study_slope_profile_impl(prepared, naive_log_expression, *, fit_ready=None):
    """Skip unsupported study-specific slopes without dropping the merged fit."""
    from formulaic_contrasts import FormulaicContrasts

    model_metadata, varying_terms = prepared.model_metadata, prepared.varying_terms
    # Allow study-specific age slopes with study intercepts. Study site is
    # omitted here because it is nested within study and would be redundant.
    slope_model_metadata = model_metadata.copy()
    study_levels = categorical_levels("study", slope_model_metadata["study"])
    slope_model_metadata["study"] = pd.Categorical(
        slope_model_metadata["study"], categories=study_levels,
    )
    slope_terms = ["age * study"]
    slope_terms.extend(term for term in varying_terms if term != "age")
    slope_design = "~ " + " + ".join(slope_terms)
    slope_design_matrix = FormulaicContrasts(
        slope_model_metadata, slope_design,
    ).design_matrix
    slope_numeric_design = slope_design_matrix.to_numpy(dtype=float)
    slope_rank = int(np.linalg.matrix_rank(slope_numeric_design))
    result = SimpleNamespace(
        summary={"status": "complete", "design": slope_design, "studies": study_levels,
                 "n_samples": len(slope_model_metadata)},
        diagnostic=None,
        residuals=np.full(len(model_metadata), np.nan),
        coefficients=pd.DataFrame(columns=["term", "coefficient", "standard_error", "t_value",
                                           "p_value", "ci_lower", "ci_upper", "parameter_role",
                                           "study", "interpretation"]),
        slopes=pd.DataFrame(columns=["study", "slope", "standard_error", "t_value", "p_value", "ci_lower", "ci_upper"]),
        predictions=pd.DataFrame(columns=["study", "age", "fitted_expression"]),
    )
    if slope_rank < slope_numeric_design.shape[1] or len(slope_model_metadata) <= slope_rank:
        return _skip_profile_comparison(result,
            f"Study-slope design {slope_design!r} is not estimable for "
            f"{len(slope_model_metadata)} samples"
        )
    if fit_ready is not None:
        fit_ready.append(True)
    study_slope_fit = _fit_profile_ols(naive_log_expression, slope_numeric_design)
    study_slope_residuals = np.asarray(study_slope_fit.resid, dtype=float)
    result.diagnostic = {
        "model": "Naive age model with study-specific slopes",
        "n_samples": len(naive_log_expression),
        "residual_sd": _residual_sd(study_slope_residuals),
        "residual_sd_scale": "log(normalized count + 1)",
        "r_squared": float(study_slope_fit.rsquared),
        "r_squared_label": "In-sample R²",
        "fixed_effects_r_squared": np.nan,
    }
    study_slope_model_result = _ols_result_table(
        study_slope_fit, slope_design_matrix.columns.astype(str).tolist(),
    )
    study_slope_rows = []
    study_slope_lines = []
    for study in study_levels:
        contrast_metadata = pd.concat(
            [slope_model_metadata.iloc[[0]].copy(), slope_model_metadata.iloc[[0]].copy()],
            ignore_index=True,
        )
        contrast_metadata["age"] = [0.0, 1.0]
        contrast_metadata["study"] = pd.Categorical(
            [study, study], categories=study_levels,
        )
        contrast_design = FormulaicContrasts(
            contrast_metadata, slope_design,
        ).design_matrix.to_numpy(dtype=float)
        contrast = contrast_design[1] - contrast_design[0]
        slope_test = study_slope_fit.t_test(contrast[None, :])
        slope_interval = np.asarray(slope_test.conf_int(), dtype=float)[0]
        study_slope_rows.append({
            "study": study,
            "slope": float(np.asarray(slope_test.effect).reshape(-1)[0]),
            "standard_error": float(np.asarray(slope_test.sd).reshape(-1)[0]),
            "t_value": float(np.asarray(slope_test.tvalue).reshape(-1)[0]),
            "p_value": float(np.asarray(slope_test.pvalue).reshape(-1)[0]),
            "ci_lower": float(slope_interval[0]),
            "ci_upper": float(slope_interval[1]),
        })
        group = slope_model_metadata.loc[slope_model_metadata["study"].astype(str) == study]
        age_grid = np.linspace(float(group["age"].min()), float(group["age"].max()), 100)
        line_metadata = pd.concat(
            [slope_model_metadata.iloc[[0]].copy()] * len(age_grid), ignore_index=True,
        )
        line_metadata["age"] = age_grid
        line_metadata["study"] = pd.Categorical(
            [study] * len(age_grid), categories=study_levels,
        )
        if "log10_total_counts" in line_metadata:
            line_metadata["log10_total_counts"] = float(
                slope_model_metadata["log10_total_counts"].mean()
            )
        for column in ("sex", "cmv"):
            if column in line_metadata and column in slope_design:
                reference = categorical_levels(column, slope_model_metadata[column])[0]
                line_metadata[column] = pd.Categorical(
                    [reference] * len(age_grid),
                    categories=categorical_levels(column, slope_model_metadata[column]),
                )
        line_design = FormulaicContrasts(
            line_metadata, slope_design,
        ).design_matrix.to_numpy(dtype=float)
        study_slope_lines.append(pd.DataFrame({
            "study": study,
            "age": age_grid,
            "fitted_expression": line_design @ np.asarray(study_slope_fit.params),
        }))
    study_slope_result = pd.DataFrame(study_slope_rows)
    study_slope_model_result = _annotate_study_slope_coefficients(
        study_slope_model_result, study_slope_result, study_levels,
    )
    study_slope_predictions = pd.concat(study_slope_lines, ignore_index=True)

    result.residuals = study_slope_residuals
    result.coefficients = study_slope_model_result
    result.slopes = study_slope_result
    result.predictions = study_slope_predictions
    return result


def _fit_mixed_age_profile_impl(prepared, naive_log_expression):
    """Fit the mixed model and retain its independent diagnostics."""
    model_metadata = prepared.model_metadata
    varying_terms = prepared.varying_terms
    fit_diagnostics_rows = []
    slope_model_metadata = model_metadata.copy()
    study_levels = categorical_levels("study", slope_model_metadata["study"])
    slope_model_metadata["study"] = pd.Categorical(
        slope_model_metadata["study"], categories=study_levels,
    )

    # Keep study baselines as fixed effects while partially pooling age slopes
    # with a random slope deviation for each study. Centering age makes the
    # fixed study intercepts refer to a typical sample age and improves fit
    # conditioning; it does not change the per-year slope interpretation.
    mixed_model_metadata = slope_model_metadata.copy()
    mean_age = float(mixed_model_metadata["age"].mean())
    mixed_model_metadata["age_centered"] = mixed_model_metadata["age"] - mean_age
    for column in ("sex", "cmv"):
        if column in mixed_model_metadata and column in varying_terms:
            mixed_model_metadata[column] = pd.Categorical(
                mixed_model_metadata[column],
                categories=categorical_levels(column, mixed_model_metadata[column]),
            )
    mixed_covariates = [
        f"C({term})" if term in {"sex", "cmv"} else term
        for term in varying_terms if term != "age"
    ]
    mixed_formula_terms = ["age_centered", "C(study)", *mixed_covariates]
    mixed_formula = "naive_log_expression ~ " + " + ".join(mixed_formula_terms)
    mixed_model_metadata["naive_log_expression"] = naive_log_expression
    import statsmodels.formula.api as smf

    mixed_fit = None
    mixed_fit_errors = []
    mixed_fit_warnings = []
    for method in ("lbfgs", "powell"):
        try:
            with warnings.catch_warnings(record=True) as caught_warnings:
                warnings.simplefilter("always")
                candidate = smf.mixedlm(
                    mixed_formula,
                    data=mixed_model_metadata,
                    groups=mixed_model_metadata["study"],
                    re_formula="0 + age_centered",
                ).fit(reml=True, method=method, disp=False)
            mixed_fit_warnings.extend(
                f"{warning.category.__name__}: {warning.message}"
                for warning in caught_warnings
            )
            mixed_fit = candidate
            if candidate.converged:
                break
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            mixed_fit_errors.append(f"{method}: {type(exc).__name__}: {exc}")
    if mixed_fit is None:
        raise RuntimeError(
            "The study random-slope mixed model could not be fit: "
            + "; ".join(mixed_fit_errors)
        )
    mixed_prediction_model = mixed_fit
    random_slope_variance = float(mixed_fit.cov_re.iloc[0, 0])
    if random_slope_variance <= 1e-10:
        # At a zero-variance boundary MixedLM's Hessian is singular. Do not
        # request its standard errors or confidence intervals: statsmodels
        # computes square roots of invalid covariance diagonals there. Use the
        # fixed-effects OLS fit for estimates, uncertainty, and predictions.
        boundary_fixed_fit = smf.ols(
            mixed_formula, data=mixed_model_metadata,
        ).fit()
        mixed_fixed = boundary_fixed_fit.params
        mixed_standard_errors = boundary_fixed_fit.bse.loc[mixed_fixed.index]
        mixed_statistics = boundary_fixed_fit.tvalues.loc[mixed_fixed.index]
        mixed_p_values = boundary_fixed_fit.pvalues.loc[mixed_fixed.index]
        mixed_confidence = boundary_fixed_fit.conf_int().loc[mixed_fixed.index]
        mixed_prediction_model = boundary_fixed_fit
        mixed_uncertainty_note = (
            "Fixed-effects OLS because the random-slope variance is at its boundary"
        )
    else:
        mixed_fixed = mixed_fit.fe_params
        mixed_confidence = mixed_fit.conf_int().loc[mixed_fixed.index]
        mixed_standard_errors = mixed_fit.bse_fe.loc[mixed_fixed.index].copy()
        mixed_statistics = mixed_fit.tvalues.loc[mixed_fixed.index].copy()
        mixed_p_values = mixed_fit.pvalues.loc[mixed_fixed.index].copy()
        mixed_uncertainty_note = "MixedLM Wald intervals"
        if not np.isfinite(mixed_standard_errors).all():
            # Preserve the converged mixed-model estimates and random effects;
            # use fixed-effects OLS only to provide finite uncertainty estimates.
            boundary_fixed_fit = smf.ols(
                mixed_formula, data=mixed_model_metadata,
            ).fit()
            mixed_standard_errors = boundary_fixed_fit.bse.loc[mixed_fixed.index]
            mixed_statistics = boundary_fixed_fit.tvalues.loc[mixed_fixed.index]
            mixed_p_values = boundary_fixed_fit.pvalues.loc[mixed_fixed.index]
            mixed_confidence = boundary_fixed_fit.conf_int().loc[mixed_fixed.index]
            mixed_uncertainty_note = (
                "Fixed-effects OLS uncertainty because mixed-model uncertainty was not finite"
            )
    mixed_model_result = pd.DataFrame({
        "term": mixed_fixed.index.astype(str),
        "coefficient": mixed_fixed.to_numpy(dtype=float),
        "standard_error": mixed_standard_errors.to_numpy(dtype=float),
        "test_statistic": mixed_statistics.to_numpy(dtype=float),
        "p_value": mixed_p_values.to_numpy(dtype=float),
        "ci_lower": mixed_confidence.iloc[:, 0].to_numpy(dtype=float),
        "ci_upper": mixed_confidence.iloc[:, 1].to_numpy(dtype=float),
    })
    fixed_age_slope = float(mixed_fixed["age_centered"])
    mixed_slope_rows = []
    mixed_slope_lines = []
    random_slope_deviations = {}
    if random_slope_variance > 1e-10:
        try:
            random_slope_deviations = {
                study: float(mixed_fit.random_effects[study].iloc[0])
                for study in study_levels
            }
        except (ValueError, np.linalg.LinAlgError) as exc:
            mixed_fit_warnings.append(
                "Random effects unavailable from singular covariance; "
                f"using zero conditional deviations ({type(exc).__name__})."
            )
    for study in study_levels:
        random_slope_deviation = random_slope_deviations.get(study, 0.0)
        mixed_slope_rows.append({
            "study": study,
            "fixed_age_slope": fixed_age_slope,
            "random_slope_deviation": random_slope_deviation,
            "conditional_age_slope": fixed_age_slope + random_slope_deviation,
        })
        group = mixed_model_metadata.loc[mixed_model_metadata["study"].astype(str) == study]
        age_grid = np.linspace(float(group["age"].min()), float(group["age"].max()), 100)
        line_metadata = pd.DataFrame({
            "age_centered": age_grid - mean_age,
            "study": pd.Categorical([study] * len(age_grid), categories=study_levels),
        })
        for term in varying_terms:
            if term in {"age", "study_site"}:
                continue
            if term in {"sex", "cmv"}:
                levels = categorical_levels(term, mixed_model_metadata[term])
                line_metadata[term] = pd.Categorical([levels[0]] * len(age_grid), categories=levels)
            elif term == "log10_total_counts":
                line_metadata[term] = float(mixed_model_metadata[term].mean())
            else:
                line_metadata[term] = mixed_model_metadata[term].iloc[0]
        fixed_prediction = np.asarray(mixed_prediction_model.predict(line_metadata), dtype=float)
        mixed_slope_lines.append(pd.DataFrame({
            "study": study,
            "age": age_grid,
            "fitted_expression": fixed_prediction + random_slope_deviation * (age_grid - mean_age),
        }))
    mixed_study_slopes = pd.DataFrame(mixed_slope_rows)
    mixed_study_predictions = pd.concat(mixed_slope_lines, ignore_index=True)
    mixed_fixed_sample_fitted = np.asarray(
        mixed_prediction_model.predict(mixed_model_metadata), dtype=float,
    )
    mixed_sample_slope_deviation = mixed_model_metadata["study"].astype(str).map(
        random_slope_deviations,
    ).fillna(0.0).to_numpy(dtype=float)
    mixed_model_residuals = (
        naive_log_expression
        - mixed_fixed_sample_fitted
        - mixed_sample_slope_deviation * mixed_model_metadata["age_centered"].to_numpy(dtype=float)
    )
    mixed_fixed_effects_r_squared = _in_sample_r_squared(
        naive_log_expression, mixed_fixed_sample_fitted,
    )
    mixed_conditional_fitted = naive_log_expression - mixed_model_residuals
    fit_diagnostics_rows.append({
        "model": "Naive mixed age model",
        "n_samples": len(naive_log_expression),
        "residual_sd": _residual_sd(mixed_model_residuals),
        "residual_sd_scale": "log(normalized count + 1), conditional on study slopes",
        "r_squared": _in_sample_r_squared(
            naive_log_expression, mixed_conditional_fitted,
        ),
        "r_squared_label": "Conditional in-sample R²",
        "fixed_effects_r_squared": mixed_fixed_effects_r_squared,
    })
    mixed_model_diagnostics = {
        "design": mixed_formula,
        "n_samples": len(mixed_model_metadata),
        "n_studies": len(study_levels),
        "studies": study_levels,
        "mean_age_years": mean_age,
        "converged": bool(mixed_fit.converged),
        "optimizer": str(mixed_fit.method if hasattr(mixed_fit, "method") else "unknown"),
        "random_slope_sd_per_year": float(np.sqrt(max(random_slope_variance, 0.0))),
        "residual_sd": float(np.sqrt(float(mixed_fit.scale))),
        "fixed_effect_uncertainty": mixed_uncertainty_note,
        "warnings": [*mixed_fit_errors, *mixed_fit_warnings],
        "interpretation": (
            "The fixed age coefficient is the across-study mean slope; each "
            "conditional study slope adds its partially pooled random slope deviation."
        ),
    }

    return SimpleNamespace(
        summary={**mixed_model_diagnostics, "status": "complete"},
        diagnostic=fit_diagnostics_rows[0], coefficients=mixed_model_result,
        slopes=mixed_study_slopes, predictions=mixed_study_predictions,
        residuals=mixed_model_residuals,
    )


def _fit_mixed_age_profile(prepared, naive_log_expression):
    def empty_result():
        return SimpleNamespace(
            summary={}, diagnostic=None, residuals=np.full(len(prepared.model_metadata), np.nan),
            coefficients=pd.DataFrame(columns=["term", "coefficient", "standard_error", "test_statistic", "p_value", "ci_lower", "ci_upper"]),
            slopes=pd.DataFrame(columns=["study", "fixed_age_slope", "random_slope_deviation", "conditional_age_slope"]),
            predictions=pd.DataFrame(columns=["study", "age", "fitted_expression"]),
        )
    def fit():
        try:
            return _fit_mixed_age_profile_impl(prepared, naive_log_expression)
        except ValueError as exc:
            raise RuntimeError(f"Mixed model fitting failed: {exc}") from exc
    return _run_optional_profile_model("Mixed age model", fit, empty_result)


def _fit_naive_linear_profile(prepared, expression):
    def fit():
        fitted = _fit_profile_ols(expression, prepared.numeric_design)
        residuals = np.asarray(fitted.resid, dtype=float)
        try:
            coefficients = _ols_result_table(fitted, prepared.design_matrix.columns.astype(str).tolist())
        except ValueError as exc:
            raise RuntimeError(f"Linear model diagnostics failed: {exc}") from exc
        return SimpleNamespace(
            summary={"status": "complete"},
            fitted=np.asarray(fitted.fittedvalues, dtype=float), residuals=residuals,
            coefficients=coefficients,
            diagnostic={"model": "Naive linear age model", "n_samples": len(expression),
                        "residual_sd": _residual_sd(residuals),
                        "residual_sd_scale": "log(normalized count + 1)",
                        "r_squared": float(fitted.rsquared), "r_squared_label": "In-sample R²",
                        "fixed_effects_r_squared": np.nan},
        )

    def empty_result():
        return SimpleNamespace(
            summary={}, diagnostic=None, fitted=np.full(len(expression), np.nan),
            residuals=np.full(len(expression), np.nan),
            coefficients=pd.DataFrame(columns=["term", "coefficient", "standard_error", "t_value", "p_value", "ci_lower", "ci_upper"]),
        )
    return _run_optional_profile_model("Naive linear age model", fit, empty_result)


def _fit_profile(
    *, input_path: Path, config_path: Path, cell_type: str, gene: str,
    output_dir: Path, cpus: int, differential_expression_dir: Path | None = None,
    prepared_model_dir: Path | None = None, render: bool = True,
) -> Path:
    prepared = _prepare_profile_inputs(
        input_path=input_path, config_path=config_path, cell_type=cell_type, gene=gene,
    )
    spec = prepared.spec
    cell_type = prepared.cell_type
    metadata = prepared.metadata
    exclusions = prepared.exclusions
    studies = prepared.studies
    fit_genes = prepared.fit_genes
    counts = prepared.counts
    model_metadata = prepared.model_metadata
    design = prepared.design
    design_matrix = prepared.design_matrix
    fit_diagnostics_rows = []
    profile_output_root = output_dir
    output_dir = output_dir / slugify(cell_type) / slugify(gene)
    gene_position = fit_genes.get_loc(gene)

    # Normalize to the geometric mean of the included samples' full-library
    # totals, then fit log(normalized count + 1) with the same design matrix.
    total_counts = pd.to_numeric(model_metadata["total_counts"], errors="coerce").to_numpy(
        dtype=float,
    )
    if not np.isfinite(total_counts).all() or (total_counts <= 0).any():
        raise ValueError("Naive normalization requires positive finite sample total_counts")
    geometric_mean_total_counts = float(np.exp(np.mean(np.log(total_counts))))
    naive_size_factors = total_counts / geometric_mean_total_counts
    naive_normalized_count = counts[:, gene_position] / naive_size_factors
    naive_log_expression = np.log(naive_normalized_count + 1.0)
    naive = _fit_naive_linear_profile(prepared, naive_log_expression)
    if naive.diagnostic is not None:
        fit_diagnostics_rows.append(naive.diagnostic)

    age_bin = _fit_age_bin_profile(prepared, gene)
    if age_bin.diagnostic is not None:
        fit_diagnostics_rows.append(age_bin.diagnostic)

    within_bin = _fit_age_bin_profile(prepared, gene, within_bin=True)
    if within_bin.diagnostic is not None:
        fit_diagnostics_rows.append(within_bin.diagnostic)

    study_slope = _fit_study_slope_profile(prepared, naive_log_expression)
    if study_slope.diagnostic is not None:
        fit_diagnostics_rows.append(study_slope.diagnostic)
    mixed = _fit_mixed_age_profile(prepared, naive_log_expression)
    if mixed.diagnostic is not None:
        fit_diagnostics_rows.append(mixed.diagnostic)

    counts_df = pd.DataFrame(counts, index=metadata.index, columns=fit_genes)
    dds, age_results, model_cache_key, model_cache_reused = _load_or_fit_deseq2_model(
        input_path=input_path,
        config_path=config_path,
        cache_parent=profile_output_root / slugify(cell_type) / ".model_fit_cache",
        cell_type=cell_type,
        genes=fit_genes,
        counts_df=counts_df,
        metadata=model_metadata,
        design_matrix=design_matrix,
        alpha=float(spec["alpha"]),
        cpus=cpus, prepared_model_dir=prepared_model_dir,
    )
    gene_result = age_results.loc[[gene]].reset_index(names="gene")
    exploratory_age_comparison = age_bin.comparison
    if exploratory_age_comparison is not None:
        adult_age_log2_fold_change = _finite_or_none(
            gene_result["log2FoldChange"].iloc[0]
        )
        exploratory_age_comparison.update({
            "adult_age_log2_fold_change_per_year": adult_age_log2_fold_change,
            "adult_age_log2_fold_change_20_year_projection": (
                adult_age_log2_fold_change * 20.0
                if adult_age_log2_fold_change is not None else None
            ),
            "adult_age_p_value": _finite_or_none(gene_result["pvalue"].iloc[0]),
            "adult_age_adjusted_p_value": _finite_or_none(gene_result["padj"].iloc[0]),
        })
    age_result_columns = [
        column for column in ("log2FoldChange", "pvalue", "padj")
        if column in age_results.columns
    ]
    age_result_by_gene = age_results[age_result_columns].copy()
    age_result_by_gene.index = age_result_by_gene.index.astype(str)
    age_result_by_gene.index.name = "gene"
    age_bin.correlations = age_bin.correlations.merge(
        age_result_by_gene.reset_index(), on="gene", how="left", validate="one_to_one"
    )
    within_bin.correlations = within_bin.correlations.merge(
        age_result_by_gene.reset_index(), on="gene", how="left", validate="one_to_one"
    )

    # Capture final-model diagnostics before adding the VST layer for downstream use.
    variance = dds.var.copy()
    # Reconstruct fitted means from the final coefficients, as the Wald test
    # does. The cached _mu_LFC can still contain pre-Cook-refit means.
    fitted_means = fitted_means_from_final_coefficients(dds)
    gene_dispersion = float(variance.loc[gene, "dispersions"])
    gene_mean = fitted_means[:, gene_position]
    gene_variance = gene_mean + gene_dispersion * np.square(gene_mean)
    if not np.isfinite(gene_variance).all() or (gene_variance <= 0).any():
        raise ValueError(f"The fitted model did not produce valid Pearson residuals for {gene!r}")
    gene_pearson_residuals = (
        counts[:, gene_position] - gene_mean
    ) / np.sqrt(gene_variance)
    fit_diagnostics_rows.append({
        "model": "PyDESeq2",
        "n_samples": len(gene_pearson_residuals),
        "residual_sd": _residual_sd(gene_pearson_residuals),
        "residual_sd_scale": "Pearson residuals",
        "r_squared": np.nan,
        "r_squared_label": "Not reported for negative-binomial GLM",
        "fixed_effects_r_squared": np.nan,
    })
    all_dispersions = pd.to_numeric(
        variance["dispersions"], errors="coerce",
    ).to_numpy(dtype=float)
    all_gene_variances = fitted_means + all_dispersions[None, :] * np.square(fitted_means)
    valid_residual_genes = (
        np.isfinite(all_dispersions) & (all_dispersions >= 0)
        & np.isfinite(fitted_means).all(axis=0)
        & np.isfinite(all_gene_variances).all(axis=0)
        & (all_gene_variances > 0).all(axis=0)
    )
    residual_gene_names = fit_genes[valid_residual_genes]
    residual_matrix = (
        counts[:, valid_residual_genes] - fitted_means[:, valid_residual_genes]
    ) / np.sqrt(all_gene_variances[:, valid_residual_genes])
    residual_correlations = _summarize_residual_correlations(
        residual_matrix, residual_gene_names, gene, model_metadata,
    )
    correlation_table = residual_correlations.correlations
    top_correlated = residual_correlations.top_correlated
    top_correlated_residuals = residual_correlations.top_correlated_residuals
    normalized = np.asarray(dds.layers["normed_counts"])
    vst_counts = np.asarray(dds.layers["vst_counts"])
    gene_samples = model_metadata.copy()
    gene_samples.insert(0, "pseudobulk_id", gene_samples.index.astype(str))
    gene_samples["raw_count"] = counts[:, gene_position]
    gene_samples["fitted_mean"] = gene_mean
    gene_samples["size_factor"] = np.asarray(dds.obs["size_factors"], dtype=float)
    gene_samples["fitted_normalized_mean"] = gene_mean / gene_samples["size_factor"]
    gene_samples["pearson_residual"] = gene_pearson_residuals
    gene_samples["normalized_count"] = normalized[:, gene_position]
    gene_samples["vst_count"] = vst_counts[:, gene_position]
    gene_samples["naive_size_factor"] = naive_size_factors
    gene_samples["naive_normalized_count"] = naive_normalized_count
    gene_samples["naive_log_expression"] = naive_log_expression
    gene_samples["naive_fitted"] = naive.fitted
    gene_samples["naive_residual"] = naive.residuals
    gene_samples["study_slope_residual"] = study_slope.residuals
    gene_samples["mixed_model_residual"] = mixed.residuals
    cook_samples = cook_gene_sample_diagnostics(dds, gene)

    output_dir.mkdir(parents=True, exist_ok=True)
    cross_cell_type_trajectories, cross_cell_type_trajectory_support = (
        _collect_cross_cell_type_trajectories(differential_expression_dir, gene)
    )
    gene_samples.to_csv(output_dir / "gene_sample_counts.csv", index=False)
    cook_samples.to_csv(output_dir / "gene_cook_diagnostics.csv", index=False)
    gene_result.to_csv(output_dir / "gene_age_result.csv", index=False)
    infant_adult_comparison = (
        pd.DataFrame([exploratory_age_comparison])
        if exploratory_age_comparison is not None else pd.DataFrame(columns=[
            "comparison", "age_5_bin", "age_25_bin",
            "age_bin_effect_log2_count_plus_1",
            "age_bin_standard_error_log2_count_plus_1",
            "age_bin_ci_lower_log2_count_plus_1",
            "age_bin_ci_upper_log2_count_plus_1", "age_bin_p_value",
            "adult_age_log2_fold_change_per_year",
            "adult_age_log2_fold_change_20_year_projection",
            "adult_age_p_value", "adult_age_adjusted_p_value",
        ])
    )
    infant_adult_comparison.to_csv(
        output_dir / "exploratory_infant_adult_comparison.csv", index=False,
    )
    naive.coefficients.to_csv(output_dir / "naive_linear_model_result.csv", index=False)
    age_bin.samples.to_csv(output_dir / "naive_age_bin_samples.csv", index=False)
    age_bin.coefficients.to_csv(output_dir / "naive_age_bin_model_result.csv", index=False)
    age_bin.predictions.to_csv(output_dir / "naive_age_bin_predictions.csv", index=False)
    age_bin.study_trajectories.to_csv(
        output_dir / "study_age_bin_trajectories.csv", index=False,
    )
    age_bin.study_support.to_csv(
        output_dir / "study_age_bin_trajectory_support.csv", index=False,
    )
    age_bin.correlations.to_csv(
        output_dir / "age_bin_residual_correlations.csv", index=False,
    )
    age_bin.correlated_residuals.to_csv(
        output_dir / "age_bin_correlated_gene_residuals.csv", index=False,
    )
    within_bin.samples.to_csv(output_dir / "within_bin_samples.csv", index=False)
    within_bin.coefficients.to_csv(output_dir / "within_bin_model_result.csv", index=False)
    within_bin.predictions.to_csv(output_dir / "within_bin_predictions.csv", index=False)
    within_bin.correlations.to_csv(output_dir / "within_bin_residual_correlations.csv", index=False)
    within_bin.correlated_residuals.to_csv(
        output_dir / "within_bin_correlated_gene_residuals.csv", index=False,
    )
    study_slope.coefficients.to_csv(
        output_dir / "naive_study_slope_model_result.csv", index=False,
    )
    study_slope.slopes.to_csv(output_dir / "naive_study_slopes.csv", index=False)
    study_slope.predictions.to_csv(
        output_dir / "naive_study_slope_predictions.csv", index=False,
    )
    cross_cell_type_trajectories.to_csv(
        output_dir / "cross_cell_type_age_trajectories.csv", index=False,
    )
    cross_cell_type_trajectory_support.to_csv(
        output_dir / "cross_cell_type_age_trajectory_support.csv", index=False,
    )
    fit_diagnostics = pd.DataFrame(fit_diagnostics_rows)
    fit_diagnostics.to_csv(output_dir / "model_fit_diagnostics.csv", index=False)
    mixed.coefficients.to_csv(output_dir / "naive_mixed_model_fixed_effects.csv", index=False)
    mixed.slopes.to_csv(output_dir / "naive_mixed_model_study_slopes.csv", index=False)
    mixed.predictions.to_csv(
        output_dir / "naive_mixed_model_predictions.csv", index=False,
    )
    correlation_table.to_csv(output_dir / "gene_residual_correlations.csv", index=False)
    top_correlated_residuals.to_csv(
        output_dir / "top_correlated_gene_residuals.csv", index=False,
    )
    full_vst = pd.DataFrame(vst_counts, index=metadata.index.astype(str), columns=fit_genes)
    full_vst.index.name = "pseudobulk_id"
    full_vst.to_csv(output_dir / "vst_normalized_counts.csv.gz", compression="gzip")
    model_metadata.assign(pseudobulk_id=model_metadata.index.astype(str)).to_csv(
        output_dir / "fit_sample_metadata.csv", index=False,
    )

    variance_table = variance.copy()
    if "_normed_means" not in variance_table:
        raise ValueError("PyDESeq2 did not return normalized means for dispersion diagnostics")
    variance_table["mean_normalized_count"] = variance_table["_normed_means"]
    variance_table["gene"] = variance_table.index.astype(str)
    variance_table["is_target_gene"] = variance_table["gene"] == gene
    variance_table.to_csv(output_dir / "mean_variance.csv", index=False)

    top_gene_correlations = top_correlated.merge(
        variance_table[["gene", "mean_normalized_count", "dispersions"]].reset_index(
            drop=True,
        ),
        # `variance_table` keeps a gene-named index as well as a gene column.
        # Drop the index name so pandas treats the merge key unambiguously.
        on="gene",
        validate="one_to_one",
    )
    target_variance = variance_table.loc[variance_table["gene"] == gene].iloc[0]
    target_correlation_row = pd.DataFrame([{
        "gene": gene,
        "pearson_r": 1.0,
        "absolute_pearson_r": 1.0,
        "correlation_direction": "self",
        "mean_normalized_count": target_variance["mean_normalized_count"],
        "dispersions": target_variance["dispersions"],
    }])
    top_gene_correlations = pd.concat(
        [target_correlation_row, top_gene_correlations], ignore_index=True,
    )
    top_gene_correlations.to_csv(
        output_dir / "top_gene_residual_correlations.csv", index=False,
    )

    result = gene_result.iloc[0].to_dict()
    optional_models = {
        "naive_linear_model": naive.summary, "age_bin_model": age_bin.summary,
        "within_bin_model": within_bin.summary, "study_slope_model": study_slope.summary,
        "mixed_model": mixed.summary,
    }
    failed_models = [name for name, details in optional_models.items() if details.get("status") == "failed"]
    summary = {
        "cell_type": cell_type,
        "gene": gene,
        "status": "partial" if failed_models else "complete",
        "failed_models": failed_models,
        "input": str(input_path),
        "design": design,
        "geometric_mean_total_counts": geometric_mean_total_counts,
        "naive_linear_model": naive.summary,
        "age_bin_model": age_bin.summary,
        "within_bin_model": within_bin.summary,
        "study_slope_model": study_slope.summary,
        "mixed_model": mixed.summary,
        "n_samples": len(model_metadata),
        "n_studies": len(studies),
        "studies": studies,
        "n_genes_fit": len(fit_genes),
        "cook_diagnostics": {
            "n_outlier_samples": int(cook_samples["cook_outlier"].sum()),
            "n_replaced_samples": int(cook_samples["count_replaced"].sum()),
            "cutoff": float(cook_samples["cooks_cutoff"].iloc[0]),
            "gene_refitted": bool(cook_samples["gene_refitted"].iloc[0]),
        },
        "model_fit_cache": {
            "key": model_cache_key,
            "reused": model_cache_reused,
        },
        "metadata_exclusions": exclusions,
        "age_result": {
            key: (None if pd.isna(value) else float(value) if isinstance(value, np.number) else str(value))
            for key, value in result.items()
        },
        "exploratory_infant_adult_comparison": exploratory_age_comparison,
        "outputs": [
            "gene_sample_counts.csv", "gene_cook_diagnostics.csv",
            "gene_age_result.csv", "mean_variance.csv",
            "exploratory_infant_adult_comparison.csv",
            "model_fit_diagnostics.csv",
            "naive_linear_model_result.csv", "naive_age_bin_samples.csv",
            "naive_age_bin_model_result.csv", "naive_age_bin_predictions.csv",
            "age_bin_residual_correlations.csv", "age_bin_correlated_gene_residuals.csv",
            "within_bin_samples.csv", "within_bin_model_result.csv", "within_bin_predictions.csv",
            "within_bin_residual_correlations.csv", "within_bin_correlated_gene_residuals.csv",
            "naive_study_slope_model_result.csv", "naive_study_slopes.csv",
            "naive_study_slope_predictions.csv",
            "study_age_bin_trajectories.csv", "study_age_bin_trajectory_support.csv",
            "cross_cell_type_age_trajectories.csv",
            "cross_cell_type_age_trajectory_support.csv",
            "naive_mixed_model_fixed_effects.csv", "naive_mixed_model_study_slopes.csv",
            "naive_mixed_model_predictions.csv",
            "gene_residual_correlations.csv", "top_correlated_gene_residuals.csv",
            "top_gene_residual_correlations.csv",
            "fit_sample_metadata.csv", "vst_normalized_counts.csv.gz",
        ],
    }
    (output_dir / "fit_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    if not render:
        return output_dir
    template_path = Path(__file__).resolve().parents[1] / "reports" / "gene_profile_report.py"
    project_root = Path(__file__).resolve().parents[1]
    return generate_gene_profile_report(
        profile_dir=output_dir,
        template_path=template_path,
        project_root=project_root,
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Refit the merged DESeq2 model for one cell type and profile one gene"
    )
    parser.add_argument(
        "--cell-type", required=True, help="Configured cell-type label or unique slug"
    )
    parser.add_argument("--gene", help="Exact gene identifier in the pseudobulk object")
    # Rendering consumes the already-prepared files in --output-dir and does
    # not need the pseudobulk input. Keep input optional at parse time so the
    # workflow's render-only stage can use the same CLI; validate it for every
    # stage that reads expression data below.
    parser.add_argument("--input", type=Path)
    parser.add_argument("--config", type=Path, default=Path("config/pipeline.json"))
    parser.add_argument("--output-dir", type=Path, default=Path("output/analysis/per_gene"))
    parser.add_argument(
        "--differential-expression-dir", type=Path,
        help="Completed per-cell-type DE directory from run-de (optional)",
    )
    parser.add_argument("--cpus", type=int, default=1)
    parser.add_argument("--render-only", action="store_true")
    parser.add_argument("--template", type=Path)
    parser.add_argument("--prepare-model", action="store_true")
    parser.add_argument("--prepared-model", type=Path)
    parser.add_argument("--no-render", action="store_true")
    args = parser.parse_args()
    if args.render_only:
        if args.template is None:
            parser.error("--template is required with --render-only")
        print(generate_gene_profile_report(
            profile_dir=args.output_dir, template_path=args.template, project_root=Path.cwd(),
        ))
        return
    if args.prepare_model:
        if args.input is None:
            parser.error("--input is required with --prepare-model")
        print(prepare_profile_model(
            input_path=args.input, config_path=args.config, cell_type=args.cell_type,
            output_dir=args.output_dir, cpus=args.cpus,
        ))
        return
    if not args.gene:
        parser.error("--gene is required unless --prepare-model is used")
    if args.input is None:
        parser.error("--input is required unless --render-only is used")
    report = _fit_profile(
        input_path=args.input, config_path=args.config, cell_type=args.cell_type,
        gene=args.gene, output_dir=args.output_dir, cpus=args.cpus,
        differential_expression_dir=args.differential_expression_dir,
        prepared_model_dir=args.prepared_model, render=not args.no_render,
    )
    print(report)


if __name__ == "__main__":
    main()
