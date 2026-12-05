"""Per-study and cross-study pseudobulk aggregation."""
from __future__ import annotations

import logging
from collections.abc import Iterable
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

from .config import config_digest, tissue_settings
from .harmonize import _ensure_study_doi_categorical, _normalize_nullable_strings_for_h5ad
from .merge import (
    _annotate_gene_availability,
    _distribution,
    _gene_join_count_accounting,
    _legacy_bulk_metadata,
    _matrix_nnz_by_row,
    _merge_provenance,
    _merge_report,
    _stringify_mixed_object_columns,
    _write_report,
)

LOGGER = logging.getLogger(__name__)


def pseudobulk_study(
    input_path: Path,
    output_path: Path,
    report_path: Path,
    pipeline: dict,
    obs_schema: dict,
) -> dict:
    """Sum raw counts and retain only contract-defined bulk metadata."""
    import anndata as ad
    import scanpy as sc

    adata = sc.read_h5ad(input_path)
    tissues = adata.obs["tissue"].astype(str).unique()
    if len(tissues) != 1:
        raise ValueError(f"{input_path}: expected one tissue per study input, found {sorted(tissues)}")
    tissue = str(tissues[0])
    sample_subject_relationship = pipeline["merge"]["pseudobulk"]["sample_subject_relationship"]
    if sample_subject_relationship == "one_to_one":
        identity_columns = {"sample", "subject"}
        missing_identity = identity_columns - set(adata.obs)
        if missing_identity:
            raise ValueError(
                f"{input_path}: sample-to-subject validation columns are missing: "
                f"{sorted(missing_identity)}"
            )
        identity = adata.obs[["sample", "subject"]].astype("string")
        blank_ids = identity.apply(lambda column: column.str.strip() == "")
        if identity.isna().any().any() or blank_ids.any().any():
            raise ValueError(f"{input_path}: sample and subject IDs must be present for pseudobulk")
        samples_per_subject = identity.drop_duplicates().groupby("subject", observed=True)["sample"].nunique()
        subjects_per_sample = identity.drop_duplicates().groupby("sample", observed=True)["subject"].nunique()
        if (samples_per_subject > 1).any() or (subjects_per_sample > 1).any():
            raise ValueError(
                f"{input_path}: configured one-to-one sample/subject relationship was violated "
                f"({int((samples_per_subject > 1).sum())} subjects map to multiple samples; "
                f"{int((subjects_per_sample > 1).sum())} samples map to multiple subjects). "
                "Resolve sample identity or configure donor-aware repeated-measures analysis before DE."
            )
    groupby = list(tissue_settings(pipeline, tissue)["pseudobulk_groupby"])
    missing = set(groupby) - set(adata.obs)
    if missing:
        raise ValueError(f"{input_path}: pseudobulk grouping columns absent: {sorted(missing)}")
    # Convert categoricals before filling: a missing label must not require a
    # category mutation in source study metadata.
    groups = adata.obs[groupby].astype("string").fillna("not_provided").astype(str)
    group_index = pd.MultiIndex.from_frame(groups)
    codes, unique = pd.factorize(group_index, sort=True)
    membership = sparse.csr_matrix(
        (np.ones(adata.n_obs, dtype=np.int64), (codes, np.arange(adata.n_obs))),
        shape=(len(unique), adata.n_obs),
    )
    counts = membership @ adata.X
    if not sparse.issparse(counts):
        counts = sparse.csr_matrix(counts)
    metadata_columns = list(obs_schema["pseudobulk_metadata"])
    metadata_columns.extend(
        column for column in adata.obs.columns
        if column.startswith(("fullard_", "catching_")) and column not in metadata_columns
    )
    missing_metadata = set(metadata_columns) - set(adata.obs.columns)
    if missing_metadata:
        raise ValueError(
            f"{input_path}: pseudobulk metadata columns absent: {sorted(missing_metadata)}"
        )
    obs = _legacy_bulk_metadata(adata.obs, codes, len(unique), metadata_columns)
    for position, column in enumerate(groupby):
        obs[column] = unique.get_level_values(position).astype(str)
    study_id = str(adata.obs["study"].iloc[0])
    identifier_values = unique.to_list()
    if "study" not in groupby:
        identifier_values = [(study_id, *values) for values in identifier_values]
    obs.index = pd.Index(
        ["::".join(values) for values in identifier_values], name="pseudobulk_id"
    )
    obs["n_cells"] = np.bincount(codes, minlength=len(unique)).astype(int)
    obs["total_counts"] = np.asarray(counts.sum(axis=1)).ravel()
    obs["library_size"] = obs["total_counts"]
    obs["detected_genes"] = _matrix_nnz_by_row(counts).astype(int)
    output = ad.AnnData(X=counts, obs=obs, var=adata.var.copy())
    output.uns["pseudobulk"] = {
        "groupby": groupby,
        "metadata_policy": "harmonized_contract_sample_metadata",
        "source": str(input_path),
    }
    output.uns["pipeline_provenance"] = {
        "artifact_kind": "pseudobulk",
        "study": study_id,
        "configuration_sha256": config_digest(pipeline),
        "input": str(input_path),
        "pipeline_version": "0.1.0",
    }
    _ensure_study_doi_categorical(output)
    _normalize_nullable_strings_for_h5ad(output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    # Pseudobulks are small, dense downstream interchange inputs. Keep them
    # uncompressed; all cell-level H5AD artifacts use the configured compression.
    output.write_h5ad(output_path, compression=None)
    report = {
        "kind": "pseudobulk_study", "status": "complete",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(), "input": str(input_path),
        "study": str(adata.obs["study"].iloc[0]), "groupby": groupby,
        "input_cells": int(adata.n_obs), "input_genes": int(adata.n_vars),
        "n_pseudobulks": int(output.n_obs), "n_genes": int(output.n_vars),
        "cells_per_pseudobulk": _distribution(obs["n_cells"]),
        "configuration_sha256": config_digest(pipeline),
    }
    _write_report(report_path, report)
    return report


def merge_pseudobulks(
    input_paths: Iterable[Path], output_path: Path, report_path: Path, pipeline: dict
) -> dict:
    """Outer-join per-study pseudobulk matrices, treating missing genes as zero."""
    import anndata as ad
    import scanpy as sc

    paths = list(input_paths)
    parts = [sc.read_h5ad(path) for path in paths]
    if not parts:
        raise ValueError("No pseudobulk inputs supplied")
    merged = ad.concat(parts, join="outer", merge="same", index_unique=None, fill_value=0)
    if not merged.obs_names.is_unique:
        raise ValueError("Pseudobulk identifiers are not unique across studies")
    obs_type_normalizations = _stringify_mixed_object_columns(merged.obs)
    _annotate_gene_availability(merged, parts)
    merged.uns["pipeline_provenance"] = _merge_provenance(
        "pseudobulk_merge", paths, pipeline, gene_join="outer"
    )
    _ensure_study_doi_categorical(merged)
    _normalize_nullable_strings_for_h5ad(merged)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    # See ``pseudobulk_study``: merged pseudobulk is deliberately uncompressed.
    merged.write_h5ad(output_path, compression=None)
    report = _merge_report("pseudobulk_merge", merged, paths, pipeline)
    report["gene_join_accounting"] = _gene_join_count_accounting(
        parts, merged.var_names, "outer",
    )
    report["obs_type_normalizations"] = obs_type_normalizations
    _write_report(report_path, report)
    return report
