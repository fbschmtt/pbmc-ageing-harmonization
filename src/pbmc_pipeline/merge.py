"""Cross-study pseudobulk and optional single-cell merge operations."""
from __future__ import annotations

import json
import logging
import numbers
import platform
import time
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

from .config import config_digest

LOGGER = logging.getLogger(__name__)


def _start_step(study_id: str, step: str, **details: object) -> float:
    """Log the start of a potentially long stage and return its timer."""
    context = " ".join(f"{key}={value}" for key, value in details.items())
    LOGGER.info("study=%s step=%s start%s", study_id, step, f" {context}" if context else "")
    return time.perf_counter()


def _log_step(study_id: str, step: str, started: float, **details: object) -> None:
    """Log a completed processing step with elapsed time and compact context."""
    context = " ".join(f"{key}={value}" for key, value in details.items())
    LOGGER.info(
        "study=%s step=%s duration_seconds=%.2f%s",
        study_id,
        step,
        time.perf_counter() - started,
        f" {context}" if context else "",
    )


def _write_report(path: Path, report: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(report, indent=2) + "\n")


def _matrix_nnz_by_row(matrix) -> np.ndarray:
    if sparse.issparse(matrix):
        return np.diff(matrix.tocsr().indptr)
    return np.count_nonzero(matrix, axis=1)


def _match_csr_index_dtypes(matrix):
    """Make in-memory CSR indices compatible with Scanpy's Numba operations."""
    if not sparse.isspmatrix_csr(matrix) or matrix.indices.dtype == matrix.indptr.dtype:
        return matrix
    if int(matrix.indptr[-1]) <= np.iinfo(matrix.indices.dtype).max:
        matrix.indptr = matrix.indptr.astype(matrix.indices.dtype, copy=False)
    else:
        matrix.indices = matrix.indices.astype(matrix.indptr.dtype, copy=False)
    return matrix


def _normalize_h5ad_csr_index_dtypes(path: Path) -> None:
    """Use one safe integer width for an on-disk CSR matrix's indices.

    On-disk concatenation can produce 32-bit ``indices`` with 64-bit
    ``indptr``. Scanpy's sparse operations expect matching widths. Keep 32-bit
    indices when the matrix dimensions and nonzero count fit; otherwise use
    64-bit. The conversion is chunked, so the count matrix stays on disk.
    """
    import h5py

    with h5py.File(path, "r+") as handle:
        if "X" not in handle or not isinstance(handle["X"], h5py.Group):
            return
        matrix = handle["X"]
        if "indices" not in matrix or "indptr" not in matrix:
            return
        indices = matrix["indices"]
        indptr = matrix["indptr"]
        if indices.dtype == indptr.dtype:
            return

        shape = tuple(int(value) for value in matrix.attrs["shape"])
        nnz = int(indptr[-1])
        use_int32 = (
            nnz <= np.iinfo(np.int32).max
            and max(shape, default=0) <= np.iinfo(np.int32).max
        )
        target_dtype = np.dtype(np.int32 if use_int32 else np.int64)
        if indices.dtype == target_dtype:
            name = "indptr"
        elif indptr.dtype == target_dtype:
            name = "indices"
        else:
            # For uncommon input widths, preserve the larger existing width.
            target_dtype = np.result_type(indices.dtype, indptr.dtype)
            name = "indices" if indices.dtype != target_dtype else "indptr"

        source = matrix[name]
        temporary_name = f"_{name}_dtype_update"
        options = {
            "shape": source.shape,
            "dtype": target_dtype,
            "chunks": source.chunks,
            "compression": source.compression,
            "compression_opts": source.compression_opts,
            "shuffle": source.shuffle,
            "fletcher32": source.fletcher32,
            "fillvalue": source.fillvalue,
        }
        if source.scaleoffset is not None:
            options["scaleoffset"] = source.scaleoffset
        updated = matrix.create_dataset(temporary_name, **options)
        for key, value in source.attrs.items():
            updated.attrs[key] = value
        chunk_size = 1_000_000
        for start in range(0, source.shape[0], chunk_size):
            stop = min(start + chunk_size, source.shape[0])
            updated[start:stop] = source[start:stop].astype(target_dtype, copy=False)
        del matrix[name]
        matrix.move(temporary_name, name)


def _write_single_cell_merge_metadata(path: Path, obs, var, uns: dict) -> None:
    """Replace H5AD metadata slots while preserving the on-disk count matrix."""
    import anndata as ad
    import h5py

    with h5py.File(path, "r+") as handle:
        for key, value in (("obs", obs), ("var", var), ("uns", uns)):
            if key in handle:
                del handle[key]
            ad.io.write_elem(handle, key, value)


def pseudobulk_study(*args, **kwargs):
    """Compatibility wrapper for :mod:`pbmc_pipeline.pseudobulk`."""
    from .pseudobulk import pseudobulk_study as implementation

    return implementation(*args, **kwargs)


def merge_pseudobulks(*args, **kwargs):
    """Compatibility wrapper for :mod:`pbmc_pipeline.pseudobulk`."""
    from .pseudobulk import merge_pseudobulks as implementation

    return implementation(*args, **kwargs)


def _shared_gene_names(parts: list) -> pd.Index:
    """Return common genes in the first study's order without materializing matrices."""
    shared = parts[0].var_names
    for part in parts[1:]:
        shared = shared.intersection(part.var_names, sort=False)
    return shared


def _gene_join_count_accounting(parts: list, joined_genes: pd.Index, gene_join: str) -> dict:
    """Count raw UMIs retained or excluded by the merge's gene-name join."""
    study_rows = []
    total_counts = 0
    retained_counts = 0
    for part in parts:
        gene_names = pd.Index(part.var_names.astype(str))
        retained_mask = gene_names.isin(joined_genes)
        gene_counts = np.zeros(part.n_vars, dtype=np.int64)
        for start in range(0, part.n_obs, 2048):
            block = part.X[start:min(start + 2048, part.n_obs)]
            if hasattr(block, "to_memory"):
                block = block.to_memory()
            block_totals = (
                np.asarray(block.sum(axis=0)).ravel()
                if sparse.issparse(block)
                else np.asarray(block).sum(axis=0, dtype=np.int64)
            )
            gene_counts += block_totals.astype(np.int64, copy=False)

        study_total = int(gene_counts.sum(dtype=np.int64))
        study_retained = int(gene_counts[retained_mask].sum(dtype=np.int64))
        discarded_mask = ~retained_mask
        study_discarded = study_total - study_retained
        top_discarded_gene = None
        top_discarded_gene_counts = 0
        if study_discarded:
            discarded_positions = np.flatnonzero(discarded_mask)
            top_position = discarded_positions[np.argmax(gene_counts[discarded_mask])]
            top_discarded_gene = str(gene_names[top_position])
            top_discarded_gene_counts = int(gene_counts[top_position])
        study_rows.append({
            "study": str(part.obs["study"].iloc[0]),
            "input_gene_symbols": int(part.n_vars),
            "retained_gene_symbols": int(retained_mask.sum()),
            "discarded_gene_symbols": int(discarded_mask.sum()),
            "input_counts": study_total,
            "retained_counts": study_retained,
            "discarded_counts": study_discarded,
            "discarded_fraction": study_discarded / study_total if study_total else 0.0,
            "top_discarded_gene": top_discarded_gene,
            "top_discarded_gene_counts": top_discarded_gene_counts,
            "top_gene_fraction_of_discarded_counts": (
                top_discarded_gene_counts / study_discarded if study_discarded else 0.0
            ),
        })
        total_counts += study_total
        retained_counts += study_retained
    discarded_counts = total_counts - retained_counts
    return {
        "gene_join": gene_join,
        "joined_gene_symbols": len(joined_genes),
        "input_counts": total_counts,
        "retained_counts": retained_counts,
        "discarded_counts": discarded_counts,
        "discarded_fraction": discarded_counts / total_counts if total_counts else 0.0,
        "studies": sorted(study_rows, key=lambda row: row["study"]),
    }


def _link_h5ad_for_merge(source: Path, destination: Path) -> None:
    """Create a lightweight H5AD exposing only slots used by merge.

    Single-cell merging uses X, obs, and var. Source embeddings, graphs, and
    unstructured analysis results are discarded and recomputed on the merged
    object. HDF5 external links expose the required source slots without
    copying the large count matrix or making concat_on_disk process embeddings.
    """
    import h5py

    with h5py.File(source, "r") as input_file, h5py.File(destination, "w") as output_file:
        for key, value in input_file.attrs.items():
            output_file.attrs[key] = value
        for key in ("X", "obs", "var"):
            output_file[key] = h5py.ExternalLink(str(source.resolve()), f"/{key}")
        for key in ("layers", "obsm", "obsp", "uns", "varm", "varp"):
            group = output_file.create_group(key)
            group.attrs["encoding-type"] = "dict"
            group.attrs["encoding-version"] = "0.1.0"


def merge_single_cells(*args, **kwargs):
    """Compatibility wrapper for :mod:`pbmc_pipeline.single_cell_merge`."""
    from .single_cell_merge import merge_single_cells as implementation

    return implementation(*args, **kwargs)


def _distribution(values: pd.Series) -> dict[str, float]:
    return {key: float(values.quantile(q)) for key, q in {"min": 0, "p50": .5, "p95": .95, "max": 1}.items()}


def _stringify_mixed_object_columns(obs: pd.DataFrame) -> list[dict[str, object]]:
    """Stringify mixed-type object columns while preserving nulls and reporting repairs."""
    normalizations: list[dict[str, object]] = []
    for column in obs.columns:
        series = obs[column]
        if not pd.api.types.is_object_dtype(series.dtype):
            continue
        present = series[series.notna()]
        kinds = {_metadata_value_kind(value) for value in present}
        if len(kinds) <= 1:
            continue

        obs[column] = series.map(
            lambda value: None if pd.isna(value) else str(value)
        ).astype(object)
        source_types = sorted(kinds)
        LOGGER.warning(
            "pseudobulk merge found mixed value types in obs column %s (%s); "
            "stringified values while preserving missing values",
            column,
            ", ".join(source_types),
        )
        normalizations.append({
            "column": str(column),
            "source_types": source_types,
            "converted_to": "string",
        })
    return normalizations


def _metadata_value_kind(value: object) -> str:
    if isinstance(value, (str, np.str_)):
        return "string"
    if isinstance(value, (bool, np.bool_)):
        return "boolean"
    if isinstance(value, numbers.Number):
        return "number"
    value_type = type(value)
    return f"{value_type.__module__}.{value_type.__qualname__}"


def _legacy_bulk_metadata(
    obs: pd.DataFrame,
    codes: np.ndarray,
    n_groups: int,
    columns: list[str],
) -> pd.DataFrame:
    """Aggregate only explicitly approved sample-level metadata columns."""
    values_by_column: dict[str, list[object]] = {}
    group_codes = pd.Series(codes, index=obs.index, name="group_code")
    for column in columns:
        def summarize(values: pd.Series) -> object:
            present = values[values.notna()]
            if present.empty:
                return np.nan
            if len(present) == len(values) and present.nunique(dropna=True) == 1:
                return present.iloc[0]
            return "Heterogeneous During Bulk"

        grouped = obs[column].groupby(group_codes, sort=False, dropna=False)
        summarized = grouped.agg(summarize).reindex(range(n_groups))
        aggregated = summarized.tolist()
        if "Heterogeneous During Bulk" in aggregated:
            values_by_column[column] = [
                value if isinstance(value, str) else str(value) for value in aggregated
            ]
        else:
            values_by_column[column] = aggregated
    return pd.DataFrame(values_by_column)


def _annotate_gene_availability(merged, parts: list) -> None:
    """Expose which outer-join zeros are synthetic for every source study."""
    study_to_parts: dict[str, list] = {}
    for part in parts:
        if "study" not in part.obs or part.obs.empty:
            raise ValueError("Pseudobulk inputs must contain a study label")
        studies = part.obs["study"].astype(str).unique()
        if len(studies) != 1:
            raise ValueError("Each pseudobulk input must contain exactly one study")
        study_to_parts.setdefault(studies[0], []).append(part)
    if not study_to_parts:
        raise ValueError("No pseudobulk inputs supplied for gene-availability annotation")

    availability: dict[str, np.ndarray] = {}
    for study_id, study_parts in sorted(study_to_parts.items()):
        gene_universe = set(study_parts[0].var_names)
        if any(set(part.var_names) != gene_universe for part in study_parts[1:]):
            raise ValueError(
                f"Pseudobulk shards have incompatible gene universes for study {study_id}"
            )
        part = study_parts[0]
        available = merged.var_names.isin(part.var_names)
        merged.var[f"available_in_{study_id}"] = available
        availability[study_id] = available
    availability_frame = pd.DataFrame(availability, index=merged.var_names)
    merged.var["n_studies_with_gene"] = availability_frame.sum(axis=1).astype(int)
    merged.var["studies_with_gene"] = availability_frame.apply(
        lambda row: ",".join(row.index[row.to_numpy()]), axis=1
    )
    merged.var["synthetic_zero_filled_studies"] = availability_frame.apply(
        lambda row: ",".join(row.index[~row.to_numpy()]), axis=1
    )
    merged.var["has_synthetic_zeros"] = (
        merged.var["n_studies_with_gene"] < len(study_to_parts)
    )


def _merge_provenance(kind: str, paths: list[Path], pipeline: dict, *, gene_join: str) -> dict:
    return {
        "artifact_kind": kind,
        "configuration_sha256": config_digest(pipeline),
        "inputs": [str(path) for path in paths],
        "gene_join": gene_join,
        "pipeline_version": "0.1.0",
    }


def _merge_report(kind: str, adata, paths: list[Path], pipeline: dict) -> dict:
    per_study = adata.obs.groupby("study", observed=True).size().sort_index()
    cell_type_column = "harmonized_celltype"
    if cell_type_column not in adata.obs:
        raise ValueError("Pseudobulk merge is missing its configured cell-type label")
    if "n_cells" in adata.obs:
        celltype = (adata.obs.groupby(["study", cell_type_column], observed=True)["n_cells"]
                    .sum().rename("n_cells").reset_index())
    else:
        celltype = (adata.obs.groupby(["study", cell_type_column], observed=True).size()
                    .rename("n_cells").reset_index())
    return {
        "kind": kind, "status": "complete", "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "inputs": [str(path) for path in paths], "n_observations": int(adata.n_obs),
        "n_genes": int(adata.n_vars), "observations_by_study": per_study.astype(int).to_dict(),
        "samples_by_study": adata.obs.groupby("study", observed=True)["sample"].nunique().astype(int).to_dict(),
        "subjects_by_study": adata.obs.groupby("study", observed=True)["subject"].nunique().astype(int).to_dict(),
        "cell_type_column": cell_type_column,
        "cells_by_study_and_cell_type": celltype.to_dict(orient="records"),
        "genes_with_synthetic_zeros": int(adata.var.get("has_synthetic_zeros", pd.Series(False)).sum()),
        "configuration_sha256": config_digest(pipeline),
        "versions": {"python": platform.python_version(), "anndata": version("anndata"), "scanpy": version("scanpy")},
    }
