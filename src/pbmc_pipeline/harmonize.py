from __future__ import annotations

import gc
import json
import logging
import platform
import time
from collections.abc import Mapping
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd

from .config import config_digest
from .embedding import prepare_sparse_pca
from .gene_annotations import (
    ENSEMBL_FEATURE_RE,
    audit_gene_annotation_pairs,
    feature_labels,
    read_ensembl_gene_records,
    read_ensembl_gtf,
)
from .preparation import normalize_metadata_frame, read_prepared_cells
from .source import read_study_counts_as_x
from .validation import validate_counts, validate_output

LOGGER = logging.getLogger(__name__)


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


def _harmony_integrate(
    adata,
    batch_key: str,
    *,
    basis: str,
    adjusted_basis: str,
    random_state: int,
    epsilon_harmony: float = 1e-4,
    max_iter_harmony: int = 20,
) -> dict[str, object]:
    """Run the Harmony2 backend and retain corrected PCs in AnnData.

    Scanpy's compatibility wrapper transposes the legacy harmonypy output.
    Harmony2 returns corrected PCs in the same cells-by-components orientation
    as Scanpy's ``obsm`` representation, so call the backend directly.
    """
    import harmonypy

    original = np.asarray(adata.obsm[basis])
    # Harmony2 2.0.2 leaves scalar sigma unconverted when its inferred number
    # of clusters is one. Passing the equivalent per-cluster vector works for
    # both small and large cell types.
    nclust = max(1, min(round(original.shape[0] / 30.0), 100))
    corrected = np.asarray(
        harmonypy.run_harmony(
            original,
            adata.obs,
            batch_key,
            random_state=random_state,
            sigma=np.full(nclust, 0.1, dtype=np.float64),
            epsilon_harmony=epsilon_harmony,
            max_iter_harmony=max_iter_harmony,
            verbose=True,
        ).Z_corr
    )
    if corrected.shape != original.shape:
        raise ValueError(
            "Harmony returned corrected PCs with shape "
            f"{corrected.shape}, expected {original.shape}; check the harmonypy backend version"
        )
    adata.obsm[adjusted_basis] = corrected
    return {
        "method": "harmony",
        "implementation": "harmonypy",
        "implementation_version": version("harmonypy"),
        "epsilon_harmony": epsilon_harmony,
        "max_iter_harmony": max_iter_harmony,
    }


def harmonize_study(
    root: Path,
    study_id: str,
    study: dict,
    pipeline: dict,
    schema: dict,
    *,
    test: bool = False,
    validate_only: bool = False,
    input_path: Path | None = None,
    prepared_obs_path: Path | None = None,
    output_path: Path | None = None,
    report_path: Path | None = None,
) -> dict:
    total_started = time.perf_counter()
    if input_path is None:
        input_path = (root / pipeline["test_input_root"] / study["test_input"] if test
                      else root / study["input"])
    else:
        input_path = input_path.resolve()
    if not input_path.exists():
        raise FileNotFoundError(f"Input for {study_id} does not exist: {input_path}")

    warnings: list[str] = []
    LOGGER.info("study=%s step=start input=%s validate_only=%s", study_id, input_path, validate_only)
    started = time.perf_counter()
    adata = read_study_counts_as_x(root, input_path, study)
    _log_step(study_id, "read_input", started, cells=adata.n_obs, genes=adata.n_vars)
    if study["counts_source"] == "raw":
        if adata.raw is not None:
            started = time.perf_counter()
            original_obs = adata.obs.copy()
            adata = adata.raw.to_adata()
            adata.obs = original_obs.loc[adata.obs_names].copy()
        else:
            started = time.perf_counter()
        _log_step(study_id, "select_counts", started, source="raw")
    elif study["counts_source"] == "X":
        LOGGER.info("study=%s step=select_counts source=X", study_id)
    elif study["counts_source"].startswith("layer:"):
        layer = study["counts_source"].removeprefix("layer:")
        started = time.perf_counter()
        if layer in adata.layers:
            adata.X = adata.layers[layer].copy()
        _log_step(study_id, "select_counts", started, source=f"layer:{layer}")
    else:
        raise ValueError(f"Unsupported counts_source: {study['counts_source']}")

    # The harmonized artifact is a count matrix, not a source-object archive.
    # H5AD inputs are opened through a temporary count-as-X view, so alternate
    # expression representations are already absent here.
    discarded_layers = list(adata.layers)
    had_raw = adata.raw is not None
    adata.raw = None
    for layer in discarded_layers:
        del adata.layers[layer]
    LOGGER.info(
        "study=%s step=discard_alternate_expression raw=%s layers=%s",
        study_id,
        had_raw,
        ",".join(discarded_layers) if discarded_layers else "none",
    )

    started = time.perf_counter()
    if hasattr(adata.X, "sum_duplicates"):
        adata.X.sum_duplicates()
        adata.X.sort_indices()
    validate_counts(adata)
    _log_step(study_id, "validate_input", started)
    source_input_cells = adata.n_obs
    if prepared_obs_path is None:
        raise ValueError("A prepared per-cell metadata artifact is required")
    started = time.perf_counter()
    prepared = read_prepared_cells(
        prepared_obs_path,
        adata.obs_names,
        schema,
        allow_cell_subset=study["preparation"].get("allow_cell_subset", False),
    )
    if len(prepared) < source_input_cells:
        adata = adata[prepared.index].copy()
        LOGGER.info(
            "study=%s step=filter_input_cells retained=%s excluded=%s",
            study_id,
            adata.n_obs,
            source_input_cells - adata.n_obs,
        )
    adata.obs = prepared
    _ensure_study_doi_categorical(adata, expected_doi=study["publication_doi"])
    _log_step(study_id, "attach_prepared_metadata", started, cells=adata.n_obs, warnings=len(warnings))
    input_cells, input_genes = adata.shape
    started = time.perf_counter()
    feature_spec = study.get("features", {})
    feature_name_metrics = _feature_name_metrics(adata, feature_spec)
    gene_annotation_audit = _gene_annotation_audit(root, adata.var, feature_spec, study)
    adata, aggregated_features = _repair_features(adata, feature_spec)
    _log_step(
        study_id, "repair_features", started, aggregated_duplicate_features=aggregated_features,
        cells=adata.n_obs, genes=adata.n_vars,
        feature_symbols=feature_name_metrics["n_feature_symbols"],
        feature_ids=feature_name_metrics["n_feature_ids"],
    )
    started = time.perf_counter()
    _add_raw_qc_metrics(adata)
    _log_step(study_id, "raw_qc_metrics", started)
    annotation = study["annotation"]
    suffix = ".test" if test else ""
    if output_path is None:
        output_path = root / pipeline["output_dir"] / f"{study_id}{suffix}.h5ad"
    output_written_with_counts = annotation["method"] == "celltypist" and not validate_only
    if output_written_with_counts:
        # Persist the final counts matrix first. CellTypist can then normalize
        # the in-memory matrix without a second full-size raw-count backup.
        validate_counts(adata)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        adata.uns["pipeline_provenance"] = {
            "artifact_kind": "harmonized",
            "study": study_id,
            "configuration_sha256": config_digest(study, pipeline, schema),
            "input": str(input_path),
            "pipeline_version": "0.1.0",
        }
        if "trained_model" in annotation:
            adata.uns["pipeline_provenance"]["annotation_reference"] = dict(study["provenance"])
        _normalize_nullable_strings_for_h5ad(adata)
        started = time.perf_counter()
        adata.write_h5ad(
            output_path,
            compression=pipeline["processing"]["output_compression"],
        )
        _log_step(study_id, "write_counts_h5ad", started, path=output_path)

    if annotation["method"] == "celltypist" and not validate_only:
        _annotate_celltypist(
            adata, annotation, pipeline, root, study_id
        )
        # The output file already contains the raw counts. Release the
        # normalized expression matrix before writing updated metadata to it.
        adata.X = None
        gc.collect()
    elif annotation["method"] == "celltypist":
        LOGGER.info("study=%s step=annotate_celltypist status=skipped_validate_only", study_id)
        if "trained_model" in annotation:
            adata.obs["harmonized_celltype"] = "not_run"
        else:
            reference = pipeline["annotation_references"][annotation.get("reference", "blood")]
            for level in annotation["levels"]:
                adata.obs[f"aifi_{level}_majority"] = "not_run"
                if level == reference["canonical_prediction"]:
                    adata.obs["harmonized_celltype"] = "not_run"
    else:
        raise ValueError(f"Unknown annotation method: {annotation['method']}")

    started = time.perf_counter()
    if not output_written_with_counts:
        validate_counts(adata)
    summary = validate_output(adata, schema)
    _log_step(study_id, "validate_output", started, cells=adata.n_obs, genes=adata.n_vars)
    report = {
        "study": study_id,
        "tissue": study.get("tissue", "not_provided"),
        "status": "validated" if validate_only else "complete",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "input": str(input_path),
        "source_input_cells": int(source_input_cells),
        "input_cells": int(input_cells), "input_genes": int(input_genes),
        "excluded_input_cells": int(source_input_cells - input_cells),
        "aggregated_duplicate_features": aggregated_features,
        "feature_name_metrics": feature_name_metrics,
        "gene_annotation_audit": gene_annotation_audit,
        **summary,
        "warnings": warnings,
        "provenance": study.get("provenance", {}),
        "configuration_sha256": config_digest(study, pipeline, schema),
        "versions": {
            "python": platform.python_version(),
            "anndata": version("anndata"),
            "scanpy": version("scanpy"),
        },
    }
    if report_path is None:
        report_path = root / pipeline["report_dir"] / f"{study_id}{suffix}.json"
    started = time.perf_counter()
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(report, indent=2) + "\n")
    _log_step(study_id, "write_run_report", started, path=report_path)
    if not validate_only:
        started = time.perf_counter()
        output_path.parent.mkdir(parents=True, exist_ok=True)
        _normalize_nullable_strings_for_h5ad(adata)
        if output_written_with_counts:
            _write_h5ad_metadata(output_path, adata)
            _log_step(study_id, "update_h5ad_metadata", started, path=output_path)
        else:
            adata.uns["pipeline_provenance"] = {
                "artifact_kind": "harmonized",
                "study": study_id,
                "configuration_sha256": report["configuration_sha256"],
                "input": str(input_path),
                "pipeline_version": "0.1.0",
            }
            adata.write_h5ad(
                output_path,
                compression=pipeline["processing"]["output_compression"],
            )
            _log_step(study_id, "write_h5ad", started, path=output_path)
    _log_step(study_id, "complete", total_started, status=report["status"])
    return report


def _add_raw_qc_metrics(adata) -> None:
    """Add per-cell QC metrics from the retained raw count matrix."""
    counts = adata.X
    adata.obs["total_counts"] = np.asarray(counts.sum(axis=1)).ravel()
    if hasattr(counts, "tocsr"):
        adata.obs["n_genes_by_counts"] = np.diff(counts.tocsr().indptr)
    else:
        adata.obs["n_genes_by_counts"] = np.count_nonzero(counts, axis=1)
    mitochondrial = adata.var_names.str.upper().str.startswith("MT-")
    mitochondrial_counts = np.asarray(counts[:, mitochondrial].sum(axis=1)).ravel()
    adata.obs["percent_mito"] = np.divide(
        mitochondrial_counts * 100,
        adata.obs["total_counts"].to_numpy(),
        out=np.zeros(adata.n_obs, dtype=float),
        where=adata.obs["total_counts"].to_numpy() != 0,
    )


def _normalize_nullable_strings_for_h5ad(adata) -> None:
    """Use broadly compatible object strings instead of Pandas nullable strings."""
    for frame in (adata.obs, adata.var):
        if isinstance(frame.index.dtype, pd.StringDtype):
            index = frame.index.astype(object).where(~frame.index.isna(), None)
            frame.index = pd.Index(index, name=frame.index.name, dtype=object)
        for column in frame.columns:
            series = frame[column]
            if isinstance(series.dtype, pd.StringDtype):
                frame[column] = series.astype(object).where(series.notna(), None)


def _write_h5ad_metadata(path: Path, adata) -> None:
    """Replace metadata and embeddings in an H5AD while preserving its X on disk."""
    import anndata as ad
    import h5py

    elements = ("obs", "var", "uns", "obsm", "obsp", "varm", "varp")
    with h5py.File(path, "r+") as handle:
        for key in elements:
            if key in handle:
                del handle[key]
            value = getattr(adata, key)
            if key == "uns":
                value = _plain_h5ad_mappings(value)
            elif key in {"obsm", "obsp", "varm", "varp"}:
                value = dict(value.items())
            ad.io.write_elem(handle, key, value)


def _plain_h5ad_mappings(value):
    """Convert OrderedDict mappings to plain dictionaries for AnnData's writer."""
    if isinstance(value, Mapping):
        return {key: _plain_h5ad_mappings(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_plain_h5ad_mappings(item) for item in value]
    if isinstance(value, tuple):
        return tuple(_plain_h5ad_mappings(item) for item in value)
    return value


def _ensure_study_doi_categorical(adata, *, expected_doi: str | None = None) -> None:
    """Require the per-cell DOI column and store it as a categorical."""
    if "study_doi" not in adata.obs:
        raise ValueError("study_doi is required in output observation metadata")
    values = adata.obs["study_doi"].astype("string")
    if values.isna().any() or values.str.strip().eq("").any():
        raise ValueError("study_doi contains missing or empty values")
    observed = sorted(values.unique().tolist())
    if expected_doi is not None and observed != [expected_doi]:
        raise ValueError(
            f"study_doi differs from the configured publication DOI: {observed!r}"
        )
    adata.obs["study_doi"] = pd.Categorical(values, categories=observed)


def _normalize_missing_metadata(adata, schema: dict) -> None:
    """Apply the output contract's missing-value representation before validation."""
    adata.obs = normalize_metadata_frame(adata.obs, schema)


def _feature_name_metrics(adata, spec: dict) -> dict[str, int | str]:
    """Summarize symbol-like and identifier-like labels supplied by the source."""
    names = feature_labels(adata.var, spec)
    nonempty = names.notna() & names.str.strip().ne("")
    feature_ids = names.str.match(ENSEMBL_FEATURE_RE, na=False)
    duplicated = names[nonempty].duplicated(keep=False)
    duplicate_names = names[nonempty][duplicated].nunique()
    return {
        "source_column": spec.get("source_column", "var_names"),
        "n_features": len(names),
        "n_feature_symbols": int((nonempty & ~feature_ids).sum()),
        "n_feature_ids": int((nonempty & feature_ids).sum()),
        "n_missing_feature_names": int((~nonempty).sum()),
        "n_duplicate_feature_entries": int(duplicated.sum()),
        "n_duplicate_feature_names": int(duplicate_names),
    }


def _gene_annotation_audit(
    root: Path, var: pd.DataFrame, spec: dict, study: dict,
) -> dict[str, object]:
    """Summarize source symbols that differ from the configured Ensembl reference."""
    sources_path = root / "config/input_sources.json"
    if not sources_path.is_file():
        return {"status": "reference_registry_missing", "pairs": []}
    artifacts = json.loads(sources_path.read_text()).get("artifacts", [])
    artifact = next((item for item in artifacts
                     if item.get("id") == "ensembl_human_grch38_gtf"), None)
    if artifact is None:
        return {"status": "reference_not_configured", "pairs": []}
    configured_reference = study.get("input_files", {}).get("feature_annotation", {}).get("path")
    reference_path = root / (configured_reference or artifact["path"])
    reference_details = {
        "name": "Ensembl 116 GRCh38",
        "path": artifact["path"],
        "source_page": artifact.get("source_page"),
    }
    if not audit_gene_annotation_pairs(var, spec, {}):
        return {"status": "no_comparable_source_pairs", "reference": reference_details, "pairs": []}
    if not reference_path.is_file():
        return {"status": "reference_file_missing", "reference": reference_details, "pairs": []}
    reference = read_ensembl_gtf(reference_path)
    reference_ids = set(read_ensembl_gene_records(reference_path))
    if configured_reference:
        id_column = "gene_id" if "gene_id" in var else None
        gene_ids = (var[id_column].astype("string") if id_column
                    else pd.Series(var.index.astype(str), index=var.index, dtype="string"))
        unique_ids = gene_ids.dropna().drop_duplicates()
        mapped = unique_ids.map(lambda value: reference.get(str(value).rsplit(".", 1)[0]))
        unmapped = unique_ids[mapped.isna()]
        present = unmapped.map(lambda value: str(value).rsplit(".", 1)[0] in reference_ids)
        unnamed = unmapped[present]
        absent = unmapped[~present]
        return {
            "status": "reference_mapping",
            "reference": reference_details,
            "mapping": {
                "id_source": id_column or "var_names",
                "unique_gene_ids": len(unique_ids),
                "mapped_gene_ids": int(mapped.notna().sum()),
                "unmapped_gene_ids": int(unmapped.nunique()),
                "unmapped_examples": unmapped.head(10).tolist(),
                "unnamed_reference_ids": len(unnamed),
                "absent_reference_ids": len(absent),
                "unnamed_reference_examples": unnamed.head(10).tolist(),
                "absent_reference_examples": absent.head(10).tolist(),
            },
            "pairs": [],
        }
    pairs = audit_gene_annotation_pairs(var, spec, reference, reference_ids=reference_ids)
    return {
        "status": "complete" if pairs else "no_comparable_source_pairs",
        "reference": reference_details,
        "pairs": pairs,
    }


def _repair_features(adata, spec: dict):
    import pandas as pd
    from scipy import sparse

    names = feature_labels(adata.var, spec)
    missing = names.isna() | names.str.strip().eq("")
    if missing.any():
        # Preserve unresolved features under their source identifiers rather
        # than turning missing symbols into a shared artificial gene label.
        identifiers = pd.Series(adata.var_names.astype(str), index=names.index, dtype="string")
        names = names.copy()
        names.loc[missing] = identifiers.loc[missing]
        unresolved = names.loc[missing].isna() | names.loc[missing].str.strip().isin(
            {"", "<NA>", "nan", "None"}
        )
        if unresolved.any():
            raise ValueError("Missing feature names cannot be resolved to source identifiers")
    names = names.astype(str)
    duplicated = names.duplicated(keep=False).to_numpy()
    duplicate_count = int(duplicated.sum())
    policy = spec.get("duplicate_policy", "error")
    if duplicate_count and policy == "sum":
        codes, unique_names = pd.factorize(names, sort=False)
        membership = sparse.csr_matrix(
            (np.ones(adata.n_vars, dtype=np.int8), (np.arange(adata.n_vars), codes)),
            shape=(adata.n_vars, len(unique_names)),
        )
        counts = (adata.X @ membership if sparse.issparse(adata.X)
                  else sparse.csr_matrix(adata.X) @ membership)
        representatives = ~names.duplicated(keep="first")
        adata = adata[:, representatives].copy()
        adata.X = counts
        names = pd.Series(unique_names, index=adata.var_names)
    elif duplicate_count:
        raise ValueError(f"Found {duplicate_count} ambiguous feature names")
    adata.var_names = names.to_numpy()
    # Feature names now differ from the source gene-ID index; retaining its
    # ``gene_id`` name conflicts with the preserved ``var["gene_id"]`` column
    # when AnnData serializes the object.
    adata.var_names.name = None
    return adata, duplicate_count


def _annotate_celltypist(
    adata,
    annotation: dict,
    pipeline: dict,
    root: Path,
    study_id: str,
    *,
    embedding_batch_key: str | None = None,
    embedding_genes: pd.Index | None = None,
    harmony_basis: str = "X_pca_harmony",
    label_prefix: str = "",
    compute_umap: bool = True,
) -> dict[str, object]:
    import scanpy as sc

    def analyze_normalized_data() -> dict[str, object]:
        started = time.perf_counter()
        sc.pp.normalize_total(adata, target_sum=pipeline["processing"]["target_sum"])
        sc.pp.log1p(adata)
        _log_step(study_id, "normalize_log1p", started)
        embedding = _compute_embedding(
            adata,
            pipeline,
            study_id,
            batch_key=embedding_batch_key,
            embedding_genes=embedding_genes,
            harmony_basis=harmony_basis,
            compute_umap=compute_umap,
        )
        _predict_celltypist(adata, annotation, pipeline, root, study_id, label_prefix=label_prefix)
        return embedding

    embedding = analyze_normalized_data()
    return embedding


def _predict_celltypist(
    adata,
    annotation: dict,
    pipeline: dict,
    root: Path,
    study_id: str,
    *,
    label_suffix: str = "",
    label_prefix: str = "",
) -> None:
    """Run CellTypist majority voting using the graph currently on ``adata``."""
    import celltypist

    if "trained_model" in annotation:
        model_path = Path(annotation["trained_model"])
        prediction = celltypist.annotate(
            adata, model=celltypist.models.Model.load(str(model_path)), majority_voting=True
        )
        labels = prediction.predicted_labels["majority_voting"]
        if not labels.index.equals(adata.obs_names):
            raise ValueError("CellTypist reference prediction index differs from input cells")
        output_column = annotation.get("output_column", "harmonized_celltype")
        adata.obs[output_column] = labels
        return

    for level in annotation["levels"]:
        LOGGER.info(
            "study=%s step=annotate_celltypist start level=%s cells=%d",
            study_id, level, adata.n_obs,
        )
        started = time.perf_counter()
        reference_name = annotation.get("reference", "blood")
        reference = pipeline["annotation_references"][reference_name]
        if reference["kind"] != "pretrained":
            raise ValueError(f"Reference {reference_name!r} requires a trained model artifact")
        model_path = root / pipeline["models"][reference["model_keys"][level]]
        prediction = celltypist.annotate(
            adata, model=celltypist.models.Model.load(str(model_path)), majority_voting=True
        )
        labels = prediction.predicted_labels["majority_voting"]
        if not labels.index.equals(adata.obs_names):
            raise ValueError(f"CellTypist {level} prediction index differs from input cells")
        reference_prefix = reference["label_prefix"]
        prediction_column = f"{label_prefix}{reference_prefix}_{level}{label_suffix}_majority"
        adata.obs[prediction_column] = labels
        if level == reference["canonical_prediction"]:
            adata.obs["harmonized_celltype"] = labels
        _log_step(
            study_id, "annotate_celltypist", started, level=level,
            model=model_path.name, graph=adata.uns["neighbors"]["params"].get("use_rep"),
        )


def _compute_embedding(
    adata,
    pipeline: dict,
    study_id: str,
    *,
    batch_key: str | None = None,
    embedding_genes: pd.Index | None = None,
    harmony_basis: str = "X_pca_harmony",
    compute_umap: bool = True,
) -> dict[str, object]:
    """Compute an embedding, optionally correcting its PCs with Harmony.

    When ``embedding_genes`` is supplied, feature selection is deliberately
    confined to that intersection before HVG calculation. Only the selected
    HVGs are copied for scaling/PCA, keeping the full matrix out of the
    embedding path.
    """
    import scanpy as sc

    if embedding_genes is None or adata.var_names.equals(embedding_genes):
        embedding_input = adata
    else:
        missing = embedding_genes.difference(adata.var_names)
        if not missing.empty:
            raise ValueError(f"{study_id}: embedding genes absent from expression matrix")
        embedding_input = adata[:, embedding_genes].copy()
    if batch_key is not None and batch_key not in embedding_input.obs:
        raise ValueError(f"{study_id}: Harmony batch key {batch_key!r} is absent")
    embedding_input_genes = int(embedding_input.n_vars)

    embedding, selected, _, n_comps = prepare_sparse_pca(embedding_input, pipeline, study_id)
    started = time.perf_counter()
    # Keep the conventional mean-dispersion diagnostics with the harmonized
    # study so its QC report can show the same ranking used for the PCA.
    hvg_columns = [
        column for column in (
            "means", "dispersions", "dispersions_norm", "highly_variable_nbatches",
        )
        if column in embedding_input.var
    ]
    for column in hvg_columns:
        adata.var[column] = embedding_input.var[column].reindex(adata.var_names)
    selected_by_gene = pd.Series(selected, index=embedding_input.var_names).reindex(
        adata.var_names, fill_value=False
    )
    adata.var["highly_variable"] = selected_by_gene.astype(bool)
    _log_step(study_id, "select_hvg_metadata", started, input_features=embedding_input.n_vars)
    if embedding is not adata and embedding_input is not adata:
        del embedding_input
    neighbor_rep = "X_pca"
    integration_details: dict[str, object] | None = None
    if batch_key is not None:
        started = time.perf_counter()
        integration_details = _harmony_integrate(
            embedding,
            batch_key,
            basis="X_pca",
            adjusted_basis=harmony_basis,
            random_state=pipeline["processing"]["random_seed"],
            **pipeline["processing"].get("harmony", {}),
        )
        neighbor_rep = harmony_basis
        _log_step(study_id, "harmony_integrate", started, batch_key=batch_key, basis=harmony_basis)
    neighbors = pipeline["processing"]["neighbors"]
    started = time.perf_counter()
    neighbor_args = dict(neighbors)
    effective_n_pcs = min(neighbor_args["n_pcs"], embedding.obsm[neighbor_rep].shape[1])
    neighbor_args["n_pcs"] = effective_n_pcs
    sc.pp.neighbors(
        embedding,
        **neighbor_args,
        use_rep=neighbor_rep,
        random_state=pipeline["processing"]["random_seed"],
    )
    _log_step(
        study_id,
        "neighbors",
        started,
        n_neighbors=neighbors["n_neighbors"], n_pcs=effective_n_pcs,
        use_rep=neighbor_rep,
    )
    if compute_umap:
        started = time.perf_counter()
        sc.tl.umap(embedding, random_state=pipeline["processing"]["random_seed"])
        _log_step(study_id, "umap", started)
    for key in ("uns", "obsm", "obsp"):
        setattr(adata, key, getattr(embedding, key))
    return {
        "basis": "X_umap",
        "input_genes": embedding_input_genes,
        "hvg_genes": int(embedding.n_vars),
        "n_pcs": int(n_comps),
        "neighbors_n_pcs": effective_n_pcs,
        "neighbors_use_rep": neighbor_rep,
        "integration": None if batch_key is None else {
            **integration_details, "batch_key": batch_key, "adjusted_basis": harmony_basis,
        },
    }


def _clear_neighbor_graph(adata) -> None:
    """Release graph matrices once their CellTypist or UMAP consumer is done."""
    for key in ("distances", "connectivities"):
        if key in adata.obsp:
            del adata.obsp[key]
    adata.uns.pop("neighbors", None)


def _compute_neighbors_and_umap(
    adata, pipeline: dict, study_id: str, *, use_rep: str, compute_umap: bool = True
) -> None:
    """Install a graph and optional UMAP derived from an existing representation."""
    import scanpy as sc

    neighbors = dict(pipeline["processing"]["neighbors"])
    effective_n_pcs = min(neighbors["n_pcs"], adata.obsm[use_rep].shape[1])
    neighbors["n_pcs"] = effective_n_pcs
    started = time.perf_counter()
    sc.pp.neighbors(
        adata,
        **neighbors,
        use_rep=use_rep,
        random_state=pipeline["processing"]["random_seed"],
    )
    _log_step(
        study_id,
        "neighbors",
        started,
        n_neighbors=neighbors["n_neighbors"],
        n_pcs=effective_n_pcs,
        use_rep=use_rep,
    )
    if compute_umap:
        started = time.perf_counter()
        sc.tl.umap(adata, random_state=pipeline["processing"]["random_seed"])
        _log_step(study_id, "umap", started, use_rep=use_rep)
