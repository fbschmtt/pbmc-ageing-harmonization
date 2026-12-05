"""On-disk cross-study single-cell concatenation."""
from __future__ import annotations

import tempfile
from collections.abc import Iterable
from contextlib import ExitStack
from pathlib import Path
from types import SimpleNamespace

from .harmonize import _ensure_study_doi_categorical, _normalize_nullable_strings_for_h5ad
from .merge import (
    LOGGER,
    _annotate_gene_availability,
    _gene_join_count_accounting,
    _link_h5ad_for_merge,
    _log_step,
    _merge_provenance,
    _merge_report,
    _normalize_h5ad_csr_index_dtypes,
    _shared_gene_names,
    _start_step,
    _write_report,
    _write_single_cell_merge_metadata,
)


def merge_single_cells(
    input_paths: Iterable[Path], output_path: Path, report_path: Path, pipeline: dict
) -> dict:
    """Inner-join genes and write a raw-count cross-study cell object.

    Expression matrices are concatenated on disk to avoid retaining all source
    matrices alongside the merged matrix in memory.
    """
    import anndata as ad
    import scanpy as sc

    paths = list(input_paths)
    if not paths:
        raise ValueError("No single-cell inputs supplied")
    spec = pipeline["merge"]["single_cell"]
    study_id = "merged_single_cell"
    LOGGER.info(
        "study=%s step=start inputs=%d gene_join=%s",
        study_id, len(paths), spec["gene_join"],
    )
    # Keep only source metadata in memory; expression data remains backed.
    started = _start_step(study_id, "read_input_metadata", inputs=len(paths))
    parts = []
    concat_temp = None
    merged = None
    try:
        parts = [ad.read_h5ad(path, backed="r") for path in paths]
        shared_genes = _shared_gene_names(parts)
        if shared_genes.empty:
            raise ValueError("Studies have no shared genes for single-cell merge")
        if spec["gene_join"] == "inner":
            joined_genes = shared_genes
        else:
            joined_genes = parts[0].var_names
            for part in parts[1:]:
                joined_genes = joined_genes.union(part.var_names, sort=False)
        accounting_started = _start_step(
            study_id, "gene_join_count_accounting", join=spec["gene_join"]
        )
        gene_join_accounting = _gene_join_count_accounting(
            parts, joined_genes, spec["gene_join"],
        )
        _log_step(study_id, "gene_join_count_accounting", accounting_started)
        _log_step(
            study_id, "read_input_metadata", started,
            inputs=len(paths), shared_genes=len(shared_genes),
        )
        output_path.parent.mkdir(parents=True, exist_ok=True)
        # Temporary lean inputs live beside the final artifact. The on-disk
        # concat writes directly to output_path, so the merged matrix is never
        # copied from an intermediate H5AD to the published output.
        concat_temp = tempfile.TemporaryDirectory(
            prefix=".single-cell-concat-", dir=output_path.parent
        )
        concat_inputs = []
        csc_inputs = [
            index for index, part in enumerate(parts)
            if getattr(part.X, "format", None) == "csc"
        ]
        # Close the metadata-only handles before creating lean input copies.
        for part in parts:
            part.file.close()
        for index, source_path in enumerate(paths):
            started = _start_step(study_id, "prepare_concat_input", input=source_path.name)
            lean_path = Path(concat_temp.name) / f"input_{index}.h5ad"
            if index not in csc_inputs:
                _link_h5ad_for_merge(source_path, lean_path)
            else:
                # AnnData's on-disk concat requires a common sparse format.
                # Convert one CSC source at a time and omit unused slots.
                conversion_started = _start_step(
                    study_id, "convert_input_to_csr", input=source_path.name
                )
                part = sc.read_h5ad(source_path)
                part.X = part.X.tocsr()
                lean = ad.AnnData(X=part.X, obs=part.obs.copy(), var=part.var.copy())
                lean.write_h5ad(lean_path)
                del lean, part
                _log_step(
                    study_id, "convert_input_to_csr", conversion_started,
                    input=source_path.name,
                )
            concat_inputs.append(lean_path)
            _log_step(study_id, "prepare_concat_input", started, input=source_path.name)
        started = _start_step(
            study_id, "concat_on_disk", inputs=len(paths), gene_join=spec["gene_join"]
        )
        # concat_on_disk has a one-input fast path that copies its input file.
        # Pass an open group in that case so external links in the lean view
        # are resolved into a self-contained final H5AD.
        with ExitStack() as stack:
            concat_sources = concat_inputs
            if len(concat_inputs) == 1:
                import h5py

                concat_sources = [stack.enter_context(h5py.File(concat_inputs[0], "r"))]
            # concat_on_disk does not expose a compression option. Writing its
            # result directly avoids a full read and compressed rewrite.
            ad.experimental.concat_on_disk(
                concat_sources,
                output_path,
                join=spec["gene_join"],
                merge="same",
                index_unique="::",
                label="source_study",
                # The AnnData default can load roughly 400 MB of sparse data at
                # once. Smaller chunks reduce concat's working set on RAM-limited
                # production machines.
                max_loaded_elems=10_000_000,
            )
        _log_step(study_id, "concat_on_disk", started)
        started = _start_step(study_id, "normalize_csr_index_dtypes", path=output_path)
        _normalize_h5ad_csr_index_dtypes(output_path)
        _log_step(study_id, "normalize_csr_index_dtypes", started)

        # Open the final H5AD backed. Its obs/var tables are loaded for
        # metadata work, while X remains on disk throughout finalization.
        started = _start_step(study_id, "read_merged_metadata", path=output_path)
        merged = ad.read_h5ad(output_path, backed="r")
        n_obs, n_vars = merged.n_obs, merged.n_vars
        if n_vars == 0:
            raise ValueError("Studies have no shared genes for single-cell merge")
        metadata = SimpleNamespace(
            obs=merged.obs,
            var=merged.var,
            uns=dict(merged.uns),
            n_obs=n_obs,
            n_vars=n_vars,
        )
        merged.file.close()
        merged = None
        _log_step(
            study_id, "read_merged_metadata", started,
            cells=n_obs, genes=n_vars,
        )

        # The shipped configuration uses an inner join. Keep provenance if a
        # caller opts into an outer join, where missing features become zeros.
        if spec["gene_join"] == "outer":
            started = _start_step(study_id, "gene_availability")
            _annotate_gene_availability(metadata, parts)
            _log_step(study_id, "gene_availability", started)
        metadata.uns["pipeline_provenance"] = _merge_provenance(
            "single_cell_merge", paths, pipeline, gene_join=spec["gene_join"]
        )
        _ensure_study_doi_categorical(metadata)
        _normalize_nullable_strings_for_h5ad(metadata)

        started = _start_step(study_id, "write_merge_metadata", output=output_path)
        _write_single_cell_merge_metadata(
            output_path, metadata.obs, metadata.var, metadata.uns,
        )
        _log_step(study_id, "write_merge_metadata", started)

        started = _start_step(study_id, "write_merge_report", output=report_path)
        report = _merge_report("single_cell_merge", metadata, paths, pipeline)
        report["gene_join_accounting"] = gene_join_accounting
        report["integration_benchmark"] = {
            "status": "not_run",
            "message": "Run the separate integration benchmark workflow to compute global embeddings and diagnostic CellTypist labels.",
        }
        _write_report(report_path, report)
        _log_step(study_id, "write_merge_report", started)
        return report
    finally:
        if merged is not None:
            merged.file.close()
        for part in parts:
            part.file.close()
        if concat_temp is not None:
            concat_temp.cleanup()
