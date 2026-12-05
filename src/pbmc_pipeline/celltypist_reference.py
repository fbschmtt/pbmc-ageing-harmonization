"""Train a CellTypist reference from source-balanced study inputs."""
from __future__ import annotations

import argparse
import hashlib
import json
import tempfile
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc

from .config import validate_annotation_references
from .harmonize import _repair_features
from .validation import validate_counts


def balanced_indices(lengths: list[int], max_cells: int, seed: int) -> list[np.ndarray]:
    """Select an equal number from each source without replacement."""
    if not lengths or min(lengths) < 1 or max_cells < len(lengths):
        raise ValueError("Non-empty sources and at least one cell per source are required")
    per_source = min(min(lengths), max_cells // len(lengths))
    rng = np.random.default_rng(seed)
    return [np.sort(rng.choice(n, per_source, replace=False)) for n in lengths]


def train_reference(paths: list[Path], model_path: Path, report_path: Path,
                    max_cells: int = 100_000, seed: int = 42, *, label_column: str,
                    reference_study: str, features: dict, top_genes: int = 100) -> dict:
    """Sample source-balanced counts, then fit a centered CellTypist model."""
    import celltypist

    if not paths or len({p.resolve() for p in paths}) != len(paths):
        raise ValueError("Reference source files must be nonempty and distinct")
    lengths = []
    for path in paths:
        source = ad.read_h5ad(path, backed="r")
        try:
            lengths.append(source.n_obs)
        finally:
            source.file.close()
    selections = balanced_indices(lengths, max_cells, seed)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="celltypist-training-", dir=report_path.parent) as temp:
        part_paths = []
        genes = None
        for number, (path, indices) in enumerate(zip(paths, selections, strict=True)):
            source = ad.read_h5ad(path, backed="r")
            try:
                part = source[indices, :].to_memory()
            finally:
                source.file.close()
            if label_column not in part.obs or part.obs[label_column].isna().any():
                raise ValueError("Training cells require nonmissing reference labels")
            if part.obs[label_column].astype(str).str.strip().eq("").any():
                raise ValueError("Training cells require nonblank reference labels")
            validate_counts(part)
            part.raw = None
            part.layers.clear()
            part, _ = _repair_features(part, features)
            if genes is None:
                genes = part.var_names.copy()
            elif not genes.equals(part.var_names):
                raise ValueError("Reference sources have inconsistent repaired gene features")
            part = ad.AnnData(X=part.X, obs=part.obs[[label_column]].copy(), var=part.var.copy())
            part_path = Path(temp) / f"source-{number}.h5ad"
            part.write_h5ad(part_path)
            part_paths.append(part_path)
            del part
        combined = Path(temp) / "training.h5ad"
        ad.experimental.concat_on_disk(part_paths, combined, join="inner", merge="same", index_unique="-")
        training = ad.read_h5ad(combined)
    sc.pp.normalize_total(training, target_sum=10_000)
    sc.pp.log1p(training)
    np.random.seed(seed)
    model = celltypist.train(
        training, labels=label_column, with_mean=True, feature_selection=True,
        top_genes=top_genes, use_SGD=True,
        mini_batch=True, batch_size=min(1000, training.n_obs - 1),
        random_state=seed, n_jobs=1, source=reference_study, details="Source-balanced CellTypist reference",
    )
    model_path.parent.mkdir(parents=True, exist_ok=True)
    model.write(str(model_path))
    with model_path.open("rb") as model_file:
        model_sha256 = hashlib.file_digest(model_file, "sha256").hexdigest()
    report = {
        "schema_version": 1, "label": label_column, "reference_study": reference_study,
        "features": features, "max_cells": max_cells,
        "seed": seed, "n_cells": training.n_obs, "n_genes": training.n_vars,
        "model_genes": len(model.features), "feature_selection": True,
        "top_genes_per_class": top_genes, "with_mean": True,
        "sources": [{"path": str(path), "available_cells": length,
                     "size_bytes": path.stat().st_size,
                     "selected_cells": len(indices),
                     "selected_indices_sha256": hashlib.sha256(indices.tobytes()).hexdigest()}
                    for path, length, indices in zip(paths, lengths, selections, strict=True)],
        "class_counts": training.obs[label_column].value_counts().astype(int).to_dict(),
        "celltypist_version": version("celltypist"), "model": str(model_path),
        "model_sha256": model_sha256,
    }
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(report, indent=2) + "\n")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("config/pipeline.json"))
    parser.add_argument("--reference", required=True)
    parser.add_argument("--project-root", type=Path, default=Path.cwd())
    parser.add_argument("--inputs", nargs="+", type=Path, help="Override configured training inputs")
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    root = args.project_root.resolve()
    pipeline = json.loads((root / args.config).read_text())
    validate_annotation_references(pipeline)
    reference = pipeline["annotation_references"][args.reference]
    if reference["kind"] != "train" or reference["counts_source"] != "X":
        parser.error("reference must be a trainable X-count reference")
    inputs = args.inputs or [root / path for path in reference["inputs"]]
    report = train_reference(inputs, args.model, args.report, reference["max_cells"], reference["random_seed"],
                             label_column=reference["label_column"], reference_study=reference["reference_study"],
                             features=reference["features"], top_genes=reference["top_genes_per_class"])
    report["reference"] = args.reference
    report["configured_sources"] = reference["inputs"]
    report["input_override"] = args.inputs is not None
    args.report.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
