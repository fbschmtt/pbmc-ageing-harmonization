"""Check the integration-benchmark artifact published by the test workflow."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate integration benchmark test outputs")
    parser.add_argument("--outdir", type=Path, default=Path("output/test"))
    parser.add_argument("--tissue", action="append", dest="tissues")
    args = parser.parse_args()
    pipeline_path = Path(__file__).resolve().parents[1] / "config" / "pipeline.json"
    pipeline = json.loads(pipeline_path.read_text())
    benchmark_root = args.outdir / "harmonization" / "integration_benchmark"
    tissues = args.tissues or sorted(
        path.name for path in benchmark_root.iterdir()
        if path.is_dir() and (path / "integration_benchmark.json").is_file()
    )
    if not tissues:
        raise SystemExit(f"No tissue integration benchmark reports found under {benchmark_root}")
    expected_methods = {
        method["name"] for method in pipeline["integration_benchmark"]["methods"]
    }
    for tissue in tissues:
        directory = args.outdir / "harmonization" / "integration_benchmark" / tissue
        artifact_path = directory / "integration_benchmark.h5ad"
        report_path = directory / "integration_benchmark.json"
        html_path = directory / "report.html"
        notebook_path = directory / "executed.ipynb"
        if not all(path.is_file() for path in (artifact_path, report_path, html_path, notebook_path)):
            raise SystemExit(f"Missing {tissue} integration benchmark artifacts under {directory}")

        artifact = ad.read_h5ad(artifact_path)
        report = json.loads(report_path.read_text())
        method_records = report.get("methods", [])
        methods = {method["name"] for method in method_records}
        if len(method_records) != len(methods) or methods != expected_methods:
            raise SystemExit(
                f"{tissue} benchmark methods differ from configuration: "
                f"expected={sorted(expected_methods)}, observed={sorted(methods)}"
            )
        reference_column = pipeline["integration_benchmark"]["tissues"][tissue]["reference_column"]
        required_columns = {reference_column} | {method["label_column"] for method in method_records}
        missing = required_columns - set(artifact.obs)
        if artifact.n_obs == 0 or artifact.n_vars != 0 or missing:
            raise SystemExit(
                f"Invalid thin {tissue} benchmark artifact: shape={artifact.shape}, "
                f"missing_columns={sorted(missing)}"
            )
        expected_embeddings = {method["embedding_key"] for method in method_records}
        if set(artifact.obsm) != expected_embeddings or any(
            artifact.obsm[method["embedding_key"]].shape != (artifact.n_obs, 2)
            for method in method_records
        ):
            raise SystemExit(f"{tissue} benchmark artifact is missing method embeddings")
        if artifact.obsp:
            raise SystemExit(f"{tissue} benchmark artifact unexpectedly retains neighbor graphs")
        metadata = artifact.uns.get("integration_benchmark", {})
        if metadata.get("source_matrix_retained") is not False or metadata.get("neighbor_graphs_retained") is not False:
            raise SystemExit(f"{tissue} benchmark artifact retains source matrices or neighbor graphs")
        if set(map(str, metadata.get("method_names", []))) != expected_methods:
            raise SystemExit(f"{tissue} benchmark artifact has unexpected method names")
        if report.get("status") != "ok" or not report.get("method_graphs_reused_for_celltypist_and_umap"):
            raise SystemExit(f"{tissue} benchmark does not record graph reuse")
        html = html_path.read_text()
        if "integration benchmark | PBMC ageing" not in html:
            raise SystemExit(f"{tissue} benchmark report has an uninformative browser title")
        if "Embedding integration" not in html or "Type calling" not in html or "scVI was not included" not in html:
            raise SystemExit(f"{tissue} benchmark report lacks required sections or method context")
        print(f"Validated {tissue} integration benchmark: {artifact.n_obs:,} cells, {len(methods)} methods")


if __name__ == "__main__":
    main()
