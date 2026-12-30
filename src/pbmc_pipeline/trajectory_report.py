"""Prepare cross-cell-type trajectory clusters and render their notebook report."""
from __future__ import annotations

import argparse
import json
from collections.abc import Callable
from pathlib import Path

import anndata as ad

from .config import (
    AgeTrajectorySettings,
    ExpressionAtlasSettings,
    load_analysis_configuration,
    resolve_residual_graph_settings,
    tissue_settings,
)
from .notebook import render_notebook
from .residual_graph import export_indexed_graphs
from .trajectory_analysis import analyze_age_trajectories


def generate_trajectory_report(
    *,
    differential_expression_dir: Path | list[Path],
    output_dir: Path,
    pseudobulk_path: Path | list[Path] | None,
    config_path: Path,
    template_path: Path,
    project_root: Path,
    tissue: str | None = None,
    on_analysis_complete: Callable[[], None] | None = None,
) -> Path:
    """Cluster shared-bin trajectories, then execute their HTML notebook."""
    differential_expression_dirs = (
        [differential_expression_dir]
        if isinstance(differential_expression_dir, Path)
        else list(differential_expression_dir)
    )
    for path in (*differential_expression_dirs, config_path, template_path):
        if not path.exists():
            raise FileNotFoundError(path)
    pipeline = load_analysis_configuration(config_path)
    if tissue is not None and tissue not in pipeline["tissues"]:
        raise ValueError(f"Unknown tissue {tissue!r}; configured tissues: {sorted(pipeline['tissues'])}")
    if tissue is None:
        split_by_values = {
            tissue_settings(pipeline, tissue)["cell_type_column"]
            for tissue in pipeline["tissues"]
        }
        if len(split_by_values) != 1:
            raise ValueError(
                "Cross-tissue trajectory reports require the same configured cell-type column "
                f"for every tissue; found {sorted(split_by_values)}"
            )
        split_by = next(iter(split_by_values))
    else:
        split_by = tissue_settings(pipeline, tissue)["cell_type_column"]
    settings = AgeTrajectorySettings.from_mapping(
        pipeline["differential_expression"]["age_trajectory"]
    )
    expression_atlas_settings = ExpressionAtlasSettings.from_mapping(
        pipeline["differential_expression"]["expression_atlas"]
    )
    pseudobulk_paths = (
        [pseudobulk_path] if isinstance(pseudobulk_path, Path) else pseudobulk_path or []
    )
    for path in pseudobulk_paths:
        if not path.exists():
            raise FileNotFoundError(path)
    output_dir.mkdir(parents=True, exist_ok=True)
    analysis_metadata = analyze_age_trajectories(
        differential_expression_dir,
        output_dir,
        settings,
        pseudobulk_path=pseudobulk_path,
        expression_atlas_settings=expression_atlas_settings,
        split_by=split_by,
        l2_parent_l1=pipeline["cell_type_analysis"]["l2_parent_l1"],
        display_hierarchy=json.loads((project_root / "config/frontend.json").read_text()),
        tissue=tissue,
    )
    if on_analysis_complete is not None:
        on_analysis_complete()
    scope = analysis_metadata.get("tissue_scope", tissue or "cross_tissue")
    title = f"{scope.title()} age-DE results" if scope != "cross_tissue" else "Cross-tissue age-DE results"
    return render_notebook(
        template_path=template_path, output_dir=output_dir, project_root=project_root,
        environment={
            "TRAJECTORY_ANALYSIS_DIR": str(output_dir.resolve()),
            "TRAJECTORY_REPORT_TITLE": title,
        },
        title=f"{title} | human tissue ageing",
    )


def generate_trajectory_reports(
    *,
    differential_expression_dirs: list[Path],
    pseudobulk_paths: list[Path],
    output_root: Path,
    config_path: Path,
    template_path: Path,
    project_root: Path,
    graph_top_genes: int | None = None,
    graph_max_padj: float | None = None,
    graph_cutoff: float | None = None,
) -> Path:
    """Render per-tissue reports and a global report, retaining partial results."""
    pipeline = load_analysis_configuration(config_path)
    graph_settings = resolve_residual_graph_settings(
        config_path, top_genes=graph_top_genes, max_padj=graph_max_padj,
        correlation_cutoff=graph_cutoff,
    )
    pseudobulk_by_tissue = {}
    for path in pseudobulk_paths:
        if not path.exists():
            raise FileNotFoundError(path)
        matching_tissues = [
            tissue for tissue, settings in pipeline["tissues"].items()
            if path.name == f"{settings.get('merge_artifact_prefix', f'{tissue}_')}pseudobulk_merged.h5ad"
        ]
        if not matching_tissues:
            data = ad.read_h5ad(path, backed="r")
            try:
                if "tissue" not in data.obs:
                    raise ValueError(f"Cannot determine tissue from pseudobulk input {path}")
                matching_tissues = sorted(set(data.obs["tissue"].astype(str)))
            finally:
                data.file.close()
        if len(matching_tissues) != 1:
            raise ValueError(
                f"Pseudobulk input must contain exactly one configured tissue: {path} "
                f"(found {matching_tissues})"
            )
        tissue = matching_tissues[0]
        if tissue not in pipeline["tissues"]:
            raise ValueError(f"Unknown tissue {tissue!r} in pseudobulk input {path}")
        if tissue in pseudobulk_by_tissue:
            raise ValueError(f"Duplicate pseudobulk input for tissue {tissue!r}")
        pseudobulk_by_tissue[tissue] = path
    if not pseudobulk_by_tissue:
        raise ValueError("At least one tissue pseudobulk input is required")

    runs = [
        (tissue, [pseudobulk], output_root / tissue / "combined" / "trajectory")
        for tissue, pseudobulk in sorted(pseudobulk_by_tissue.items())
    ]
    if len(pseudobulk_by_tissue) > 1:
        global_inputs = [pseudobulk_by_tissue[tissue] for tissue in sorted(pseudobulk_by_tissue)]
        runs.append((None, global_inputs, output_root / "combined" / "trajectory"))
    results = []
    for tissue, pseudobulks, report_dir in runs:
        scope = tissue or "cross_tissue"
        record = {
            "scope": scope,
            "output": report_dir.relative_to(output_root.parent).as_posix(),
        }
        try:
            report_path = generate_trajectory_report(
                differential_expression_dir=differential_expression_dirs,
                output_dir=report_dir,
                pseudobulk_path=pseudobulks,
                config_path=config_path,
                template_path=template_path,
                project_root=project_root,
                tissue=tissue,
                on_analysis_complete=lambda current=record: current.update({"analysis_status": "complete"}),
            )
            record.update({"status": "complete", "report": report_path.name})
        except Exception as exc:  # noqa: BLE001 - sibling reports must finish independently.
            record.update({"status": "failed", "error": f"{type(exc).__name__}: {exc}"})
        results.append(record)

    manifest_path = output_root / "trajectory_report_manifest.json"
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest = {
        "status": "complete" if all(row["status"] == "complete" for row in results) else "partial",
        "reports": results,
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    graph_manifest = export_indexed_graphs(output_root / "per_type", output_root, sorted(pseudobulk_by_tissue),
                                           graph_settings.top_genes, graph_settings.max_padj,
                                           graph_settings.correlation_cutoff, config_path=config_path)
    if graph_manifest["status"] != "complete":
        raise RuntimeError(f"Residual graph run was partial; see {output_root / 'residual_graphs' / 'manifest.json'}")
    if manifest["status"] != "complete":
        failures = [row for row in results if row["status"] != "complete"]
        raise RuntimeError(f"Trajectory report run was partial; see {manifest_path}: {failures}")
    return manifest_path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--differential-expression-dir", type=Path, action="append", required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--pseudobulk-input", type=Path, action="append")
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--template", type=Path, required=True)
    parser.add_argument("--project-root", type=Path, default=Path.cwd())
    parser.add_argument("--tissue")
    args = parser.parse_args()
    print(generate_trajectory_report(
        differential_expression_dir=[path.resolve() for path in args.differential_expression_dir],
        output_dir=args.output_dir.resolve(),
        pseudobulk_path=[path.resolve() for path in args.pseudobulk_input] if args.pseudobulk_input else None,
        config_path=args.config.resolve(),
        template_path=args.template.resolve(),
        project_root=args.project_root.resolve(),
        tissue=args.tissue,
    ))


def reports_main() -> None:
    parser = argparse.ArgumentParser(description="Render per-tissue and global trajectory reports.")
    parser.add_argument("--differential-expression-dir", type=Path, action="append", required=True)
    parser.add_argument("--pseudobulk-input", type=Path, action="append", default=[])
    parser.add_argument(
        "--synthetic-pseudobulk-root", type=Path,
        help="Discover synthetic pseudobulk inputs below this output directory.",
    )
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--template", type=Path, required=True)
    parser.add_argument("--project-root", type=Path, default=Path.cwd())
    parser.add_argument("--graph-top-genes", type=int)
    parser.add_argument("--graph-max-padj", type=float)
    parser.add_argument("--graph-cutoff", type=float)
    args = parser.parse_args()
    if args.pseudobulk_input and args.synthetic_pseudobulk_root:
        parser.error("Use either --pseudobulk-input or --synthetic-pseudobulk-root, not both")
    pseudobulk_paths = [path.resolve() for path in args.pseudobulk_input]
    if args.synthetic_pseudobulk_root:
        root = args.synthetic_pseudobulk_root.resolve()
        pseudobulk_paths = sorted(root.rglob("synthetic_de/pseudobulk_merged.h5ad"))
        if not pseudobulk_paths:
            parser.error(f"No synthetic pseudobulk inputs found below {root}")
    if not pseudobulk_paths:
        parser.error("Provide at least one --pseudobulk-input or --synthetic-pseudobulk-root")
    print(generate_trajectory_reports(
        differential_expression_dirs=[path.resolve() for path in args.differential_expression_dir],
        pseudobulk_paths=pseudobulk_paths,
        output_root=args.output_root.resolve(),
        config_path=args.config.resolve(),
        template_path=args.template.resolve(),
        project_root=args.project_root.resolve(),
        graph_top_genes=args.graph_top_genes, graph_max_padj=args.graph_max_padj,
        graph_cutoff=args.graph_cutoff,
    ))


if __name__ == "__main__":
    main()
