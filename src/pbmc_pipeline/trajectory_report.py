"""Prepare cross-cell-type trajectory clusters and render their notebook report."""
from __future__ import annotations

import argparse
from pathlib import Path

from .config import (
    AgeTrajectorySettings,
    ExpressionAtlasSettings,
    load_analysis_configuration,
    tissue_settings,
)
from .notebook import render_notebook
from .trajectory_analysis import analyze_age_trajectories


def generate_trajectory_report(
    *,
    differential_expression_dir: Path | list[Path],
    output_dir: Path,
    pseudobulk_path: Path | list[Path] | None,
    config_path: Path,
    template_path: Path,
    project_root: Path,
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
    split_by_values = {
        tissue_settings(pipeline, tissue)["cell_type_column"]
        for tissue in pipeline["tissues"]
    }
    if len(split_by_values) != 1:
        raise ValueError(
            "Cross-tissue trajectory reports require the same configured cell-type column "
            f"for every tissue; found {sorted(split_by_values)}"
        )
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
    analyze_age_trajectories(
        differential_expression_dir,
        output_dir,
        settings,
        pseudobulk_path=pseudobulk_path,
        expression_atlas_settings=expression_atlas_settings,
        split_by=next(iter(split_by_values)),
        l2_parent_l1=pipeline["cell_type_analysis"]["l2_parent_l1"],
    )
    return render_notebook(
        template_path=template_path, output_dir=output_dir, project_root=project_root,
        environment={"TRAJECTORY_ANALYSIS_DIR": str(output_dir.resolve())},
        title="Merged age-DE results | human tissue ageing",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--differential-expression-dir", type=Path, action="append", required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--pseudobulk-input", type=Path, action="append")
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--template", type=Path, required=True)
    parser.add_argument("--project-root", type=Path, default=Path.cwd())
    args = parser.parse_args()
    print(generate_trajectory_report(
        differential_expression_dir=[path.resolve() for path in args.differential_expression_dir],
        output_dir=args.output_dir.resolve(),
        pseudobulk_path=[path.resolve() for path in args.pseudobulk_input] if args.pseudobulk_input else None,
        config_path=args.config.resolve(),
        template_path=args.template.resolve(),
        project_root=args.project_root.resolve(),
    ))


if __name__ == "__main__":
    main()
