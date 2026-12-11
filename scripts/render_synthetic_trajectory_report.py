"""Render the single-tissue trajectory report from the current synthetic DE run."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from pbmc_pipeline.trajectory_report import generate_trajectory_report


def render(outdir: Path, project_root: Path) -> Path:
    # This report is the fixed blood synthetic fixture used by run-all-test.
    tissue = 'blood'
    pipeline_path = project_root / 'config/pipeline.json'
    pipeline = json.loads(pipeline_path.read_text())
    if tissue not in pipeline.get('tissues', {}):
        raise ValueError(f'Unknown tissue {tissue!r}; configured tissues: {sorted(pipeline.get("tissues", {}))}')
    combined_root = 'combined' if tissue == 'blood' else f'{tissue}/combined'
    combined_dir = outdir / 'analysis' / combined_root / 'differential_expression'
    manifest_path = combined_dir / 'differential_expression.json'
    if not manifest_path.is_file():
        raise FileNotFoundError(f'Missing synthetic DE manifest: {manifest_path}')
    manifest = json.loads(manifest_path.read_text())
    cell_types = manifest.get('cell_types', [])
    if not cell_types:
        raise ValueError(f'Synthetic DE manifest contains no cell types: {manifest_path}')
    per_type_dirs = [
        outdir / 'analysis' / 'per_type' / f'{tissue}-{record["slug"]}' / 'differential_expression'
        for record in cell_types
    ]
    for path in per_type_dirs:
        if not (path / 'run_metadata.json').is_file():
            raise FileNotFoundError(f'Missing current synthetic DE result: {path}')
    synthetic_pseudobulk = outdir / 'analysis' / 'combined' / 'synthetic_de' / 'pseudobulk_merged.h5ad'
    return generate_trajectory_report(
        differential_expression_dir=per_type_dirs,
        output_dir=outdir / 'analysis' / 'combined' / 'trajectory',
        pseudobulk_path=synthetic_pseudobulk,
        config_path=pipeline_path,
        template_path=project_root / 'reports/trajectory_analysis_report.py',
        project_root=project_root,
        tissue=tissue,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--outdir', type=Path, required=True)
    parser.add_argument('--project-root', type=Path, default=Path.cwd())
    args = parser.parse_args()
    print(render(args.outdir.resolve(), args.project_root.resolve()))


if __name__ == '__main__':
    main()
