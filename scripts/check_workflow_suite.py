"""Validate the completed composed integration suite without rerunning workflows."""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

if __package__:
    from scripts.check_age_clock import check_age_clock
    from scripts.check_cell_type_reports import check_reports as check_cell_types
    from scripts.check_gene_profile import check_profile
    from scripts.check_synthetic_de import (
        check_alzheimer_results,
        check_reports,
        check_results,
    )
    from scripts.check_trajectory_reports import check_reports as check_trajectory_reports
    from scripts.check_workflow_status import require_complete
else:
    from check_age_clock import check_age_clock
    from check_cell_type_reports import check_reports as check_cell_types
    from check_gene_profile import check_profile
    from check_synthetic_de import check_alzheimer_results, check_reports, check_results
    from check_trajectory_reports import check_reports as check_trajectory_reports
    from check_workflow_status import require_complete


def selected_benchmark_tissues(outdir: Path, pipeline_config: Path) -> list[str]:
    """Return benchmark tissues represented in the current core manifest."""
    manifest_path = outdir / 'run_manifest.json'
    manifest = json.loads(manifest_path.read_text())
    pipeline = json.loads(pipeline_config.read_text())
    configured = set(pipeline['integration_benchmark']['tissues'])
    selected = {
        row['tissue'] for row in manifest.get('study_shards', [])
        if row.get('tissue') in configured
    }
    return sorted(selected)


def check_residual_graphs(outdir: Path) -> None:
    """Verify graph publication against the current per-tissue DE indexes."""
    analysis = outdir / 'analysis'
    manifest = json.loads((analysis / 'residual_graphs/manifest.json').read_text())
    if manifest.get('status') != 'complete':
        raise ValueError('Residual graph export was partial')
    graph_records = manifest.get('graphs', [])
    for tissue in ('blood', 'brain'):
        index = json.loads((analysis / 'per_type/manifests' / f'{tissue}.json').read_text())
        expected = {item['id'] for item in index['cell_types']}
        records = [row for row in graph_records if row.get('tissue') == tissue]
        if {row.get('id') for row in records} != expected:
            raise ValueError(f'Residual graph selection differs from DE index for {tissue}')
        for row in records:
            if row.get('status') != 'complete':
                raise ValueError(f'Residual graph missing for {row.get("id")}: {row}')
            expected_output = f'per_type/{row["id"]}/residual_graph'
            if row.get('output') != expected_output:
                raise ValueError(f'Unexpected residual graph publication path for {row.get("id")}')
            graph_dir = analysis / expected_output
            if not (graph_dir / 'manifest.json').is_file() or not (graph_dir / 'residual_graph.gexf').is_file():
                raise ValueError(f'Residual graph or manifest missing for {row.get("id")}')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--outdir', type=Path, required=True)
    parser.add_argument('--cell-type', default='cd14-monocyte')
    parser.add_argument('--cell-types', required=True)
    parser.add_argument('--methods', required=True)
    args = parser.parse_args()
    require_complete(args.outdir)
    pipeline_config = Path(__file__).resolve().parents[1] / 'config' / 'pipeline.json'
    benchmark_tissues = selected_benchmark_tissues(args.outdir, pipeline_config)
    if benchmark_tissues:
        benchmark_check = [
            sys.executable, 'scripts/check_integration_benchmark.py',
            '--outdir', str(args.outdir),
        ]
        subprocess.run(benchmark_check, check=True)
    else:
        print('No selected tissue has an integration benchmark configured.')
    check_results(args.outdir)
    check_age_clock(args.outdir, args.cell_type, tuple(args.methods.split(',')))
    manifests = sorted((args.outdir / 'analysis/per_type').glob('cell_type_manifest_*.json'))
    if not manifests:
        raise ValueError('No tissue-specific cell-type manifests were published')
    for manifest_path in manifests:
        manifest = json.loads(manifest_path.read_text())
        tissue = str(manifest.get('tissue') or manifest_path.stem.removeprefix('cell_type_manifest_'))
        tissue_selection = [slug for slug in args.cell_types.split(',')
                            if slug.strip().startswith(f'{tissue}-')]
        check_cell_types(args.outdir, cell_types=','.join(tissue_selection), tissue=tissue)
    check_reports(args.outdir, tissue='blood')
    check_alzheimer_results(args.outdir)
    check_reports(args.outdir, tissue='brain', selected_cell_type='Astro')
    check_trajectory_reports(args.outdir)
    check_residual_graphs(args.outdir)
    check_profile(args.outdir / 'analysis/per_gene/blood-cd14-monocyte/synth-age-marker-1',
                  'SYNTH_AGE_MARKER_1')
    print('Composed workflow integration checks passed.')


if __name__ == '__main__':
    main()
