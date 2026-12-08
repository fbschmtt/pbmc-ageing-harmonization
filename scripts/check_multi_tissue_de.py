"""Assert that DE fan-out keeps tissue manifests and per-type results separate."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def check_outputs(outdir: Path) -> None:
    for tissue in ('blood', 'brain'):
        synthetic_input = (
            outdir / 'analysis' / 'combined' / 'synthetic_de' / 'pseudobulk_merged.h5ad'
            if tissue == 'blood'
            else outdir / 'analysis' / tissue / 'combined' / 'synthetic_de' / 'pseudobulk_merged.h5ad'
        )
        if not synthetic_input.is_file():
            raise ValueError(f'Missing {tissue} synthetic pseudobulk: {synthetic_input}')
        manifest_root = 'analysis/combined' if tissue == 'blood' else f'analysis/{tissue}/combined'
        manifest = outdir / f'{manifest_root}/differential_expression/differential_expression.json'
        if not manifest.is_file():
            raise ValueError(f'Missing {tissue} DE manifest: {manifest}')
        payload = json.loads(manifest.read_text())
        if payload.get('test_only') is not True:
            raise ValueError(f'{tissue} DE manifest is not the expected stub output: {payload}')
        result = outdir / f'analysis/per_type/{tissue}-test-type/differential_expression/run_metadata.json'
        if not result.is_file():
            raise ValueError(f'Missing {tissue} per-type DE result: {result}')
        result_dir = result.parent
        for name in (
            'merged.csv', 'diagnostics.json', 'residual_wgcna/metadata.json',
            'report.html', 'executed.ipynb', 'report_render.log',
        ):
            if not (result_dir / name).is_file():
                raise ValueError(f'Missing {tissue} per-type DE artifact: {result_dir / name}')
    print('Multi-tissue DE check passed: both tissue manifests and namespaced per-type results were published.')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--outdir', type=Path, required=True)
    check_outputs(parser.parse_args().outdir)


if __name__ == '__main__':
    main()
