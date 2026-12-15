"""Validate stubbed cell-type dispatch for multiple configured tissues."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def check_dispatch(outdir: Path) -> None:
    root = outdir / 'analysis/per_type'
    assert (root / 'blood-test-type/analysis/keep.txt').is_file(), 'Report publication replaced the analysis directory'
    expected = {
        'blood': {'blood-test-type'},
        'brain': {'brain-test-type', 'brain-failed-type'},
    }
    for tissue, slugs in expected.items():
        path = root / f'cell_type_manifest_{tissue}.json'
        manifest = json.loads(path.read_text())
        observed = {record['slug'] for record in manifest.get('cell_types', [])}
        if manifest.get('tissue') != tissue or observed != slugs:
            raise ValueError(
                f'{tissue} dispatch mismatch: manifest_tissue={manifest.get("tissue")!r}, '
                f'expected={sorted(slugs)}, observed={sorted(observed)}'
            )
        for slug in slugs:
            analysis = root / slug / 'analysis'
            assert 'Cell report stub' in (analysis / 'report.html').read_text()
            for name in ('analysis.h5ad', 'report.json', 'executed.ipynb', 'site-assets.json', 'site-assets/umap.png'):
                assert (analysis / name).is_file(), analysis / name
    print('Multi-tissue cell-type dispatch passed: tissue settings, models, and manifests stayed paired.')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--outdir', type=Path, required=True)
    check_dispatch(parser.parse_args().outdir)


if __name__ == '__main__':
    main()
