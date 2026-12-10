"""Exercise the shared shard gate on valid and invalid fixture inputs."""
from __future__ import annotations

import argparse
import os
import shlex
import subprocess
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nextflow', default='nextflow')
    args = parser.parse_args()
    root = ROOT / 'output' / 'tests'
    root.mkdir(parents=True, exist_ok=True)
    out = Path(tempfile.mkdtemp(prefix='shard-workflow.', dir=root))
    for case in ('valid', 'sample-overlap', 'cell-overlap', 'gene-mismatch'):
        case_dir = out / case
        case_dir.mkdir()
        for shard in ('a', 'b'):
            (case_dir / shard).mkdir()
            sample = 'same' if case == 'sample-overlap' else f'sample_{shard}'
            cell = 'same' if case == 'cell-overlap' else f'cell_{shard}'
            pd.DataFrame({'cell_id': [cell], 'sample': [sample], 'subject': [f'subject_{shard}'],
                          'study': ['fixture']}).to_csv(
                case_dir / f'{shard}.csv', index=False)
            gene = 'different' if case == 'gene-mismatch' and shard == 'b' else 'gene'
            ad.AnnData(X=np.ones((1, 1)), var=pd.DataFrame({'symbol': [gene]}, index=['g'])).write_h5ad(
                case_dir / shard / 'source.h5ad')
        work = case_dir / 'work'
        command = [*shlex.split(args.nextflow), '-log', str(case_dir / 'nextflow.log'), 'run',
                   'tests/workflows/shards.nf', '-profile', 'standard', '-ansi-log', 'false',
                   '-work-dir', str(work), '--outdir', str(case_dir / 'published'),
                   '--shard_fixture_root', str(case_dir)]
        env = {**os.environ, 'NXF_OFFLINE': 'true'}
        result = subprocess.run(command, cwd=ROOT, env=env, text=True, capture_output=True, check=False)
        (case_dir / 'console.log').write_text(result.stdout + result.stderr)
        markers = list(work.rglob('downstream.ok'))
        exits = [path.read_text().strip() for path in work.rglob('.exitcode')]
        if case == 'valid':
            if result.returncode or len(markers) != 1 or not exits or any(x != '0' for x in exits):
                raise RuntimeError(f'{case} failed: see {case_dir / "console.log"}')
        elif result.returncode == 0 or markers or not any(x != '0' for x in exits):
            raise RuntimeError(f'{case} failed to block downstream: see {case_dir / "console.log"}')
        print(f'Passed shard workflow: {case}', flush=True)
    case_dir = out / 'manifest'
    case_dir.mkdir()
    for folder, contents in (('a', b'first'), ('b', b'second')):
        (case_dir / folder).mkdir()
        (case_dir / folder / 'source x.h5ad').write_bytes(contents)
    (case_dir / 'artifact.h5ad').write_bytes(b'artifact')
    (case_dir / 'report.json').write_text('{}')
    (case_dir / 'pipeline.json').write_text('{}')
    command = [*shlex.split(args.nextflow), '-log', str(case_dir / 'nextflow.log'), 'run',
               'tests/workflows/shard_manifest.nf', '-profile', 'standard', '-ansi-log', 'false',
               '-work-dir', str(case_dir / 'work'), '--outdir', str(case_dir / 'published'),
               '--shard_fixture_root', str(case_dir)]
    result = subprocess.run(command, cwd=ROOT, env={**os.environ, 'NXF_OFFLINE': 'true'},
                            text=True, capture_output=True, check=False)
    (case_dir / 'console.log').write_text(result.stdout + result.stderr)
    if result.returncode:
        raise RuntimeError(f'manifest staging failed: see {case_dir / "console.log"}')
    import json
    manifest = json.loads((case_dir / 'published/run_manifest.json').read_text())
    if [row['path'] for row in manifest['inputs']] != ['folder a/source x.h5ad', 'folder b/source x.h5ad']:
        raise RuntimeError('Manifest lost the original shard input paths')
    if len({row['sha256'] for row in manifest['inputs']}) != 2:
        raise RuntimeError('Manifest did not hash both distinct shard inputs')
    print('Passed shard workflow: duplicate input basenames and manifest provenance', flush=True)
    print(f'Shard workflow logs: {out}')


if __name__ == '__main__':
    main()
