"""Check configured and overridden top-gene counts through both Nextflow entry points."""

import argparse
import json
import os
import shlex
import subprocess
import tempfile
from pathlib import Path

from scripts.workflow_test_support import ROOT, prepare_project, stage_merges


def check(nextflow: str) -> None:
    root = ROOT / 'output/tests'
    root.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix='top-age-count.', dir=root))
    project = directory / 'project'
    config = prepare_project(project, manifest_writer=True)
    config['differential_expression']['top_age_gene_count'] = 7
    (project / 'config/pipeline.json').write_text(json.dumps(config))
    env = dict(os.environ, NXF_OFFLINE='true')
    env['PATH'] = f"{ROOT / '.venv/bin'}{os.pathsep}{env.get('PATH', '')}"
    previous_out = None
    for entry in ('main.nf', 'gene_profiles.nf'):
        for override in (None, 3):
            name = f'{Path(entry).stem}-{override or "config"}'
            work = directory / name / 'work'
            out = directory / name / 'published' if entry == 'main.nf' else previous_out
            if entry == 'main.nf':
                stage_merges(out)
            args = [*shlex.split(nextflow), 'run', entry, '-profile', 'standard', '-stub-run',
                    '-ansi-log', 'false', '-work-dir', str(work), '--project_dir', str(project),
                    '--outdir', str(out), '--studies', 'fixture']
            if entry == 'main.nf':
                args += ['--mode', 'analysis', '--run_benchmark', 'false']
            if override is not None:
                args += ['--top_age_gene_count', str(override)]
            result = subprocess.run(args, cwd=ROOT, env=env, text=True, capture_output=True, check=False)
            (directory / f'{name}.log').write_text(result.stdout + result.stderr)
            if result.returncode:
                raise RuntimeError(f'{name} failed: {directory / f"{name}.log"}')
            expected = override or 7
            selectors = [path for path in work.rglob('.command.sh')
                         if '# selected_top_n=' in path.read_text()]
            if not selectors:
                raise ValueError(f'{name} did not run any gene selectors')
            for path in selectors:
                assert f'# selected_top_n={expected}' in path.read_text(), path
                assert (path.parent / '.exitcode').read_text().strip() == '0', path
            if entry == 'main.nf':
                previous_out = out
            print(f'{name}: all {len(selectors)} selectors used {expected}', flush=True)
    print(f'Top-age routing logs: {directory}')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nextflow', default='nextflow')
    check(parser.parse_args().nextflow)


if __name__ == '__main__':
    main()
