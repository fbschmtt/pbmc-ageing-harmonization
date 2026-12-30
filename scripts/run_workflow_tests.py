"""Run named Nextflow contract checks, optionally selecting a focused subset."""
from __future__ import annotations

import argparse
import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

if __package__:
    from scripts.workflow_test_support import MAIN_GROUPS, ROOT
else:
    from workflow_test_support import MAIN_GROUPS, ROOT

CHECK_NAMES = (
    'publication', 'selection', 'tissues', 'benchmark', 'modes', 'preflight',
    'failures', *MAIN_GROUPS, 'resume', 'shards', 'profile-count',
)


def _run(command: list[str], *, env: dict[str, str] | None = None) -> None:
    subprocess.run(command, cwd=ROOT, env=env, check=True)


def _nextflow(executable: list[str], *arguments: str) -> list[str]:
    return [*executable, *arguments]


def run_checks(names: list[str], nextflow: str) -> None:
    executable = shlex.split(nextflow)
    if not executable:
        raise ValueError('Nextflow command cannot be empty')
    test_env = {**os.environ, 'NXF_OFFLINE': 'true'}
    test_env['PATH'] = os.pathsep.join((str(ROOT / '.venv' / 'bin'), test_env.get('PATH', '')))
    output_root = ROOT / 'output' / 'tests'
    output_root.mkdir(parents=True, exist_ok=True)

    for name in names:
        print(f'=== workflow test: {name} ===', flush=True)
        if name == 'profile-count':
            _run([sys.executable, '-m', 'scripts.check_top_age_count', '--nextflow', nextflow], env=test_env)
        elif name == 'publication':
            directory = Path(tempfile.mkdtemp(prefix='de-publication.', dir=output_root))
            published = directory / 'published'
            _run(_nextflow(executable, 'run', 'tests/workflows/de_publication.nf',
                           '-c', 'nextflow.config', '-profile', 'standard', '-stub-run',
                           '-work-dir', str(directory / 'work'), '--outdir', str(published)), env=test_env)
            _run([sys.executable, 'scripts/check_de_publication.py', '--outdir', str(published)], env=test_env)
            multi_directory = Path(tempfile.mkdtemp(prefix='multi-tissue-de.', dir=output_root))
            multi_published = multi_directory / 'published'
            _run(_nextflow(executable, 'run', 'tests/workflows/multi_tissue_de.nf',
                           '-c', 'nextflow.config', '-profile', 'standard', '-stub-run',
                           '-work-dir', str(multi_directory / 'work'), '--outdir', str(multi_published),
                           '--project_dir', str(ROOT)), env=test_env)
            _run([sys.executable, 'scripts/check_multi_tissue_de.py', '--outdir', str(multi_published)], env=test_env)
            _run([sys.executable, '-m', 'scripts.check_publication_ownership', '--nextflow', nextflow], env=test_env)
        elif name == 'selection':
            _run(_nextflow(executable, 'run', 'tests/workflows/cell_type_selection.nf',
                           '-c', 'nextflow.config', '-profile', 'standard', '-ansi-log', 'false'), env=test_env)
            _run([sys.executable, 'scripts/check_cell_type_selection.py', '--nextflow', nextflow], env=test_env)
        elif name == 'tissues':
            directory = Path(tempfile.mkdtemp(prefix='tissue-cell-types.', dir=output_root))
            published = directory / 'published'
            # A report must refresh its files without replacing the shared analysis directory.
            analysis = published / 'analysis/per_type/blood-test-type/analysis'
            analysis.mkdir(parents=True)
            (analysis / 'keep.txt').write_text('independent file')
            (analysis / 'report.html').write_text('stale report')
            _run(_nextflow(executable, 'run', 'tests/workflows/tissue_cell_type_dispatch.nf',
                           '-c', 'nextflow.config', '-profile', 'standard', '-stub-run',
                           '-work-dir', str(directory / 'work'), '--outdir', str(published),
                           '--project_dir', str(ROOT)), env=test_env)
            _run([sys.executable, 'scripts/check_tissue_dispatch.py', '--outdir', str(published)], env=test_env)
        elif name == 'benchmark':
            directory = Path(tempfile.mkdtemp(prefix='integration-benchmark.', dir=output_root))
            published = directory / 'published'
            _run(_nextflow(executable, 'run', 'tests/workflows/integration_benchmark.nf',
                           '-c', 'nextflow.config', '-profile', 'standard,integration_benchmark',
                           '-stub-run', '-work-dir', str(directory / 'work'), '--outdir', str(published),
                           '--project_dir', str(ROOT)), env=test_env)
            _run([sys.executable, 'scripts/check_integration_benchmark_workflow.py',
                  '--outdir', str(published)], env=test_env)
        elif name == 'modes':
            _run([sys.executable, 'scripts/check_workflow_modes.py', '--nextflow', nextflow], env=test_env)
        elif name == 'preflight':
            _run([sys.executable, '-m', 'scripts.check_configuration_preflight',
                  '--nextflow', nextflow], env=test_env)
        elif name == 'failures':
            _run([sys.executable, '-m', 'scripts.check_workflow_failures',
                  '--nextflow', nextflow], env=test_env)
        elif name in MAIN_GROUPS:
            _run([sys.executable, '-m', 'scripts.check_main_workflow_failures',
                  '--nextflow', nextflow, '--group', name], env=test_env)
        elif name == 'resume':
            _run([sys.executable, '-m', 'scripts.check_workflow_resume',
                  '--nextflow', nextflow], env=test_env)
        elif name == 'shards':
            _run([sys.executable, '-m', 'scripts.check_shard_workflow',
                  '--nextflow', nextflow], env=test_env)
        else:
            raise ValueError(f'Unknown workflow test: {name}')
        print(f'=== passed workflow test: {name} ===', flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nextflow', default='nextflow')
    parser.add_argument(
        '--checks', default=','.join(CHECK_NAMES),
        help=f'Comma-separated checks: {", ".join(CHECK_NAMES)} (default: all)',
    )
    args = parser.parse_args()
    names = [name.strip() for name in args.checks.split(',') if name.strip()]
    unknown = sorted(set(names) - set(CHECK_NAMES))
    if not names or unknown:
        parser.error(f'checks must be a non-empty subset of {", ".join(CHECK_NAMES)}; unknown={unknown}')
    run_checks(names, args.nextflow)


if __name__ == '__main__':
    main()
