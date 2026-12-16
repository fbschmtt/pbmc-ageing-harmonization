"""Run the analysis failure-isolation cases with explicit expected-failure output."""
from __future__ import annotations

import argparse
import os
import shlex
import subprocess
import tempfile
from pathlib import Path

from scripts.check_analysis_failures import check_failures
from scripts.run_workflow import run_workflow
from scripts.workflow_test_output import expected_failure_test

ROOT = Path(__file__).resolve().parents[1]


def check_profile_de_context(nextflow: str) -> None:
    """Exercise actual staging and copying for both DE result layouts."""
    parent = ROOT / 'output/tests'
    parent.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix='profile-de-context.', dir=parent))
    for slug in ('alpha', 'beta'):
        result = directory / slug
        (result / 'differential_expression').mkdir(parents=True)
        (result / 'identity.txt').write_text(slug)
        (result / 'differential_expression/identity.txt').write_text(slug)
    for layout in ('standalone', 'composed'):
        command = [*shlex.split(nextflow), '-log', str(directory / f'{layout}.log'),
                   'run', 'tests/workflows/profile_de_context.nf', '-ansi-log', 'false',
                   '-work-dir', str(directory / 'work'), '--fixture_dir', str(directory),
                   '--config_file', str(ROOT / 'config/pipeline.json'), '--layout', layout]
        result = subprocess.run(command, cwd=ROOT, env={**os.environ, 'NXF_OFFLINE': 'true'},
                                text=True, capture_output=True, check=False)
        (directory / f'{layout}.console.log').write_text(result.stdout + result.stderr)
        if result.returncode or 'CONTEXT_CHECKED brain' not in result.stdout:
            raise AssertionError(f'Profile DE context {layout} failed; see {directory / (layout + ".console.log")}')
    print('Passed profile DE context staging for standalone and composed layouts.', flush=True)


def check_workflow_failures(nextflow: str) -> None:
    parent = ROOT / 'output/tests'
    parent.mkdir(parents=True, exist_ok=True)
    os.environ['NXF_OFFLINE'] = 'true'
    check_profile_de_context(nextflow)
    for phase, arguments, description in [
        ('fits', ['--stub_fail_gene', '--stub_fail_clock', '--stub_fail_cell_type', '--stub_fail_de'],
         'inject gene, clock, cell-type and DE fitting failures'),
        ('reports', ['--stub_fail_gene_report', '--stub_fail_clock_report', '--stub_fail_cell_report', '--stub_fail_de_report'],
         'inject gene, clock, cell-type and DE rendering failures'),
        ('all-cells', ['--stub_fail_all_cell_types'], 'inject failures for every cell-type analysis'),
    ]:
        directory = Path(tempfile.mkdtemp(prefix='analysis-failures.', dir=parent))
        outdir = directory / 'published'
        if phase == 'reports':
            # A failed render must not revive reports from a previous fit.
            clock = outdir / 'analysis/per_type/failed-type/ageing_clock'
            (clock / 'elastic_net').mkdir(parents=True)
            for report in (clock / 'report.html', clock / 'elastic_net/report.html'):
                report.write_text('stale')
            cell_report = outdir / 'analysis/per_type/failed-type/analysis'
            (cell_report / 'site-assets').mkdir(parents=True)
            for name in ('report.html', 'executed.ipynb', 'site-assets.json',
                         'site-assets/umap.png', 'received_merged_de.csv'):
                (cell_report / name).write_text('stale')
            de_report = outdir / 'analysis/per_type/blood-failed-type/differential_expression'
            de_report.mkdir(parents=True)
            for name in ('report.html', 'executed.ipynb', 'report_render.log'):
                (de_report / name).write_text('stale')
        command = [*shlex.split(nextflow), 'run', 'tests/workflows/analysis_failures.nf',
                   '-c', 'nextflow.config', '-profile', 'standard', '-stub-run', '-ansi-log', 'false',
                   '-work-dir', str(directory / 'work'), '--outdir', str(outdir),
                   '--project_dir', str(ROOT), *arguments]
        with expected_failure_test(f'analysis/{phase}', description, directory / 'console.log') as output:
            result = run_workflow(command, outdir, 'analysis-failures', output=output)
            assert result == 0, f'Expected independent failures to leave Nextflow exit zero; got {result}'
            check_failures(outdir, phase)
            if phase == 'reports':
                assert not list(clock.rglob('report.html')), clock
                assert not any((cell_report / name).exists() for name in (
                    'report.html', 'executed.ipynb', 'site-assets.json',
                    'site-assets', 'received_merged_de.csv',
                )), cell_report
                assert not any((de_report / name).exists() for name in (
                    'report.html', 'executed.ipynb', 'report_render.log',
                )), de_report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nextflow', default='nextflow')
    check_workflow_failures(parser.parse_args().nextflow)


if __name__ == '__main__':
    main()
