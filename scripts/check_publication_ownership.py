"""Check actual Nextflow copy destinations, including a resume into existing outputs."""
from __future__ import annotations

import argparse
import json
import os
import shlex
import tempfile
from pathlib import Path

from scripts.check_workflow_inventory import require_branches, task_index
from scripts.run_workflow import run_workflow
from scripts.workflow_test_support import ROOT, prepare_project, stage_merges


def check_ownership(log: Path, outdir: Path) -> set[Path]:
    # Nextflow can log a copy twice during overwrite. Count distinct sources.
    owners = {}
    for line in log.read_text().splitlines():
        _, marker, copy = line.partition('PublishDir - publishing file: ')
        if not marker:
            continue
        source, destination = copy.split(' -[COPY]-> ')
        relative = Path(destination).relative_to(outdir)
        previous = owners.setdefault(relative, source)
        if previous != source:
            raise ValueError(f'Competing publications for {relative}: {previous} and {source}')
    if not owners:
        raise ValueError(f'No Nextflow copy events in {log}')
    for path in owners:
        for parent in path.parents:
            if parent in owners:
                raise ValueError(f'Overlapping publications: {parent} and {path}')
    return set(owners)


def check_publication(nextflow: str) -> None:
    directory = Path(tempfile.mkdtemp(prefix='ownership.', dir=ROOT / 'output/tests'))
    print(f'Publication logs: {directory}', flush=True)
    project = directory / 'project'
    outdir = directory / 'published'
    tissues = ('blood', 'brain')
    prepare_project(project, tissues, manifest_writer=True)
    stage_merges(outdir, tissues, references=('brain',))
    os.environ['NXF_OFFLINE'] = 'true'

    def invoke(name, entry, *args, expected_status='complete', expected_failed_process=None):
        command = [*shlex.split(nextflow), '-trace', 'nextflow.processor.PublishDir', 'run', entry,
                   '-profile', 'standard', '-stub-run', '-ansi-log', 'false',
                   '-work-dir', str(directory / 'work'), '--project_dir', str(project),
                   '--outdir', str(outdir), *args]
        console = directory / f'{name}.log'
        with console.open('w') as stream:
            result = run_workflow(command, outdir, name, output=stream)
        summary = json.loads((outdir / 'workflow_summary.json').read_text())
        assert result == 0 and summary['status'] == expected_status, console
        for row in summary['tasks']:
            exitcode = (Path(row['workdir']) / '.exitcode').read_text().strip()
            if expected_failed_process and row['name'].startswith(expected_failed_process):
                assert row['status'] == 'FAILED' and exitcode == row['exit'] != '0', row
            else:
                assert exitcode == row['exit'] == '0', row
        log = outdir / 'provenance/workflows' / f"{name}-{summary['run_id']}" / 'nextflow.log'
        return summary, check_ownership(log, outdir)

    args = ['--mode', 'analysis', '--run_clocks', '--run_benchmark', '--synthetic_analysis']
    first, copies = invoke('first', 'main.nf', *args)
    require_branches(first, 'analysis')
    per_type = outdir / 'analysis/per_type'
    clock = per_type / 'test-type/ageing_clock'
    (clock / 'elastic_net/report.html').write_text('stale')
    resumed, repeated = invoke('resume', 'main.nf', *args, '-resume', first['session_id'])
    tasks = require_branches(resumed, 'analysis')
    assert repeated == copies
    expected_clock_slugs = {
        'test-type', 'failed-type', 'brain-test-type', 'brain-failed-type',
    }
    for process in ('FIT_AGE_CLOCK', 'RENDER_AGE_CLOCK', 'PUBLISH_AGE_CLOCK'):
        records = task_index(tasks, process)
        assert set(records) == expected_clock_slugs
        assert all(row['status'] == 'CACHED' for row in records.values())
    assert (clock / 'age_clock.json').is_file()
    assert 'Clock method stub' in (clock / 'elastic_net/report.html').read_text()
    assert 'Clock comparison stub' in (clock / 'report.html').read_text()

    # A focused refresh should ignore unrelated legacy directories.
    (per_type / 'legacy/differential_expression').mkdir(parents=True)
    for selection, expected in [('blood-test-type', {'blood'}), ('test-type', set(tissues))]:
        for tissue in tissues:
            de = per_type / f'{tissue}-test-type/differential_expression'
            for name in ('report.html', 'diagnostics.json', 'residual_wgcna/metadata.json'):
                (de / name).write_text('stale')
        _, refreshed = invoke(f'de-{selection}', 'differential_expression.nf',
                              '--per_type_de_dir', str(per_type), '--de_cell_type', selection)
        assert {path.parts[2] for path in refreshed} == {f'{t}-test-type' for t in expected}
        for tissue in tissues:
            de = per_type / f'{tissue}-test-type/differential_expression'
            assert 'TEST_GENE,0.25' in (de / 'merged.csv').read_text()
            assert (de / 'merged.csv').relative_to(outdir) not in refreshed
            for name in ('report.html', 'diagnostics.json', 'residual_wgcna/metadata.json'):
                assert ((de / name).read_text() != 'stale') == (tissue in expected), de / name

    failed_de = per_type / 'blood-failed-type/differential_expression'
    assert (failed_de / 'merged.csv').is_file(), failed_de
    for name in ('report.html', 'executed.ipynb', 'report_render.log'):
        (failed_de / name).write_text('stale')
    invoke('de-failed-render', 'differential_expression.nf',
           '--per_type_de_dir', str(per_type), '--de_cell_type', 'blood-failed-type',
           '--stub_fail_de_report', expected_status='partial',
           expected_failed_process='RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS')
    assert (failed_de / 'merged.csv').is_file(), failed_de
    assert not any((failed_de / name).exists()
                   for name in ('report.html', 'executed.ipynb', 'report_render.log')), failed_de


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nextflow', default='nextflow')
    check_publication(parser.parse_args().nextflow)
