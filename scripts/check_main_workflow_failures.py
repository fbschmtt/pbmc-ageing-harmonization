"""Exercise selection, benchmarks, DE handoffs and failure isolation through main.nf."""
from __future__ import annotations

import argparse
import json
import os
import shlex
import tempfile
from pathlib import Path
from typing import TextIO

from scripts.check_workflow_inventory import (
    check_benchmarks,
    check_cell_type_selections,
    check_gene_profiles,
    task_identity,
    task_index,
)
from scripts.check_workflow_status import require_complete
from scripts.run_workflow import run_workflow
from scripts.workflow_test_output import expected_failure_test
from scripts.workflow_test_support import (
    FAILURE_CASES,
    MAIN_GROUPS,
    ROOT,
    TISSUE_CASES,
    prepare_project,
    stage_merges,
)


def run_analysis_stub(
    nextflow: str, project: Path, case: Path, arguments: list[str], output: TextIO,
) -> tuple[int, dict]:
    """Run main.nf in an isolated work directory and return the exit code and saved summary."""
    outdir = case / 'published'
    command = [*shlex.split(nextflow), 'run', 'main.nf',
               '-profile', 'standard,cell_type_analysis,differential_expression,integration_benchmark,analysis',
               '-stub-run', '-ansi-log', 'false', '-work-dir', str(case / 'work'),
               '--mode', 'analysis', '--project_dir', str(project), '--outdir', str(outdir),
               *arguments]
    result = run_workflow(command, outdir, case.name, output=output)
    return result, json.loads((outdir / 'workflow_summary.json').read_text())


def check_tissue_selection(nextflow: str, directory: Path, group: str) -> None:
    project = directory / 'project'
    available = ('blood', 'brain')
    settings = prepare_project(project, available, manifest_writer=True)
    for name, selection, benchmark, error in TISSUE_CASES[group]:
        case = directory / name
        outdir = case / 'published'
        references = ('brain',) if benchmark and name != 'missing-model' else ()
        stage_merges(outdir, available, references=references)
        arguments = ['--run_benchmark', str(benchmark).lower()]
        if selection:
            arguments.extend(['--cell_types', selection])
        log = case / 'console.log'
        if error:
            with expected_failure_test(f'main/{name}', error, log) as output:
                result, summary = run_analysis_stub(nextflow, project, case, arguments, output)
                output.flush()
                assert result and summary['status'] == 'failed' and error in log.read_text(), log
            continue
        with log.open('w') as output:
            result, summary = run_analysis_stub(nextflow, project, case, arguments, output)
        assert result == 0 and summary['status'] == 'complete', log
        tasks = summary['tasks']
        for task in tasks:
            assert (Path(task['workdir']) / '.exitcode').read_text().strip() == '0', task
        selected = set(selection.split(',')) if selection else set()
        tissues = {slug.split('-', 1)[0] for slug in selected} or set(available)
        check_cell_type_selections(tasks, selected, expected_tissues=tissues)
        per_type = outdir / 'analysis/per_type'
        assert {p.name for p in per_type.glob('cell_type_manifest_*.json')} == {
            f'cell_type_manifest_{tissue}.json' for tissue in tissues
        }, log
        check_benchmarks(tasks, outdir, settings['integration_benchmark'],
                         set(available) if benchmark else set())
        for tissue in available:
            assert (per_type / f'{tissue}-test-type/differential_expression/merged.csv').is_file(), log
            report = outdir / f'harmonization/integration_benchmark/{tissue}/report.html'
            assert report.is_file() == benchmark, log
        print(f'Main tissue selection passed: {name}', flush=True)


def check_failures(nextflow: str, directory: Path, group: str) -> None:
    project = directory / 'project'
    settings = prepare_project(project, manifest_writer=True)
    methods = [method['name'] for method in settings['integration_benchmark']['methods']]
    if len(methods) < 2:
        raise ValueError('Failure isolation needs at least two configured benchmark methods')
    for name, arguments, failed_process, exitcode in FAILURE_CASES[group]:
        case = directory / name
        outdir = case / 'published'
        stage_merges(outdir)
        description = f'inject {failed_process} exit {exitcode}'
        with expected_failure_test(f'main/{name}', description, case / 'console.log') as output:
            result, summary = run_analysis_stub(
                nextflow, project, case, ['--run_clocks', '--run_benchmark', *arguments], output,
            )
            if name == 'preflight':
                assert result != 0 and summary['status'] == 'failed', summary
                assert len(summary['tasks']) == 1, summary['tasks']
                task = summary['tasks'][0]
                assert task_identity(task)[0] == failed_process and task['exit'] == exitcode, task
                assert (Path(task['workdir']) / '.exitcode').read_text().strip() == exitcode
                print('Main preflight failure passed: fatal exit, no scientific tasks dispatched.', flush=True)
                continue
            assert result == 0 and summary['status'] == 'partial', summary
            assert len(summary['failed_tasks']) == 1, summary['failed_tasks']
            failed = summary['failed_tasks'][0]
            assert task_identity(failed)[0] == failed_process and failed['exit'] == exitcode, failed
            for task in summary['tasks']:
                actual = (Path(task['workdir']) / '.exitcode').read_text().strip()
                if task['status'] == 'FAILED':
                    assert actual == exitcode, task
                else:
                    assert task['status'] == 'COMPLETED' and actual == '0', task
            assert not any(task_identity(task)[0] == 'INGEST_STUDY_SHARDS' for task in summary['tasks'])
            assert (outdir / 'index.html').is_file()
            manifest = json.loads((outdir / 'analysis/per_type/cell_type_manifest_blood.json').read_text())
            assert manifest['status'] == 'complete', manifest
            assert {row['slug'] for row in manifest['cell_types']} == {'blood-test-type', 'blood-failed-type'}
            for slug in ('test-type', 'failed-type'):
                root = outdir / 'analysis/per_type' / slug
                cell_root = outdir / 'analysis/per_type' / f'blood-{slug}'
                de_root = cell_root / 'differential_expression'
                assert (cell_root / 'analysis/report.html').is_file()
                assert (root / 'ageing_clock/age_clock.json').is_file()
                assert (root / 'ageing_clock/report.html').is_file()
                received = cell_root / 'analysis/received_merged_de.csv'
                if name == 'de-fit' and slug == 'failed-type':
                    assert not received.exists()
                    assert not (de_root / 'merged.csv').exists()
                else:
                    assert received.read_bytes() == (de_root / 'merged.csv').read_bytes()
                expected_report = not (slug == 'failed-type' and name in {'de-fit', 'de-report'})
                assert (de_root / 'report.html').exists() == expected_report
            profiles = check_gene_profiles(
                summary['tasks'], outdir, planted_gene=False, tissue='blood'
            )
            assert profiles == (1 if name == 'de-fit' else 2)
            benchmark_root = outdir / 'harmonization/integration_benchmark/blood'
            benchmark = json.loads((benchmark_root / 'integration_benchmark.json').read_text())
            failed_method = task_identity(failed)[1].removeprefix('blood integration method ')
            expected_methods = set(methods) - ({failed_method} if name == 'benchmark' else set())
            assert {row['name'] for row in benchmark['methods']} == expected_methods, benchmark
            assert benchmark['status'] == ('partial' if name == 'benchmark' else 'complete'), benchmark
            assert (benchmark_root / 'report.html').is_file()
            if name == 'benchmark':
                # The production one-fork limit and first-task failure exercise queued siblings.
                siblings = list(task_index(summary['tasks'], failed_process).values())
                assert siblings[0]['status'] == 'FAILED', siblings
                assert all(task['status'] == 'COMPLETED' for task in siblings[1:]) and len(siblings) > 1
            try:
                require_complete(outdir)
            except SystemExit:
                pass
            else:
                raise AssertionError('Strict verification accepted a partial main workflow')
            print(f'Main failure isolation passed ({name}): one failure, continuing siblings and consumers, partial run.', flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nextflow', default='nextflow')
    parser.add_argument('--group', choices=MAIN_GROUPS)
    args = parser.parse_args()
    os.environ['NXF_OFFLINE'] = 'true'
    root = ROOT / 'output/tests'
    root.mkdir(parents=True, exist_ok=True)
    for group in ([args.group] if args.group else MAIN_GROUPS):
        directory = Path(tempfile.mkdtemp(prefix=f'{group}.', dir=root))
        print(f'{group} logs: {directory}', flush=True)
        check = check_failures if group in FAILURE_CASES else check_tissue_selection
        check(args.nextflow, directory, group)


if __name__ == '__main__':
    main()
