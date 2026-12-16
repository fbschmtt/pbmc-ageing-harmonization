"""Public orchestration contracts: paths, failure reporting, and task ownership."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from scripts.list_study_merge_inputs import study_merge_inputs
from scripts.run_workflow import run_workflow, summarize_trace

ROOT = Path(__file__).resolve().parents[1]


def test_study_selection_infers_tissue_merge_paths(tmp_path):
    merged = tmp_path / 'harmonization/merged'
    merged.mkdir(parents=True)
    blood = merged / 'blood_pseudobulk_merged.h5ad'
    brain = merged / 'brain_pseudobulk_merged.h5ad'
    blood.touch()
    brain.touch()

    assert study_merge_inputs(tmp_path, 'fullard26,catching26') == [brain]
    assert study_merge_inputs(tmp_path, 'aida25') == [blood]


def test_study_merge_selection_matches_configured_prefixes_and_available_tissues(tmp_path):
    project = tmp_path / 'project'
    (project / 'config').mkdir(parents=True)
    pipeline = {
        'studies_config': 'config/studies.json',
        'tissues': {
            'blood': {'merge_artifact_prefix': 'blood_'},
            'brain': {'merge_artifact_prefix': 'custom_brain_'},
        },
    }
    registry = {'studies': {
        'fixture': {'tissue': 'blood'},
        'fixture_brain': {'tissue': 'brain'},
    }}
    (project / 'config/pipeline.json').write_text(json.dumps(pipeline))
    (project / 'config/studies.json').write_text(json.dumps(registry))
    merged = tmp_path / 'output/harmonization/merged'
    merged.mkdir(parents=True)
    blood = merged / 'blood_pseudobulk_merged.h5ad'
    brain = merged / 'custom_brain_pseudobulk_merged.h5ad'
    blood.touch()
    brain.touch()

    assert study_merge_inputs(
        tmp_path / 'output', 'fixture_brain,fixture', project_root=project,
    ) == [blood, brain]
    brain.unlink()
    assert study_merge_inputs(
        tmp_path / 'output', 'fixture_brain,fixture', project_root=project,
    ) == [blood]
    with pytest.raises(ValueError, match='Unknown studies:'):
        study_merge_inputs(tmp_path / 'output', 'unknown', project_root=project)
    with pytest.raises(ValueError, match='Study selection is empty'):
        study_merge_inputs(tmp_path / 'output', ' ', project_root=project)


def test_trace_summary_keeps_failed_tasks_visible_without_changing_successful_exit(tmp_path):
    trace = tmp_path / 'trace.tsv'
    trace.write_text('name\tstatus\texit\nfit (good)\tCOMPLETED\t0\nfit (bad)\tFAILED\t17\n')
    summary = summarize_trace(trace, returncode=0, command=['nextflow', 'run'])
    assert summary['status'] == 'partial'
    assert summary['exitcode'] == 0
    assert summary['failed_tasks'] == [{'name': 'fit (bad)', 'status': 'FAILED', 'exit': '17'}]
    assert len(summary['tasks']) == 2


def test_trace_summary_records_partial_gene_profiles(tmp_path):
    work = tmp_path / 'work'
    profile = work / 'profiles/blood-cd14/gene'
    profile.mkdir(parents=True)
    (profile / 'fit_summary.json').write_text(json.dumps({'status': 'partial', 'failed_models': ['mixed_model']}))
    trace = tmp_path / 'trace.tsv'
    trace.write_text(f'name\tstatus\texit\tworkdir\nFIT_GENE_PROFILE (blood/cd14/gene)\tCOMPLETED\t0\t{work}\n')
    summary = summarize_trace(trace, returncode=0, command=['nextflow', 'run'])
    assert summary['status'] == 'partial'
    assert summary['partial_artifacts'][0]['path'] == str(profile / 'fit_summary.json')


def test_workflow_finalizer_runs_once_even_after_essential_failure(tmp_path, monkeypatch):
    calls = []

    def launch(command, **kwargs):
        trace = Path(command[command.index('-with-trace') + 1])
        trace.write_text('name\tstatus\texit\ncore\tFAILED\t2\n')
        return subprocess.CompletedProcess(command, 2)

    monkeypatch.setattr('scripts.run_workflow.subprocess.run', launch)
    monkeypatch.setattr('scripts.run_workflow.render_report_index', lambda outdir: calls.append(outdir))
    assert run_workflow(['nextflow', 'run', 'main.nf'], tmp_path, 'core') == 2
    assert calls == [tmp_path]
    summary = json.loads((tmp_path / 'workflow_summary.json').read_text())
    assert summary['status'] == 'failed' and summary['exitcode'] == 2
    assert list((tmp_path / 'provenance/workflows').glob('core-*/summary.json'))


def test_index_failure_does_not_hide_the_original_workflow_failure(tmp_path, monkeypatch):
    monkeypatch.setattr('scripts.run_workflow.subprocess.run', lambda command, **kw: subprocess.CompletedProcess(command, 7))

    def broken_index(outdir):
        raise ValueError('bad inventory')

    monkeypatch.setattr('scripts.run_workflow.render_report_index', broken_index)
    assert run_workflow(['nextflow', 'run', 'main.nf'], tmp_path, 'core') == 7
    summary = json.loads((tmp_path / 'workflow_summary.json').read_text())
    assert summary['index_error'] == 'bad inventory'


@pytest.mark.parametrize('target', [
    'run-test', 'run-analysis-test', 'run-de-test', 'run-cell-type-analysis-test', 'run-integration-benchmark-test',
    'run-cell-type-test', 'run-de-synthetic-test', 'render-cell-type-test', 'split-cell-types-test',
    'check-age-clock-synthetic-test', 'check-synthetic-de-results', 'check-integration-benchmark-test',
])
def test_test_targets_respect_the_requested_output_root(target):
    result = subprocess.run(
        ['make', '-n', target, 'OUTDIR=output/custom-contract-test', 'STUDIES=cima'],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    assert 'output/custom-contract-test' in result.stdout
    assert 'output/test' not in result.stdout
    assert '-resume' not in result.stdout


def test_composed_suite_has_one_nextflow_invocation_and_no_direct_scientific_batches():
    result = subprocess.run(
        ['make', '-n', 'run-all-test', 'OUTDIR=output/custom-contract-test', 'STUDIES=cima'],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    assert result.stdout.count('nextflow run main.nf') == 1
    assert result.stdout.count('docker build -f docker/python.Dockerfile') == 1
    assert '--mode full' in result.stdout
    assert result.stdout.index('nextflow run main.nf') < result.stdout.index('scripts.check_workflow_inventory')
    assert result.stdout.index('ageing-trajectory-reports') < result.stdout.index('scripts.check_workflow_inventory')
    assert '--synthetic-pseudobulk-root /work/output/custom-contract-test/analysis' in result.stdout
    assert 'python scripts/check_workflow_suite.py' in result.stdout
    assert 'render_synthetic_trajectory_report.py' not in result.stdout
    assert 'run-cross-tissue-comparison' not in result.stdout
    assert 'python -m pbmc_pipeline.synthetic_de' not in result.stdout
    assert 'python scripts/profile_top_age_genes.py' not in result.stdout
    assert 'output/test' not in result.stdout
    assert '-resume' not in result.stdout


def test_composed_synthetic_analysis_sends_each_configured_tissue_to_de():
    source = (ROOT / 'main.nf').read_text()
    assert 'settings.tissues.keySet().collect' in source
    assert 'GENERATE_SYNTHETIC_PSEUDOBULK(synthetic_tissue_inputs)' in source
    assert 'de_inputs = GENERATE_SYNTHETIC_PSEUDOBULK.out.pseudobulk' in source
    assert 'def clock_inputs = switches.synthetic_analysis ? de_inputs : pseudobulks' in source
    assert 'AGE_CLOCKS(clock_inputs, config' in source


def test_synthetic_de_test_fans_out_configured_tissues_in_one_nextflow_run():
    result = subprocess.run(
        ['make', '-n', 'run-de-synthetic-test'],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    assert result.stdout.count('nextflow run differential_expression.nf') == 1
    assert '--synthetic_de_test' in result.stdout
    assert 'python -m pbmc_pipeline.synthetic_de' not in result.stdout


def test_multi_tissue_test_invokes_synthetic_de_once():
    result = subprocess.run(
        ['make', '-n', 'run-multi-tissue-test'],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    assert result.stdout.count('nextflow run differential_expression.nf') == 1
    assert 'run-de-synthetic-test OUTDIR="output"' in result.stdout


def test_named_workflow_contract_checks_have_one_make_entrypoint():
    result = subprocess.run(
        ['make', '-n', 'test-workflow', 'CHECKS=modes,preflight'],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    assert 'scripts.run_workflow_tests' in result.stdout
    assert '--checks "modes,preflight"' in result.stdout
    assert 'workflow-test-modes' not in result.stdout


def test_tissue_merge_artifact_prefix_is_applied_after_grouping_studies():
    core = (ROOT / 'workflows/core.nf').read_text()
    assert "def tissue_prefixes = pipeline['tissues'].collectEntries" in core
    assert 'tissuePrefix.call(tissue)' in core
    assert 'groupKey(tissue, expected_shard_count_by_tissue[tissue])' in core
    assert 'tuple(tissue_key.getGroupTarget(), files)' in core
    assert 'inconsistent merge artifact prefixes' not in core


def test_analysis_modules_declare_the_python_container_on_their_processes():
    modules = {
        'gene_profiles.nf': ('COLLECT_PROFILE_DE_CONTEXT', 'SELECT_PROFILE_GENES',
                             'PREPARE_GENE_PROFILE_MODEL', 'FIT_GENE_PROFILE',
                             'RENDER_GENE_PROFILE'),
        'age_clocks.nf': ('LIST_CLOCK_CELL_TYPES', 'FIT_AGE_CLOCK',
                          'RENDER_AGE_CLOCK', 'PUBLISH_AGE_CLOCK', 'AGGREGATE_AGE_CLOCKS'),
        'synthetic_inputs.nf': ('GENERATE_SYNTHETIC_PSEUDOBULK',),
    }
    for filename, process_names in modules.items():
        source = (ROOT / 'modules' / filename).read_text()
        assert 'container params.python_image' in source
        for process_name in process_names:
            assert f'process {process_name} {{' in source


def test_gene_profile_context_is_released_per_tissue_and_flushes_partial_de_groups():
    differential_expression = (ROOT / 'workflows/differential_expression.nf').read_text()
    gene_profiles = (ROOT / 'workflows/gene_profiles.nf').read_text()
    assert '.groupTuple(by: 0, remainder: true)' in differential_expression
    assert 'grouped_de_results.map { tissue, slugs, directories ->' in gene_profiles
    assert 'tuple(tissue, slugs, directories)' in gene_profiles


def test_de_assets_have_one_cell_type_publisher_after_all_artifacts_finish():
    source = (ROOT / 'modules/differential_expression.nf').read_text()
    for process_name in (
        'RUN_CELL_TYPE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION',
        'ANALYSE_CELL_TYPE_DE_DIAGNOSTICS',
        'RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS',
    ):
        body = source.split(f'process {process_name} {{', 1)[1].split('\nprocess ', 1)[0]
        assert 'publishDir' not in body
    publisher = source.split('process PUBLISH_PSEUDOBULK_DIFFERENTIAL_EXPRESSION_ASSETS', 1)[1]
    assert 'path(result_dir, stageAs: \'result\')' in publisher
    assert "path(diagnostic_files, stageAs: 'diagnostics/*'), val(has_report)" in publisher
    assert "path(report_files, stageAs: 'reports/*')" in publisher
    assert 'cp -a result/. ${published_dir}/' in publisher
    assert 'cp -a diagnostics/. ${published_dir}/' in publisher
    assert 'if [ "${has_report}" = "true" ]; then' in publisher
    assert 'cp -a reports/. ${published_dir}/' in publisher
    workflow = (ROOT / 'workflows/differential_expression.nf').read_text()
    assert workflow.index('RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS(') < workflow.index(
        'PUBLISH_PSEUDOBULK_DIFFERENTIAL_EXPRESSION_ASSETS('
    )
    assert 'by: [0, 1], remainder: true' in workflow


def test_verify_does_not_launch_the_separate_workflow_contract_suite():
    result = subprocess.run(
        ['make', '-n', 'verify'], cwd=ROOT, text=True, capture_output=True, check=True,
    )
    assert 'run-de-synthetic-test OUTDIR=output/test TISSUE=brain' not in result.stdout
    assert 'run-all-test OUTDIR="output/test" STUDIES="aida25,cima,terekhova26,fullard26,catching26,mathys23,rohani26"' in result.stdout
    assert 'site-test-workflow OUTDIR="output/test"' in result.stdout
    for check in (
        'check_workflow_modes.py', 'check_configuration_preflight', 'check_workflow_failures',
        'check_main_workflow_failures', 'check_workflow_resume', 'check_shard_workflow',
    ):
        assert check not in result.stdout


def test_partial_workflow_summary_is_not_treated_as_success_in_strict_suite(tmp_path):
    # The public strict validator must reject partial runs even when old artifacts exist.
    (tmp_path / 'workflow_summary.json').write_text(json.dumps({'status': 'partial', 'tasks': [{}]}))
    result = subprocess.run([
        sys.executable, 'scripts/check_workflow_suite.py', '--outdir', str(tmp_path),
        '--cell-types', 'blood-cd14-monocyte', '--methods', 'elastic_net',
    ], cwd=ROOT, capture_output=True, text=True, check=False)
    assert result.returncode != 0
    assert 'Integration workflow is incomplete' in result.stderr


def test_successful_task_with_partial_analysis_marks_the_run_partial(tmp_path):
    workdir = tmp_path / 'task'
    workdir.mkdir()
    (workdir / 'integration_benchmark.json').write_text('{"status":"partial","methods":[]}')
    trace = tmp_path / 'trace.tsv'
    trace.write_text('name\tstatus\texit\tworkdir\n'
                     f'INTEGRATION_BENCHMARK:AGGREGATE_INTEGRATION_METHODS\tCOMPLETED\t0\t{workdir}\n')
    summary = summarize_trace(trace, returncode=0, command=['nextflow', 'run'])
    assert summary['status'] == 'partial'
    assert summary['failed_tasks'] == []
    assert summary['partial_artifacts'][0]['status'] == 'partial'


def test_tissue_scoped_summaries_do_not_look_like_missing_workflow_outputs(tmp_path):
    blood = tmp_path / 'blood-task'
    brain = tmp_path / 'brain-task'
    blood.mkdir()
    brain.mkdir()
    (blood / 'blood').mkdir()
    (blood / 'blood/integration_benchmark.json').write_text('{"status":"complete"}')
    (brain / 'brain').mkdir()
    (brain / 'brain/integration_benchmark.json').write_text('{"status":"complete"}')
    (blood / 'cell_type_manifest_blood.json').write_text('{"status":"complete"}')
    (brain / 'cell_type_manifest_brain.json').write_text('{"status":"complete"}')
    trace = tmp_path / 'trace.tsv'
    trace.write_text(
        'name\tstatus\texit\tworkdir\n'
        f'INTEGRATION_BENCHMARK:AGGREGATE_INTEGRATION_METHODS (aggregate blood integration benchmark methods)\tCOMPLETED\t0\t{blood}\n'
        f'INTEGRATION_BENCHMARK:AGGREGATE_INTEGRATION_METHODS (aggregate brain integration benchmark methods)\tCOMPLETED\t0\t{brain}\n'
        f'CELL_TYPE_ANALYSIS:WRITE_CELL_TYPE_MANIFEST (cell-type analysis manifest)\tCOMPLETED\t0\t{blood}\n'
        f'CELL_TYPE_ANALYSIS:WRITE_CELL_TYPE_MANIFEST (cell-type analysis manifest)\tCOMPLETED\t0\t{brain}\n'
    )
    summary = summarize_trace(trace, returncode=0, command=['nextflow', 'run'])
    assert summary['status'] == 'complete'
    assert summary['partial_artifacts'] == []


@pytest.mark.parametrize('contents', [None, '{invalid', '[]'])
def test_unreadable_application_summary_cannot_make_a_run_complete(tmp_path, contents):
    workdir = tmp_path / 'task'
    workdir.mkdir()
    if contents is not None:
        (workdir / 'cell_type_manifest_blood.json').write_text(contents)
    trace = tmp_path / 'trace.tsv'
    trace.write_text('name\tstatus\texit\tworkdir\n'
                     f'CELL_TYPE_ANALYSIS:WRITE_CELL_TYPE_MANIFEST\tCOMPLETED\t0\t{workdir}\n')
    summary = summarize_trace(trace, returncode=0, command=['nextflow', 'run'])
    assert summary['status'] == 'partial'
    assert summary['partial_artifacts'][0]['status'] == 'error'


def test_ineligible_clock_task_retains_cohort_provenance(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from pbmc_pipeline.age_clock import ClockEligibilityError
    from scripts.clock_task import fit

    captured = {}

    def ineligible(input_path, config_path, external, **kwargs):
        captured.update(external=external, methods=kwargs['method_names'])
        raise ClockEligibilityError('No eligible external samples')

    monkeypatch.setattr('scripts.clock_task.fit_age_clocks', ineligible)
    args = SimpleNamespace(
        input=tmp_path/'input.h5ad', config=tmp_path/'pipeline.json', cell_type='CD14 monocyte',
        slug='cd14-monocyte', input_identity='source/pseudobulk.h5ad', external_studies='a, b',
        alphas='0.1', l1_ratios='0.5', methods='elastic_net, rank_elastic_net',
        calibration_samples=10, calibration_seed=42, n_jobs=1, status=tmp_path/'status.json',
    )
    fit(args)
    record = json.loads(args.status.read_text())
    assert record['status'] == 'ineligible'
    assert record['input'] == 'source/pseudobulk.h5ad'
    assert record['external_studies'] == ['a', 'b']
    assert captured == {'external': ['a', 'b'], 'methods': ['elastic_net', 'rank_elastic_net']}


def test_clock_aggregate_keeps_provenance_when_every_type_is_ineligible(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from scripts.clock_task import aggregate

    status_dir = tmp_path/'statuses'
    status_dir.mkdir()
    (status_dir/'type.json').write_text(json.dumps({
        'cell_type': 'CD14 monocyte', 'status': 'ineligible',
        'input': 'source/pseudobulk.h5ad', 'external_studies': ['external'],
        'message': 'No eligible external samples',
    }))
    expected = tmp_path/'expected.json'
    expected.write_text('["CD14 monocyte"]')
    monkeypatch.setattr('scripts.clock_task.aggregate_cross_type_clocks', lambda *a, **kw: {'methods': []})
    args = SimpleNamespace(input_root=tmp_path/'types', status_dir=status_dir, expected=expected,
                           existing=False, template=None, output=tmp_path/'summary.json')
    aggregate(args)
    summary = json.loads(args.output.read_text())
    assert summary['status'] == 'partial'
    assert summary['input'] == 'source/pseudobulk.h5ad'
    assert summary['external_studies'] == ['external']
    assert summary['timestamp_utc']
    assert len(summary['eligibility_skipped_cell_types']) == 1
    assert summary['failed_cell_types'] == []


def test_partial_clock_method_failure_keeps_successful_type_in_aggregate(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from scripts.clock_task import aggregate

    status_dir = tmp_path / 'statuses'
    status_dir.mkdir()
    (status_dir / 'type.json').write_text(json.dumps({
        'cell_type': 'Astro', 'status': 'partial', 'failed_methods': [{'method': 'rank_elastic_net'}],
        'skipped_methods': [{'method': 'age_aware_study_offset_elastic_net', 'reason': 'too few samples'}],
    }))
    expected = tmp_path / 'expected.json'
    expected.write_text('["Astro"]')
    seen = {}
    def aggregate_stub(_root, cell_types):
        seen['cell_types'] = cell_types
        return {'methods': []}
    monkeypatch.setattr('scripts.clock_task.aggregate_cross_type_clocks', aggregate_stub)
    args = SimpleNamespace(input_root=tmp_path / 'types', status_dir=status_dir, expected=expected,
                           existing=False, template=None, output=tmp_path / 'summary.json')
    aggregate(args)
    summary = json.loads(args.output.read_text())
    assert seen['cell_types'] == ['Astro']
    assert summary['status'] == 'partial'
    assert summary['failed_cell_types'][0]['failed_methods'][0]['method'] == 'rank_elastic_net'
    assert summary['method_skips'][0]['skipped_methods'][0]['reason'] == 'too few samples'


def test_clock_task_publishes_successes_and_records_method_failure(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from scripts.clock_task import fit

    manifest = {'status': 'partial', 'skipped_methods': [],
                'failed_methods': [{'method': 'rank_elastic_net', 'message': 'failed'}]}
    monkeypatch.setattr('scripts.clock_task.fit_age_clocks', lambda *args, **kwargs: SimpleNamespace(manifest=manifest))
    published = []
    monkeypatch.setattr('scripts.clock_task.publish_age_clock_fit', lambda *args, **kwargs: published.append(True))
    args = SimpleNamespace(input=tmp_path / 'input', config=tmp_path / 'config', output_dir=tmp_path,
                           cell_type='Astro', slug='brain-astro', input_identity='brain.h5ad',
                           external_studies='rohani26', alphas='0.1', l1_ratios='0.5', methods='',
                           calibration_samples=10, calibration_seed=42, n_jobs=1, status=tmp_path / 'status.json')
    fit(args)
    record = json.loads(args.status.read_text())
    assert published == [True]
    assert record['status'] == 'partial'
    assert record['failed_methods'][0]['method'] == 'rank_elastic_net'


@pytest.mark.parametrize(('target', 'mode', 'extra'), [
    ('run', 'harmonization', []),
    ('run-test', 'harmonization', []),
    ('run-all', 'full', []),
    ('run-all-test', 'full', []),
    ('run-analysis', 'analysis', ['RUN_BENCHMARK=true']),
    ('run-analysis-test', 'analysis', []),
])
def test_make_routes_modes_to_the_shared_main_entry(target, mode, extra):
    result = subprocess.run(
        ['make', '-n', target, 'OUTDIR=output/custom-contract-test', 'STUDIES=cima', *extra],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    invocation = next(line for line in result.stdout.splitlines() if 'nextflow run main.nf' in line)
    assert f'--mode {mode}' in invocation
    if mode == 'analysis':
        assert '--merged_input' not in invocation
        assert '--pseudobulk_input' not in invocation
        assert '--tissue' not in invocation
    assert ('-resume' in result.stdout) == (not target.endswith('-test'))


@pytest.mark.parametrize('target', ['run-analysis', 'run-analysis-test'])
def test_analysis_make_does_not_expose_a_tissue_selector(target):
    result = subprocess.run(
        ['make', '-n', target, 'OUTDIR=output/brain-contract'],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    invocation = next(line for line in result.stdout.splitlines() if 'nextflow run main.nf' in line)
    assert '--merged_input' not in invocation
    assert '--pseudobulk_input' not in invocation
    assert '--tissue' not in invocation


def test_full_make_run_allows_explicit_benchmark_opt_out():
    result = subprocess.run(
        ['make', '-n', 'run-all', 'RUN_BENCHMARK=false', 'NF_PROFILE=standard'],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    assert '--run_benchmark "false"' in result.stdout


def test_verify_keeps_composed_and_site_workflow_outputs_under_test_directory():
    result = subprocess.run(
        ["make", "-n", "verify", "OUTDIR=output/contract"],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    assert 'make run-all-test OUTDIR="output/test"' in result.stdout
    assert 'make site-test-workflow OUTDIR="output/test"' in result.stdout


def test_standalone_benchmark_discovers_available_tissues():
    result = subprocess.run(
        ['make', '-n', 'run-integration-benchmark', 'OUTDIR=output/brain-benchmark'],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    invocation = next(line for line in result.stdout.splitlines() if 'nextflow run integration_benchmark.nf' in line)
    assert '--merged_input' not in invocation
    assert '--tissue' not in invocation


def test_cross_tissue_report_receives_discovered_merge_inputs():
    result = subprocess.run(
        ['make', '-n', 'run-cross-tissue-comparison', 'OUTDIR=output/contract',
         'CROSS_TISSUE_PSEUDOBULK_INPUTS=output/contract/harmonization/merged/blood_pseudobulk_merged.h5ad output/contract/harmonization/merged/brain_pseudobulk_merged.h5ad'],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    assert '--pseudobulk-input /work/output/contract/harmonization/merged/blood_pseudobulk_merged.h5ad' in result.stdout
    assert '--pseudobulk-input /work/output/contract/harmonization/merged/brain_pseudobulk_merged.h5ad' in result.stdout
    assert result.stdout.count('--pseudobulk-input') == 2
    assert 'ageing-trajectory-reports' in result.stdout
    assert '--output-root /work/output/contract/analysis' in result.stdout
    assert 'scripts/render_report_index.py --outdir "output/contract"' in result.stdout
    assert 'report_status=$?' in result.stdout
    assert result.stdout.index('ageing-trajectory-reports') < result.stdout.index('scripts/render_report_index.py')
    assert 'if [ $report_status -ne 0 ]; then exit $report_status; fi' in result.stdout


def test_run_all_refreshes_trajectory_reports_after_new_merges_exist():
    result = subprocess.run(
        ['make', '-n', 'run-all', 'OUTDIR=output/contract', 'STUDIES=fullard26,catching26'],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    invocation = result.stdout.index('nextflow run main.nf')
    trajectory = result.stdout.index('run-trajectory-reports OUTDIR="output/contract"')
    assert invocation < trajectory


def test_de_discovers_available_tissue_merges():
    result = subprocess.run(
        ['make', '-n', 'run-de', 'OUTDIR=output/contract'],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    invocation = next(line for line in result.stdout.splitlines() if 'nextflow run differential_expression.nf' in line)
    assert '--tissues' not in invocation
    assert '--pseudobulk_input' not in result.stdout


def test_legacy_make_tissue_variable_does_not_select_tissue():
    result = subprocess.run(
        ['make', '-n', 'run-de', 'TISSUE=brain', 'OUTDIR=output/contract'],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    invocation = next(line for line in result.stdout.splitlines() if 'nextflow run differential_expression.nf' in line)
    assert '--tissues' not in invocation


def test_de_has_no_tissue_selection_argument():
    result = subprocess.run(
        ['make', '-n', 'run-de', 'TISSUE=brain', 'TISSUES=blood,brain', 'OUTDIR=output/contract'],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    invocation = next(line for line in result.stdout.splitlines() if 'nextflow run differential_expression.nf' in line)
    assert '--tissues' not in invocation


def test_local_checks_share_the_locked_venv_and_forward_pytest_selection():
    result = subprocess.run(
        ['make', '-n', 'lint-local', 'test-unit-local', 'PYTEST_ARGS=tests/test_shards.py -k overlap'],
        cwd=ROOT, text=True, capture_output=True, check=True,
    )
    assert 'docker ' not in result.stdout
    assert '.venv/bin/python -m ruff check src scripts tests' in result.stdout
    assert '.venv/bin/python -m ruff check --select F821 reports' in result.stdout
    assert '.venv/bin/python -m pytest -q tests/test_shards.py -k overlap' in result.stdout
