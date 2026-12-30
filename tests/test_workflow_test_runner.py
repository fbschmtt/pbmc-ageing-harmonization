from __future__ import annotations

import sys

from scripts.run_workflow_tests import run_checks


def test_workflow_test_runner_dispatches_only_named_checks(monkeypatch):
    commands = []
    monkeypatch.setattr(
        'scripts.run_workflow_tests.subprocess.run',
        lambda command, **kwargs: commands.append(command),
    )

    run_checks(['modes', 'preflight'], 'nextflow')

    assert commands == [
        [sys.executable, 'scripts/check_workflow_modes.py', '--nextflow', 'nextflow'],
        [sys.executable, '-m', 'scripts.check_configuration_preflight', '--nextflow', 'nextflow'],
    ]


def test_workflow_test_runner_exposes_multi_tissue_dispatch_check(monkeypatch):
    commands = []
    monkeypatch.setattr(
        'scripts.run_workflow_tests.subprocess.run',
        lambda command, **kwargs: commands.append(command),
    )

    run_checks(['tissues'], 'nextflow')

    assert commands[0][0:3] == ['nextflow', 'run', 'tests/workflows/tissue_cell_type_dispatch.nf']
    assert commands[0][commands[0].index('-profile') + 1] == 'standard'
    assert commands[1] == [sys.executable, 'scripts/check_tissue_dispatch.py', '--outdir', commands[0][commands[0].index('--outdir') + 1]]


def test_main_checks_are_independently_selectable_and_in_default_suite(monkeypatch):
    from scripts.run_workflow_tests import CHECK_NAMES

    groups = ['main-failures', 'main-handoffs', 'main-selection', 'main-benchmark']
    assert set(groups) <= set(CHECK_NAMES)
    calls = []
    monkeypatch.setattr('scripts.run_workflow_tests.subprocess.run',
                        lambda command, **kwargs: calls.append(command))
    run_checks(groups, 'custom-nextflow')
    assert calls == [
        [sys.executable, '-m', 'scripts.check_main_workflow_failures',
         '--nextflow', 'custom-nextflow', '--group', group]
        for group in groups
    ]


def test_stub_fixtures_isolate_references_and_merges(tmp_path):
    import json

    from scripts.workflow_test_support import prepare_project, stage_merges

    project = tmp_path / 'project'
    tissues = ('blood', 'brain')
    settings = prepare_project(project, tissues, manifest_writer=True)
    studies = json.loads((project / settings['studies_config']).read_text())['studies']
    assert {row['tissue'] for row in studies.values()} == set(tissues)
    assert (project / 'src/pbmc_pipeline/cell_type_manifest.py').is_file()
    stage_merges(tmp_path / 'complete', tissues, references=('brain',))
    stage_merges(tmp_path / 'missing', tissues)
    assert (tmp_path / 'complete/harmonization/reference/brain.pkl').is_file()
    assert not (tmp_path / 'missing/harmonization/reference/brain.pkl').exists()
    for tissue in tissues:
        for kind in ('single_cell', 'pseudobulk'):
            assert (tmp_path / f'missing/harmonization/merged/{tissue}_{kind}_merged.h5ad').is_file()


def test_profile_count_routing_check_is_selectable(monkeypatch):
    calls = []
    monkeypatch.setattr('scripts.run_workflow_tests.subprocess.run',
                        lambda command, **kwargs: calls.append(command))
    run_checks(['profile-count'], 'custom-nextflow')
    assert calls == [[sys.executable, '-m', 'scripts.check_top_age_count',
                      '--nextflow', 'custom-nextflow']]
