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
