from __future__ import annotations

import json

from scripts.check_workflow_suite import selected_benchmark_tissues


def test_workflow_suite_checks_only_benchmark_tissues_in_current_run_manifest(tmp_path):
    outdir = tmp_path / 'output'
    outdir.mkdir()
    (outdir / 'run_manifest.json').write_text(json.dumps({
        'study_shards': [
            {'study': 'aida25', 'tissue': 'blood'},
            {'study': 'cima', 'tissue': 'blood'},
        ],
    }))
    pipeline = tmp_path / 'pipeline.json'
    pipeline.write_text(json.dumps({
        'integration_benchmark': {'tissues': {'blood': {}, 'brain': {}}},
    }))
    # Stale brain outputs from an earlier all-tissue run must not become
    # requirements for this blood-only run.
    assert selected_benchmark_tissues(outdir, pipeline) == ['blood']


def test_workflow_suite_ignores_selected_tissues_without_benchmark_config(tmp_path):
    outdir = tmp_path / 'output'
    outdir.mkdir()
    (outdir / 'run_manifest.json').write_text(json.dumps({
        'study_shards': [{'study': 'other', 'tissue': 'muscle'}],
    }))
    pipeline = tmp_path / 'pipeline.json'
    pipeline.write_text(json.dumps({
        'integration_benchmark': {'tissues': {'blood': {}, 'brain': {}}},
    }))
    assert selected_benchmark_tissues(outdir, pipeline) == []
