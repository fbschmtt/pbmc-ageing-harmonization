import hashlib
import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scripts.check_shard_outputs import check_shard_outputs


def test_validator_rejects_missing_or_stale_shard_artifacts(tmp_path):
    import shutil

    config = tmp_path / 'pipeline.json'
    config.write_text('{}')
    manifest = {'configuration': {'sha256': hashlib.sha256(config.read_bytes()).hexdigest()},
                'study_shards': [{'study': 'fullard26', 'shard': 'h', 'artifact_id': 'fullard26__h',
                                  'input': 'source.h5ad', 'converted': False}]}
    (tmp_path / 'run_manifest.json').write_text(json.dumps(manifest))
    tasks = []
    for name in ('PREPARE_CELLS', 'INGEST_STUDY_SHARDS', 'RENDER_STUDY_QC_SHARDS', 'VALIDATE_SHARDS'):
        work = tmp_path / 'work' / name
        work.mkdir(parents=True)
        (work / '.exitcode').write_text('0')
        tag = 'fullard26' if name != 'PREPARE_CELLS' else 'fullard26__h'
        tasks.append({'name': f'CORE:{name} ({tag})', 'status': 'COMPLETED',
                      'exit': '0', 'workdir': str(work)})
    (tmp_path / 'workflow_summary.json').write_text(json.dumps(
        {'status': 'complete', 'exitcode': 0, 'tasks': tasks}))
    root = tmp_path / 'harmonization'
    for folder in ('harmonized', 'pseudobulk', 'provenance', 'prepared', 'reference',
                   'harmonization_qc/fullard26__h'):
        (root / folder).mkdir(parents=True, exist_ok=True)
    model = root / 'reference/brain.pkl'
    model.write_bytes(b'model')
    report = {'status': 'complete', 'study': 'fullard26', 'n_cells': 1, 'input': '/inputs/source.h5ad',
              'provenance': {'reference': 'brain', 'model_sha256': hashlib.sha256(b'model').hexdigest()}}
    (root / 'provenance/fullard26__h.json').write_text(json.dumps(report))
    (root / 'provenance/fullard26__h.pseudobulk.json').write_text('{}')
    for suffix in ('cells.csv.gz', 'source_obs.csv.gz', 'prepare.json'):
        (root / 'prepared' / f'fullard26__h.{suffix}').write_text('fixture')
    qc = root / 'harmonization_qc/fullard26__h/report.html'
    qc.write_text('report')
    (qc.parent / 'qc-assets.json').write_text('{"schemaVersion":1,"assets":[]}')
    ad.AnnData(X=np.ones((1, 1)), obs=pd.DataFrame({'study': ['fullard26'],
              'harmonized_celltype': ['Micro']}, index=['cell'])).write_h5ad(root / 'harmonized/fullard26__h.h5ad')
    ad.AnnData(X=np.ones((1, 1)), obs=pd.DataFrame({'n_cells': [1]}, index=['bulk'])).write_h5ad(
        root / 'pseudobulk/fullard26__h.pseudobulk.h5ad')
    ingest_work = tmp_path / 'work/INGEST_STUDY_SHARDS'
    for folder in ('harmonized', 'pseudobulk', 'provenance/harmonized', 'provenance/pseudobulk', 'qc'):
        (ingest_work / folder).mkdir(parents=True, exist_ok=True)
    for folder, files in {
        'PREPARE_CELLS': [root / 'prepared' / f'fullard26__h.{suffix}'
                          for suffix in ('cells.csv.gz', 'source_obs.csv.gz', 'prepare.json')],
    }.items():
        for path in files:
            shutil.copyfile(path, tmp_path / 'work' / folder / path.name)
    for path in (root / 'harmonized/fullard26__h.h5ad', root / 'pseudobulk/fullard26__h.pseudobulk.h5ad'):
        shutil.copyfile(path, ingest_work / path.parent.name / path.name)
    shutil.copyfile(root / 'provenance/fullard26__h.json', ingest_work / 'provenance/harmonized/fullard26__h.json')
    shutil.copyfile(root / 'provenance/fullard26__h.pseudobulk.json',
                    ingest_work / 'provenance/pseudobulk/fullard26__h.pseudobulk.json')
    qc_work = tmp_path / 'work/RENDER_STUDY_QC_SHARDS'
    (qc_work / 'qc/fullard26__h').mkdir(parents=True)
    shutil.copyfile(qc, qc_work / 'qc/fullard26__h/report.html')
    shutil.copyfile(qc.parent / 'qc-assets.json', qc_work / 'qc/fullard26__h/qc-assets.json')
    assert check_shard_outputs(tmp_path, config) == 1
    summary_path = tmp_path / 'workflow_summary.json'
    summary = json.loads(summary_path.read_text())
    summary['tasks'] = [task for task in summary['tasks'] if 'VALIDATE_SHARDS' not in task['name']]
    summary_path.write_text(json.dumps(summary))
    with pytest.raises(ValueError, match='Missing successful shard validation'):
        check_shard_outputs(tmp_path, config)
    summary['tasks'] = tasks
    summary_path.write_text(json.dumps(summary))
    qc.unlink()
    with pytest.raises(ValueError, match='Missing shard artifact'):
        check_shard_outputs(tmp_path, config)
    qc.write_text('report')
    model.write_bytes(b'changed')
    with pytest.raises(ValueError, match='Stale reference model'):
        check_shard_outputs(tmp_path, config)
