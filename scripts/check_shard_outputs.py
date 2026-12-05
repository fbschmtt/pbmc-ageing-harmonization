"""Validate the current run's per-shard published artifacts."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import anndata as ad


def _same_file(current: Path, published: Path) -> bool:
    if not current.is_file() or not published.is_file():
        return False
    with current.open('rb') as left, published.open('rb') as right:
        return hashlib.file_digest(left, 'sha256').digest() == hashlib.file_digest(right, 'sha256').digest()


def check_shard_outputs(outdir: Path, config: Path, *, require_reports: bool = True) -> int:
    manifest_path = outdir / 'run_manifest.json'
    manifest = json.loads(manifest_path.read_text())
    summary = json.loads((outdir / 'workflow_summary.json').read_text())
    if summary.get('status') != 'complete' or summary.get('exitcode') != 0:
        raise ValueError('Current workflow did not complete successfully')
    digest = hashlib.sha256(config.read_bytes()).hexdigest()
    if manifest.get('configuration', {}).get('sha256') != digest:
        raise ValueError('Run manifest does not match the current configuration')
    shards = manifest.get('study_shards')
    if not isinstance(shards, list) or not shards:
        raise ValueError('Run manifest contains no study shards')
    for study in {item['study'] for item in shards}:
        tasks = [task for task in summary.get('tasks', [])
                 if task.get('name', '').split(' (', 1)[0].split(':')[-1] == 'VALIDATE_SHARDS'
                 and task.get('name', '').endswith(f' ({study})')]
        if (len(tasks) != 1 or tasks[0].get('status') not in {'COMPLETED', 'CACHED'}
                or str(tasks[0].get('exit')) != '0'
                or (Path(tasks[0]['workdir']) / '.exitcode').read_text().strip() != '0'):
            raise ValueError(f'Missing successful shard validation for {study}')
    seen = set()
    for shard in shards:
        artifact, study = shard['artifact_id'], shard['study']
        if artifact in seen:
            raise ValueError(f'Duplicate shard artifact: {artifact}')
        seen.add(artifact)
        current_tasks = {}
        for process, tag in (('PREPARE_CELLS', artifact), ('INGEST_STUDY_SHARDS', study),
                             *([('RENDER_STUDY_QC_SHARDS', study)] if require_reports else [])):
            matches = [task for task in summary.get('tasks', [])
                       if task.get('name', '').split(' (', 1)[0].split(':')[-1] == process
                       and task.get('name', '').endswith(f' ({tag})')]
            if len(matches) != 1 or matches[0].get('status') not in {'COMPLETED', 'CACHED'}:
                raise ValueError(f'Missing current task for {artifact}: {process} ({tag})')
            task = matches[0]
            if str(task.get('exit')) != '0' or (Path(task['workdir']) / '.exitcode').read_text().strip() != '0':
                raise ValueError(f'Unsuccessful current task for {artifact}: {task["name"]}')
            current_tasks[process] = Path(task['workdir'])
        base = outdir / 'harmonization'
        h5ad = base / 'harmonized' / f'{artifact}.h5ad'
        bulk = base / 'pseudobulk' / f'{artifact}.pseudobulk.h5ad'
        report_path = base / 'provenance' / f'{artifact}.json'
        bulk_report = base / 'provenance' / f'{artifact}.pseudobulk.json'
        prep = base / 'prepared' / f'{artifact}.cells.csv.gz'
        prep_report = base / 'prepared' / f'{artifact}.prepare.json'
        source = base / 'prepared' / f'{artifact}.source_obs.csv.gz'
        qc = base / 'harmonization_qc' / artifact / 'report.html'
        qc_assets = base / 'harmonization_qc' / artifact / 'qc-assets.json'
        for path in (h5ad, bulk, report_path, bulk_report, prep, prep_report, source,
                     *([qc, qc_assets] if require_reports else [])):
            if not path.is_file():
                raise ValueError(f'Missing shard artifact: {path}')
        prepare_work = current_tasks['PREPARE_CELLS']
        ingest_work = current_tasks['INGEST_STUDY_SHARDS']
        current_files = [(prepare_work / prep.name, prep), (prepare_work / source.name, source),
                         (prepare_work / prep_report.name, prep_report),
                         (ingest_work / 'harmonized' / h5ad.name, h5ad),
                         (ingest_work / 'provenance' / 'harmonized' / report_path.name, report_path),
                         (ingest_work / 'pseudobulk' / bulk.name, bulk),
                         (ingest_work / 'provenance' / 'pseudobulk' / bulk_report.name, bulk_report)]
        if require_reports:
            qc_work = current_tasks['RENDER_STUDY_QC_SHARDS']
            current_files.extend([
                (qc_work / 'qc' / artifact / 'report.html', qc),
                (qc_work / 'qc' / artifact / 'qc-assets.json', qc_assets),
            ])
        for current, published in current_files:
            if not _same_file(current, published):
                raise ValueError(f'Stale or missing current shard artifact: {published}')
        report = json.loads(report_path.read_text())
        if report.get('status') != 'complete' or report.get('study') != study:
            raise ValueError(f'Invalid shard report: {report_path}')
        if not shard.get('converted') and Path(report.get('input', '')).name != Path(shard.get('input', '')).name:
            raise ValueError(f'Stale source input for {artifact}')
        data = ad.read_h5ad(h5ad, backed='r')
        aggregated = ad.read_h5ad(bulk, backed='r')
        try:
            if (data.n_obs != report.get('n_cells') or data.n_obs == 0
                    or set(data.obs['study'].astype(str)) != {study}
                    or int(aggregated.obs['n_cells'].sum()) != data.n_obs):
                raise ValueError(f'Invalid cell coverage for {artifact}')
            column = 'harmonized_celltype'
            if data.obs[column].isna().any():
                raise ValueError(f'Missing annotation for {artifact}')
            provenance = report.get('provenance', {})
            if provenance.get('model_sha256'):
                reference = provenance.get('reference')
                model = base / 'reference' / f'{reference}.pkl'
                if not model.is_file():
                    raise ValueError(f'Missing reference model: {model}')
                with model.open('rb') as handle:
                    model_hash = hashlib.file_digest(handle, 'sha256').hexdigest()
                if model_hash != report.get('provenance', {}).get('model_sha256'):
                    raise ValueError(f'Stale reference model for {artifact}')
        finally:
            data.file.close()
            aggregated.file.close()
    return len(shards)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--outdir', required=True, type=Path)
    parser.add_argument('--config', default=Path('config/pipeline.json'), type=Path)
    parser.add_argument('--allow-missing-reports', action='store_true')
    args = parser.parse_args()
    count = check_shard_outputs(args.outdir, args.config, require_reports=not args.allow_missing_reports)
    print(f'Validated {count} published study shards')


if __name__ == '__main__':
    main()
