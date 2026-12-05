"""Validate every configured shard of one study without annotation."""
from __future__ import annotations

import argparse
import copy
from pathlib import Path

from .config import load_configuration
from .harmonize import harmonize_study
from .preparation import prepare_study
from .reference_harmonize import reference_schema
from .shards import validate_feature_universes, validate_shard_metadata


def validate_study(root: Path, study_id: str, output_dir: Path, *, test: bool) -> list[dict]:
    pipeline, document, schema = load_configuration(root, Path('config/pipeline.json'))
    study = copy.deepcopy(document['studies'][study_id])
    reference_name = study['annotation'].get('reference', 'blood')
    reference = pipeline['annotation_references'][reference_name]
    if reference['kind'] == 'train':
        schema = reference_schema(schema)
        study['annotation']['trained_model'] = 'not_run'
        pipeline = copy.deepcopy(pipeline)
        pipeline['processing']['exclude_vdj_regex'] = r'(?!)'
    shards = study.get('shards') or [{'id': 'single', 'input': study['input'],
                                      'test_input': study['test_input']}]
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata = {}
    expressions = {}
    entries = []
    for shard in shards:
        part = f"{study_id}__{shard['id']}" if study.get('shards') else study_id
        suffix = '.test' if test else ''
        expression = root / pipeline['test_input_root'] / shard['test_input'] if test else root / shard['input']
        prepared = output_dir / f'{part}{suffix}.cells.csv.gz'
        prepare_study(root, study_id, study, schema, expression, prepared,
                      output_dir / f'{part}{suffix}.prepare.json',
                      output_dir / f'{part}{suffix}.source_obs.csv.gz')
        metadata[shard['id']] = prepared
        expressions[shard['id']] = expression
        entries.append((part, expression, prepared))
    validate_shard_metadata(study_id, metadata)
    validate_feature_universes(study_id, expressions, study.get('features', {}), study['counts_source'])
    results = []
    for part, expression, prepared in entries:
        suffix = '.test' if test else ''
        results.append(harmonize_study(root, study_id, study, pipeline, schema, validate_only=True,
                                       input_path=expression, prepared_obs_path=prepared,
                                       report_path=output_dir / f'{part}{suffix}.json'))
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project-root', type=Path, default=Path.cwd())
    parser.add_argument('--study', required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--test', action='store_true')
    args = parser.parse_args()
    results = validate_study(args.project_root.resolve(), args.study, args.output_dir, test=args.test)
    print(f'Validated {len(results)} shard(s) for {args.study}')


if __name__ == '__main__':
    main()
