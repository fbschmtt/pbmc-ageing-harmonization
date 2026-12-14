import pandas as pd
import pytest

from pbmc_pipeline.shards import ShardValidationError, validate_shard_metadata


def write(path, cells, samples, study='study', subjects=None):
    if subjects is None:
        subjects = samples
    pd.DataFrame({'cell_id': cells, 'sample': samples, 'subject': subjects,
                  'study': study}).to_csv(path, index=False)
    return path


def test_disjoint_samples_and_distinct_cells_are_accepted(tmp_path):
    first = write(tmp_path / 'a.csv', ['a1', 'a2'], ['s1', 's1'])
    second = write(tmp_path / 'b.csv', ['b1'], ['s2'])
    report = validate_shard_metadata('study', {'a': first, 'b': second})
    assert report['status'] == 'complete'
    assert [item['samples'] for item in report['shards']] == [1, 1]


def test_overlapping_samples_fail_with_shard_names(tmp_path):
    first = write(tmp_path / 'a.csv', ['a1'], ['same'])
    second = write(tmp_path / 'b.csv', ['b1'], ['same'])
    with pytest.raises(ShardValidationError, match=r'overlapping sample.*same \(a, b\)'):
        validate_shard_metadata('study', {'a': first, 'b': second})


def test_overlapping_cells_fail_even_when_samples_differ(tmp_path):
    first = write(tmp_path / 'a.csv', ['cell'], ['s1'])
    second = write(tmp_path / 'b.csv', ['cell'], ['s2'])
    with pytest.raises(ShardValidationError, match='overlapping cell_id'):
        validate_shard_metadata('study', {'a': first, 'b': second})


def test_one_subject_cannot_be_split_across_shards_as_distinct_samples(tmp_path):
    first = write(tmp_path / 'a.csv', ['c1'], ['sample1'])
    second = write(tmp_path / 'b.csv', ['c2'], ['sample2'])
    for path in (first, second):
        frame = pd.read_csv(path)
        frame['subject'] = 'same_donor'
        frame.to_csv(path, index=False)
    with pytest.raises(ShardValidationError, match=r'overlapping subject.*same_donor \(a, b\)'):
        validate_shard_metadata('study', {'a': first, 'b': second})


def test_gene_availability_supports_same_study_shards_but_rejects_mismatches():
    import anndata as ad
    import numpy as np

    from pbmc_pipeline.merge import _annotate_gene_availability

    def part(genes):
        return ad.AnnData(X=np.ones((1, len(genes))),
                          obs=pd.DataFrame({'study': ['study']}, index=['sample']),
                          var=pd.DataFrame(index=genes))

    merged = part(['A', 'B'])
    _annotate_gene_availability(merged, [part(['A', 'B']), part(['B', 'A'])])
    assert merged.var['n_studies_with_gene'].tolist() == [1, 1]
    assert not merged.var['has_synthetic_zeros'].any()
    with pytest.raises(ValueError, match='incompatible gene universes'):
        _annotate_gene_availability(merged, [part(['A', 'B']), part(['A', 'C'])])


def test_registry_requires_unique_shards_and_declared_inputs():
    import json
    from pathlib import Path

    from pbmc_pipeline.config import ConfigurationError, validate_configuration

    root = Path(__file__).resolve().parents[1]
    pipeline = json.loads((root / 'config/pipeline.json').read_text())
    studies = json.loads((root / 'config/studies.json').read_text())
    schema = json.loads((root / 'config/harmonized_obs_schema.json').read_text())
    inputs = json.loads((root / 'config/input_sources.json').read_text())
    study = studies['studies']['onek1k']
    study['shards'] = [{'id': 'first', 'input': study['input'], 'test_input': study['test_input']},
                       {'id': 'second', 'input': 'input_data/onek1k/second.h5ad',
                        'test_input': 'onek1k_second.h5ad'}]
    with pytest.raises(ConfigurationError, match='shard inputs absent'):
        validate_configuration(pipeline, studies, schema, inputs)
    inputs['artifacts'].append({'id': 'onek_second', 'studies': ['onek1k'],
                                'path': 'input_data/onek1k/second.h5ad'})
    validate_configuration(pipeline, studies, schema, inputs)
    study['shards'][1]['id'] = 'first'
    with pytest.raises(ConfigurationError, match='shard IDs must be unique'):
        validate_configuration(pipeline, studies, schema, inputs)


def test_feature_preflight_compares_repaired_gene_sets_without_expression_reads(tmp_path):
    import anndata as ad
    import numpy as np

    from pbmc_pipeline.shards import validate_feature_universes

    paths = {}
    for key, names in [('a', ['A', 'B', 'B']), ('b', ['B', 'A', 'B']), ('c', ['A', 'C', 'C'])]:
        path = tmp_path / f'{key}.h5ad'
        ad.AnnData(X=np.ones((1, 3)), var=pd.DataFrame({'symbol': names},
                                                     index=['g1', 'g2', 'g3'])).write_h5ad(path)
        paths[key] = path
    features = {'source_column': 'symbol', 'duplicate_policy': 'sum'}
    validate_feature_universes('study', {'a': paths['a'], 'b': paths['b']}, features, 'X')
    with pytest.raises(ShardValidationError, match='incompatible gene universes'):
        validate_feature_universes('study', {'a': paths['a'], 'c': paths['c']}, features, 'X')


def test_shards_preserve_literal_identifiers_and_reject_empty_ids(tmp_path, literal_ids):
    path = write(tmp_path / 'a.csv', literal_ids, literal_ids)
    assert validate_shard_metadata('study', {'a': path})['shards'][0]['samples'] == 3
    write(path, ['a'], [''])
    with pytest.raises(ShardValidationError, match='missing identity|blank sample'):
        validate_shard_metadata('study', {'a': path})
