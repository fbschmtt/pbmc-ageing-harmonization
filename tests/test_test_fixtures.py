import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from pbmc_pipeline.test_fixtures import create_h5ad_fixture, select_fixture_indices


def test_reference_fixture_preserves_all_labels_and_is_deterministic():
    obs = pd.DataFrame({'label': ['common'] * 80 + ['rare'] * 2 + ['other'] * 18})
    first = select_fixture_indices(obs, 10, 42, 'label')
    assert np.array_equal(first, select_fixture_indices(obs, 10, 42, 'label'))
    assert set(obs.iloc[first]['label']) == {'common', 'rare', 'other'}
    assert len(set(first)) == 10
    with pytest.raises(ValueError, match='smaller than'):
        select_fixture_indices(obs, 2, 42, 'label')


def test_fixture_retains_counts_and_observations_and_does_not_overwrite(tmp_path):
    source = tmp_path / 'input.h5ad'
    target = tmp_path / 'out' / 'fixture.h5ad'
    source_data = ad.AnnData(X=sparse.csr_matrix(np.arange(20).reshape(10, 2)),
                             obs=pd.DataFrame({'label': ['a'] * 9 + ['b']},
                                              index=[f'cell{i}' for i in range(10)]))
    source_data.write_h5ad(source)
    assert create_h5ad_fixture(source, target, 4, 17, label_column='label')
    result = ad.read_h5ad(target)
    assert result.n_obs == 4
    assert set(result.obs['label']) == {'a', 'b'}
    assert not create_h5ad_fixture(source, target, 5, 17, label_column='label')
    assert ad.read_h5ad(target).n_obs == 4
