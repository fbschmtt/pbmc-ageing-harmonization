import json
from pathlib import Path
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd

from pbmc_pipeline.harmonize import _predict_celltypist
from pbmc_pipeline.reference_harmonize import reference_schema


def test_reference_schema_uses_tissue_neutral_label():
    root = Path(__file__).resolve().parents[1]
    original = json.loads((root / 'config/harmonized_obs_schema.json').read_text())
    schema = reference_schema(original)
    assert 'harmonized_celltype' in schema['required']
    assert 'harmonized_celltype' in schema['non_nullable']
    assert all(f'aifi_{level}_majority' not in schema['required'] for level in ('l1', 'l2', 'l3'))
    assert 'harmonized_celltype' in original['required']


def test_trained_reference_prediction_preserves_labels_without_aifi_names(monkeypatch, tmp_path):
    import sys

    data = ad.AnnData(X=np.ones((2, 1)), obs=pd.DataFrame(index=['a', 'b']))
    loaded = []

    def load(path):
        loaded.append(path)
        return 'model'

    def annotate(adata, model, majority_voting):
        assert model == 'model' and majority_voting
        return SimpleNamespace(predicted_labels=pd.DataFrame(
            {'majority_voting': ['Micro', 'Astro']}, index=adata.obs_names))

    monkeypatch.setitem(sys.modules, 'celltypist', SimpleNamespace(
        models=SimpleNamespace(Model=SimpleNamespace(load=load)), annotate=annotate))
    model = tmp_path / 'reference.pkl'
    _predict_celltypist(data, {'trained_model': str(model)}, {}, tmp_path, 'brain')
    assert loaded == [str(model)]
    assert data.obs['harmonized_celltype'].tolist() == ['Micro', 'Astro']
    assert not any(name.startswith('aifi_') for name in data.obs)


def test_configuration_requires_registered_brain_inputs():
    import pytest

    from pbmc_pipeline.config import ConfigurationError, validate_configuration

    root = Path(__file__).resolve().parents[1]
    pipeline = json.loads((root / 'config/pipeline.json').read_text())
    studies = json.loads((root / 'config/studies.json').read_text())
    schema = json.loads((root / 'config/harmonized_obs_schema.json').read_text())
    inputs = json.loads((root / 'config/input_sources.json').read_text())
    validate_configuration(pipeline, studies, schema, inputs)
    inputs['artifacts'] = [item for item in inputs['artifacts'] if item['id'] != 'catching26_expression']
    with pytest.raises(ConfigurationError, match='no input_sources artifact'):
        validate_configuration(pipeline, studies, schema, inputs)



def test_validate_only_does_not_require_a_trained_model(tmp_path, monkeypatch):
    import sys

    from pbmc_pipeline import cli

    root = Path(__file__).resolve().parents[1]
    captured = {}

    def harmonize(root, study_id, study, pipeline, schema, **kwargs):
        captured.update(study=study, schema=schema, kwargs=kwargs)
        return {'status': 'validated', 'n_cells': 2}

    monkeypatch.setattr(cli, 'harmonize_study', harmonize)
    monkeypatch.setattr(sys, 'argv', ['ageing-harmonize', '--project-root', str(root),
                                    '--study', 'fullard26', '--validate-only',
                                    '--input', str(tmp_path / 'input.h5ad'),
                                    '--prepared-obs', str(tmp_path / 'prepared.csv.gz')])
    cli.main()
    assert captured['study']['annotation']['trained_model'] == 'not_run'
    assert 'harmonized_celltype' in captured['schema']['required']
    assert captured['kwargs']['validate_only']
