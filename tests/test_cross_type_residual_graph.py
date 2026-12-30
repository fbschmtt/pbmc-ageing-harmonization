import json
import xml.etree.ElementTree as ET
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
import pytest

from pbmc_pipeline.cross_type_residual_graph import export_cross_type_graph


def _type(root, name, genes, effects, values, sample_rows):
    de = root / 'per_type' / f'blood-{name}' / 'differential_expression'
    de.mkdir(parents=True)
    pd.DataFrame({'gene': genes, 'padj': [0.01] * len(genes),
                  'log2FoldChange': effects, 'baseMean': [10] * len(genes)}).to_csv(de / 'age.csv', index=False)
    pd.DataFrame(sample_rows, columns=['pseudobulk_id', 'study', 'sample']).to_csv(de / 'samples.csv', index=False)
    np.savez(de / 'residuals.npz', genes=np.array(genes),
             pseudobulk_id=np.array([row[0] for row in sample_rows]), residuals=np.array(values))
    (de / 'run_metadata.json').write_text(json.dumps({
        'tissue': 'blood', 'cell_type': name, 'models': [
            {'model': 'merged', 'status': 'complete', 'results_by_covariate': {'age': 'age.csv'}},
            {'purpose': 'age_trajectory', 'status': 'complete', 'pearson_residuals': 'residuals.npz',
             'pearson_residual_sample_metadata': 'samples.csv'},
        ],
    }))
    return de


def _fixture(root):
    a = [('a1', 'NA', '001'), ('a2', 'NA', '002'), ('a3', 'S', '03'), ('a4', 'S', '04')]
    b = [('b3', 'S', '03'), ('b1', 'NA', '001'), ('b2', 'NA', '002'), ('b5', 'S', '05')]
    _type(root, 'a', ['NA', '001'], [1, 2], [[-1, -2], [0, 0], [1, 2], [-100, 100]], a)
    _type(root, 'b', ['NA'], [-1], [[-1], [1], [0], [100]], b)
    index = root / 'per_type/manifests/blood.json'
    index.parent.mkdir(parents=True)
    index.write_text(json.dumps({'kind': 'site_differential_expression_index', 'tissue': 'blood',
                                 'cell_types': [{'id': f'blood-{name}', 'label': name,
                                                 'directory': f'blood-{name}/differential_expression'}
                                                for name in ['a', 'b']]}))


def test_common_intersection_and_age_aligned_edges(tmp_path):
    root = tmp_path / 'analysis'
    _fixture(root)
    output = tmp_path / 'result'
    result = export_cross_type_graph(root, 'blood', ['blood-a', 'blood-b'], output)
    graph = nx.read_gexf(output / 'residual_graph.gexf', version='1.3')
    root_element = ET.parse(output / 'residual_graph.gexf').getroot()
    assert root_element.attrib['version'] == '1.3'
    assert root_element.findall('.//{http://gexf.net/1.3}edge/{http://gexf.net/1.3/viz}color')
    a = json.dumps(['blood-a', 'NA'], separators=(',', ':'))
    b = json.dumps(['blood-b', 'NA'], separators=(',', ':'))
    assert result['n_common_samples'] == 3
    assert result['common_samples_by_study'] == {'NA': 2, 'S': 1}
    assert result['n_nodes'] == 3 and result['n_edges'] == 3
    assert graph.nodes[a]['gene'] == 'NA' and graph.nodes[b]['cell_type'] == 'b'
    assert graph.nodes[a]['viz']['color']['g'] == 128
    assert graph.nodes['["blood-a","001"]']['viz']['color']['g'] == 0
    assert graph.nodes[b]['viz']['color']['g'] == 128
    assert graph.edges[a, b]['correlation'] == pytest.approx(-1)
    assert graph.edges[a, b]['weight'] == pytest.approx(1)
    assert graph.edges[a, b]['edge_type'] == 'cross_type'
    assert graph.edges[a, b]['n_samples'] == 3
    assert graph.edges[a, b]['n_studies'] == 2
    assert sum(data['edge_type'] == 'within_type' for _, _, data in graph.edges(data=True)) == 1
    single = export_cross_type_graph(root, 'blood', ['blood-a'], tmp_path / 'single', top_genes=1)
    assert single['n_common_samples'] == 4 and single['n_nodes'] == 1


def test_rejects_duplicate_and_insufficient_sample_matches(tmp_path):
    root = tmp_path / 'analysis'
    _fixture(root)
    with pytest.raises(ValueError, match='Only 3 common samples'):
        export_cross_type_graph(root, 'blood', ['blood-a', 'blood-b'], tmp_path / 'out', minimum_samples=4)
    path = root / 'per_type/blood-b/differential_expression/samples.csv'
    data = pd.read_csv(path, dtype=str, keep_default_na=False)
    data.loc[1, ['study', 'sample']] = data.loc[2, ['study', 'sample']].to_numpy()
    data.to_csv(path, index=False)
    with pytest.raises(ValueError, match='Duplicate study/sample'):
        export_cross_type_graph(root, 'blood', ['blood-a', 'blood-b'], tmp_path / 'out')


def test_gene_filter_and_discordant_edges_per_type(tmp_path):
    root = tmp_path / 'analysis'
    _fixture(root)
    age_a = root / 'per_type/blood-a/differential_expression/age.csv'
    table = pd.read_csv(age_a, dtype={'gene': str}, keep_default_na=False)
    table.loc[table.gene == '001', 'padj'] = 0.1
    table.to_csv(age_a, index=False)
    age_b = root / 'per_type/blood-b/differential_expression/age.csv'
    table = pd.read_csv(age_b, dtype={'gene': str}, keep_default_na=False)
    table['log2FoldChange'] = 1
    table.to_csv(age_b, index=False)
    result = export_cross_type_graph(root, 'blood', ['blood-a', 'blood-b'], tmp_path / 'out')
    assert [row['n_genes_selected'] for row in result['cell_types']] == [1, 1]
    assert result['n_edges'] == 0


def test_per_type_trajectory_clusters_annotate_every_gene_node(tmp_path):
    root = tmp_path / 'analysis'
    _fixture(root)
    for name, genes, clusters in [('a', ['NA', '001'], ['01', 'NA']),
                                   ('b', ['NA', '001'], ['02', '03'])]:
        path = root / f'per_type/blood-{name}/differential_expression/age_trajectory_clusters.csv'
        pd.DataFrame({'cell_type': [name] * 2, 'gene': genes,
                      'trajectory_cluster': clusters}).to_csv(path, index=False)
    result = export_cross_type_graph(root, 'blood', ['blood-a', 'blood-b'], tmp_path / 'out')
    graph = nx.read_gexf(tmp_path / 'out/residual_graph.gexf', version='1.3')
    for node in ['["blood-a","NA"]', '["blood-b","NA"]']:
        assert graph.nodes[node]['age_trajectory_cluster__blood-a'] == '01'
        assert graph.nodes[node]['age_trajectory_cluster__blood-b'] == '02'
    assert graph.nodes['["blood-a","001"]']['age_trajectory_cluster__blood-a'] == 'NA'
    assert graph.nodes['["blood-a","001"]']['age_trajectory_cluster__blood-b'] == '03'
    assert all(row['trajectory_clusters_provided'] for row in result['cell_types'])
    assert not (root / 'trajectory_report_manifest.json').exists()
    (root / 'per_type/blood-b/differential_expression/age_trajectory_clusters.csv').unlink()
    result = export_cross_type_graph(root, 'blood', ['blood-a', 'blood-b'], tmp_path / 'out')
    graph = nx.read_gexf(tmp_path / 'out/residual_graph.gexf', version='1.3')
    assert 'age_trajectory_cluster__blood-b' not in graph.nodes['["blood-a","NA"]']
    assert not result['cell_types'][1]['trajectory_clusters_provided']


def test_cross_type_uses_config_defaults_and_explicit_overrides(tmp_path):
    root = tmp_path / 'analysis'
    _fixture(root)
    config = json.loads(Path('config/pipeline.json').read_text())
    config['differential_expression']['residual_graph'].update(top_genes=1, correlation_cutoff=0.9)
    path = tmp_path / 'config.json'
    path.write_text(json.dumps(config))
    result = export_cross_type_graph(root, 'blood', ['blood-a', 'blood-b'], tmp_path / 'out', config_path=path)
    assert result['top_genes_per_type'] == 1 and result['aligned_weight_cutoff'] == 0.9
    assert result['n_nodes'] == 2
    result = export_cross_type_graph(root, 'blood', ['blood-a', 'blood-b'], tmp_path / 'out',
                                     top_genes=2, cutoff=0.2, config_path=path)
    assert result['top_genes_per_type'] == 2 and result['aligned_weight_cutoff'] == 0.2
    assert result['n_nodes'] == 3
    assert any(source['path'] == str(path.resolve()) for source in result['sources'])


def test_single_type_export_uses_same_config(tmp_path):
    from pbmc_pipeline.residual_graph import export_graph

    root = tmp_path / 'analysis'
    _fixture(root)
    config = json.loads(Path('config/pipeline.json').read_text())
    config['differential_expression']['residual_graph'].update(top_genes=1, correlation_cutoff=0.8)
    path = tmp_path / 'config.json'
    path.write_text(json.dumps(config))
    de = root / 'per_type/blood-a/differential_expression'
    result = export_graph(de, tmp_path / 'out', config_path=path)
    assert result['top_genes'] == 1 and result['aligned_weight_cutoff'] == 0.8
    assert result['n_nodes'] == 1
    result = export_graph(de, tmp_path / 'out', top_genes=2, cutoff=0.2, config_path=path)
    assert result['n_nodes'] == 2 and result['aligned_weight_cutoff'] == 0.2


def test_significance_cutoff_is_exclusive_per_type(tmp_path):
    root = tmp_path / 'analysis'
    _fixture(root)
    age_path = root / 'per_type/blood-a/differential_expression/age.csv'
    age = pd.read_csv(age_path, dtype={'gene': str}, keep_default_na=False)
    age.loc[age.gene == '001', 'padj'] = 0.05
    age.to_csv(age_path, index=False)
    result = export_cross_type_graph(root, 'blood', ['blood-a', 'blood-b'], tmp_path / 'out')
    graph = nx.read_gexf(tmp_path / 'out/residual_graph.gexf', version='1.3')
    assert '["blood-a","001"]' not in graph
    assert [row['n_genes_selected'] for row in result['cell_types']] == [1, 1]


def test_batch_entrypoint_exports_without_trajectory_reports(tmp_path, monkeypatch):
    import sys

    from pbmc_pipeline import residual_graph_batch

    root = tmp_path / 'analysis'
    _fixture(root)
    clusters = root / 'per_type/blood-a/differential_expression/age_trajectory_clusters.csv'
    pd.DataFrame({'cell_type': ['a'], 'gene': ['NA'], 'trajectory_cluster': ['007']}).to_csv(clusters, index=False)
    monkeypatch.setattr(sys, 'argv', ['residual_graph_batch', '--analysis-root', str(root)])
    residual_graph_batch.main()
    manifest = json.loads((root / 'residual_graphs/manifest.json').read_text())
    assert manifest['status'] == 'complete'
    assert len(manifest['graphs']) == 2
    graph = nx.read_gexf(root / 'per_type/blood-a/residual_graph/residual_graph.gexf', version='1.3')
    assert graph.nodes['NA']['age_trajectory_cluster'] == '007'
    assert not (root / 'trajectory_report_manifest.json').exists()
