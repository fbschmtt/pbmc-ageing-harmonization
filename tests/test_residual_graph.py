import json
import xml.etree.ElementTree as ET

import networkx as nx
import numpy as np
import pandas as pd

from pbmc_pipeline.residual_graph import export_graph


def test_export_selects_and_aligns_correlations(tmp_path):
    de = tmp_path / "de"
    (de / "combined").mkdir(parents=True)
    pd.DataFrame({
        "gene": ["001", "NA", "opposite", "excluded", "missing"],
        "padj": [0.001, 0.002, 0.003, 0.2, 0.004],
        "pvalue": [0.0001] * 5,
        "baseMean": [0, 9, 99, 50, 20],
        "log2FoldChange": [1, 1, -1, 1, 1],
    }).to_csv(de / "merged.csv", index=False)
    pd.DataFrame({"gene": ["NA"], "contrast": ["per hour"], "log2FoldChange": [2],
                  "pvalue": [0.01], "padj": [0.02]}).to_csv(de / "combined/pmi.csv", index=False)
    np.savez(de / "combined/residuals.npz", genes=np.array(["001", "NA", "opposite", "excluded"]),
             pseudobulk_id=np.array(["1", "2", "3"]),
             residuals=np.array([[1, 1, -1, 1], [0, 0, 0, 0], [-1, -1, 1, -1]]))
    (de / "run_metadata.json").write_text(json.dumps({"cell_type": "type A", "models": [
        {"model": "merged", "status": "complete", "results_by_covariate": {"age": "merged.csv"}},
        {"model": "combined", "status": "complete", "results_by_covariate": {"pmi": "combined/pmi.csv"}},
        {"model": "combined", "purpose": "age_trajectory", "status": "complete",
         "pearson_residuals": "combined/residuals.npz"},
    ]}))
    out = tmp_path / "graph"
    without_clusters = export_graph(de, out, top_genes=4)
    assert not without_clusters["trajectory_clusters_provided"]
    assert without_clusters["n_trajectory_clusters_assigned"] == 0
    clusters = de / "age_trajectory_clusters.csv"
    pd.DataFrame({"gene": ["001", "NA", "001"], "cell_type": ["type A", "type A", "type B"],
                  "trajectory_cluster": ["02", "NA", "3"]}).to_csv(clusters, index=False)
    manifest = export_graph(de, out, top_genes=4)
    graph = nx.read_gexf(out / "residual_graph.gexf", version="1.3")
    assert set(graph) == {"001", "NA", "opposite"}
    assert manifest["missing_residual_genes"] == ["missing"]
    assert manifest["n_trajectory_clusters_assigned"] == 2
    assert any(source["path"] == str(clusters.resolve()) for source in manifest["sources"])
    assert graph.nodes["001"]["age_trajectory_cluster"] == "02"
    assert graph.nodes["NA"]["age_trajectory_cluster"] == "NA"
    assert "age_trajectory_cluster" not in graph.nodes["opposite"]
    assert graph.number_of_edges() == 3
    assert graph.edges["001", "opposite"]["age_alignment"] == -1
    assert graph.edges["001", "opposite"]["correlation"] < -0.99
    assert graph.edges["001", "opposite"]["weight"] > 0.99
    assert graph.nodes["NA"]["combined_pmi_per hour_padj"] == 0.02
    assert graph.nodes["001"]["viz"]["color"]["r"] == 255
    assert graph.nodes["opposite"]["viz"]["color"]["b"] == 255
    assert graph.nodes["001"]["viz"]["size"] == 10
    assert graph.nodes["opposite"]["viz"]["size"] == 40
    assert graph.nodes["NA"]["age_baseMean"] == 9
    root = ET.parse(out / "residual_graph.gexf").getroot()
    assert root.attrib["version"] == "1.3"
    assert root.attrib["{http://www.w3.org/2001/XMLSchema-instance}schemaLocation"].startswith("http://gexf.net/1.3 ")
    namespaces = {"g": "http://gexf.net/1.3", "viz": "http://gexf.net/1.3/viz"}
    edge_colors = {
        frozenset((edge.get("source"), edge.get("target"))): edge.find("viz:color", namespaces).attrib
        for edge in root.findall(".//g:edge", namespaces)
    }
    assert edge_colors[frozenset(("001", "NA"))]["r"] == "220"
    assert edge_colors[frozenset(("001", "opposite"))]["b"] == "220"
    manifest = export_graph(de, out, top_genes=2, cutoff=1)
    assert manifest["n_nodes"] == 2


def test_opposed_alignment_and_constant_gene_have_no_edges(tmp_path):
    de = tmp_path / "de"
    de.mkdir()
    pd.DataFrame({"gene": ["a", "b", "c"], "padj": [0.01, 0.02, 0.03],
                  "log2FoldChange": [1, -1, 1]}).to_csv(de / "age.csv", index=False)
    np.savez(de / "residuals.npz", genes=np.array(["a", "b", "c"]),
             pseudobulk_id=np.array(["a", "b", "c"]),
             residuals=np.array([[1, 1, 2], [0, 0, 2], [-1, -1, 2]]))
    (de / "run_metadata.json").write_text(json.dumps({"models": [
        {"model": "merged", "status": "complete", "results_by_covariate": {"age": "age.csv"}},
        {"purpose": "age_trajectory", "status": "complete", "pearson_residuals": "residuals.npz"},
    ]}))
    result = export_graph(de, tmp_path / "out", cutoff=0)
    assert result["n_edges"] == 0
    assert result["zero_or_invalid_variance_genes"] == ["c"]


def test_indexed_export_uses_current_index_and_isolates_failures(tmp_path, monkeypatch):
    from pbmc_pipeline import residual_graph

    root = tmp_path / "analysis"
    per_type = root / "per_type"
    (per_type / "manifests").mkdir(parents=True)
    (per_type / "manifests/blood.json").write_text(json.dumps({
        "kind": "site_differential_expression_index", "tissue": "blood",
        "cell_types": [
            {"id": "blood-good", "label": "good", "directory": "blood-good/de"},
            {"id": "blood-bad", "label": "bad", "directory": "blood-bad/de"},
        ],
    }))
    for label in ("good", "bad", "stale"):
        de = per_type / f"blood-{label}" / "de"
        de.mkdir(parents=True)
        (de / "run_metadata.json").write_text(json.dumps({
            "tissue": "blood", "cell_type": label,
            "models": [{"model": "merged", "status": "complete"},
                       {"purpose": "age_trajectory", "status": "complete"}],
        }))
    clusters = root / "blood/combined/trajectory/cross_cell_type_trajectory_clusters.csv"
    clusters.parent.mkdir(parents=True)
    clusters.touch()
    calls = []
    for label in ("good", "bad"):
        graph_dir = per_type / f"blood-{label}" / "residual_graph"
        graph_dir.mkdir()
        (graph_dir / "residual_graph.gexf").write_text("old graph")
        (graph_dir / "manifest.json").write_text("old manifest")
        (graph_dir / "keep.txt").write_text("unrelated")

    def fake_export(de, out, top, padj, cutoff, *, config_path):
        calls.append(de)
        out.mkdir(exist_ok=True)
        (out / "residual_graph.gexf").write_text("new graph")
        if "bad" in str(de):
            raise ValueError("bad input")
        (out / "manifest.json").write_text("new manifest")

    monkeypatch.setattr(residual_graph, "export_graph", fake_export)
    result = residual_graph.export_indexed_graphs(per_type, root, ["blood", "brain"])
    assert result["status"] == "partial"
    assert [row["status"] for row in result["graphs"]] == ["complete", "failed", "failed"]
    assert result["graphs"][0]["output"] == "per_type/blood-good/residual_graph"
    assert (per_type / "blood-good/residual_graph/residual_graph.gexf").read_text() == "new graph"
    assert not (per_type / "blood-bad/residual_graph/residual_graph.gexf").exists()
    assert not (per_type / "blood-bad/residual_graph/manifest.json").exists()
    assert (per_type / "blood-bad/residual_graph/keep.txt").read_text() == "unrelated"
    assert all("stale" not in str(de) for de in calls)
    assert json.loads((root / "residual_graphs/manifest.json").read_text()) == result
    calls.clear()
    result = residual_graph.export_indexed_graphs(per_type, root, ["blood"])
    assert [row["status"] for row in result["graphs"]] == ["complete", "failed"]
    assert len(calls) == 2
    clusters.unlink()
    result = residual_graph.export_indexed_graphs(per_type, root, ["blood"])
    assert [row["status"] for row in result["graphs"]] == ["complete", "failed"]
    assert (per_type / "blood-good/residual_graph/residual_graph.gexf").exists()
    assert not (per_type / "blood-bad/residual_graph/residual_graph.gexf").exists()
    assert (per_type / "blood-bad/residual_graph/keep.txt").read_text() == "unrelated"



def test_gexf_writer_corrects_only_the_known_upstream_namespace(tmp_path, monkeypatch):
    from networkx.readwrite.gexf import GEXFWriter

    from pbmc_pipeline import residual_graph

    observed = []
    namespace = 'http://w3.org/2001/XMLSchema-instance'

    class HeaderProxy:
        def __init__(self, header):
            self.header = header

        def get(self, name):
            return self.header.get(name)

        def set(self, name, value):
            observed.append((name, value))
            self.header.set(name, value)

    class FakeFutureWriter:
        def __init__(self, **kwargs):
            self.writer = GEXFWriter(**kwargs)
            self.writer.xml.set('xmlns:xsi', namespace)
            self.xml = HeaderProxy(self.writer.xml)

        def add_graph(self, graph):
            self.writer.add_graph(graph)

        def write(self, handle):
            self.writer.write(handle)

    monkeypatch.setattr(residual_graph, 'GEXFWriter', FakeFutureWriter)
    graph = nx.path_graph(2)
    output = tmp_path / 'graph.gexf'
    residual_graph._write_gephi_graph(graph, output)
    assert observed == [('xmlns:xsi', 'http://www.w3.org/2001/XMLSchema-instance')]
    namespace = 'http://www.w3.org/2001/XMLSchema-instance'
    observed.clear()
    residual_graph._write_gephi_graph(graph, output)
    assert observed == []
    root = ET.parse(output).getroot()
    assert '{http://www.w3.org/2001/XMLSchema-instance}schemaLocation' in root.attrib


def test_interrupted_batch_keeps_running_manifest(tmp_path, monkeypatch):
    import pytest

    from pbmc_pipeline import residual_graph

    root = tmp_path / 'analysis'
    per_type = root / 'per_type'
    (per_type / 'manifests').mkdir(parents=True)
    (per_type / 'manifests/blood.json').write_text(json.dumps({
        'kind': 'site_differential_expression_index', 'tissue': 'blood',
        'cell_types': [{'id': 'blood-test', 'label': 'test', 'directory': 'blood-test/de'}],
    }))
    de = per_type / 'blood-test/de'
    de.mkdir(parents=True)
    (de / 'run_metadata.json').write_text(json.dumps({
        'cell_type': 'test', 'tissue': 'blood', 'models': [
            {'model': 'merged', 'status': 'complete'},
            {'purpose': 'age_trajectory', 'status': 'complete'},
        ],
    }))
    clusters = root / 'blood/combined/trajectory/cross_cell_type_trajectory_clusters.csv'
    clusters.parent.mkdir(parents=True)
    clusters.touch()
    graph_dir = per_type / 'blood-test/residual_graph'
    graph_dir.mkdir()
    (graph_dir / 'residual_graph.gexf').write_text('stale')

    def interrupted(*args, **kwargs):
        raise KeyboardInterrupt

    monkeypatch.setattr(residual_graph, 'export_graph', interrupted)
    with pytest.raises(KeyboardInterrupt):
        residual_graph.export_indexed_graphs(per_type, root, ['blood'])
    assert not (graph_dir / 'residual_graph.gexf').exists()
    manifest = json.loads((root / 'residual_graphs/manifest.json').read_text())
    assert manifest['status'] == 'running'
