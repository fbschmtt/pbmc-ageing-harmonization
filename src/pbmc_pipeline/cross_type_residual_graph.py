"""Export an opt-in graph of residual correlations across selected cell types."""

import argparse
import hashlib
import json
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

from .config import resolve_residual_graph_settings
from .residual_graph import _node_viz, _prepare_type, _write_gephi_graph


def _sample_keys(de_dir: Path, prepared: dict) -> tuple[list[tuple[str, str]], Path]:
    relative = prepared["trajectory"].get("pearson_residual_sample_metadata")
    if not relative:
        raise ValueError(f"Missing residual sample metadata in {de_dir}")
    path = de_dir / relative
    table = pd.read_csv(path, dtype=str, keep_default_na=False)
    required = {"pseudobulk_id", "study", "sample"}
    if not required.issubset(table.columns):
        raise ValueError(f"Missing sample identity columns in {path}")
    if table.pseudobulk_id.duplicated().any() or (table[list(required)] == "").any().any():
        raise ValueError(f"Duplicate pseudobulk IDs or empty sample identities in {path}")
    by_id = table.set_index("pseudobulk_id")
    ids = pd.Index(prepared["samples"].astype(str))
    if ids.has_duplicates or not ids.isin(by_id.index).all():
        raise ValueError(f"Duplicate or unmatched residual pseudobulk IDs in {path}")
    rows = by_id.loc[ids]
    keys = list(zip(rows.study, rows['sample'], strict=True))
    if len(set(keys)) != len(keys):
        raise ValueError(f"Duplicate study/sample identities in {path}")
    return keys, path


def export_cross_type_graph(analysis_root: Path, tissue: str, cell_types: list[str],
                            output_dir: Path, *, top_genes: int | None = None,
                            max_padj: float | None = None, cutoff: float | None = None,
                            minimum_samples: int | None = None,
                            config_path: Path = Path("config/pipeline.json")) -> dict:
    """Export one graph with all correlations evaluated on the common samples."""
    settings = resolve_residual_graph_settings(config_path, top_genes=top_genes,
                                               max_padj=max_padj, correlation_cutoff=cutoff,
                                               minimum_common_samples=minimum_samples)
    top_genes, max_padj = settings.top_genes, settings.max_padj
    cutoff, minimum_samples = settings.correlation_cutoff, settings.minimum_common_samples
    if not cell_types or len(set(cell_types)) != len(cell_types):
        raise ValueError("Select one or more distinct cell-type IDs")
    if not 0 <= cutoff <= 1 or minimum_samples < 3:
        raise ValueError("cutoff must be in [0,1] and minimum_samples at least 3")
    index_path = analysis_root / "per_type" / "manifests" / f"{tissue}.json"
    index = json.loads(index_path.read_text())
    if index.get("kind") != "site_differential_expression_index" or index.get("tissue") != tissue:
        raise ValueError("DE index does not match the requested tissue")
    entries = {entry["id"]: entry for entry in index["cell_types"]}
    if len(entries) != len(index["cell_types"]):
        raise ValueError("Duplicate cell-type IDs in DE index")
    missing = [cell_type for cell_type in cell_types if cell_type not in entries]
    if missing:
        raise ValueError(f"Cell types absent from {tissue} DE index: {missing}")
    prepared_types = []
    sources = [config_path, index_path]
    for cell_type in cell_types:
        entry = entries[cell_type]
        de_dir = analysis_root / "per_type" / entry["directory"]
        prepared = _prepare_type(de_dir, top_genes, max_padj)
        metadata = prepared["metadata"]
        if metadata.get("tissue") != tissue or metadata.get("cell_type") != entry["label"]:
            raise ValueError(f"DE metadata does not match index for {cell_type}")
        keys, sample_path = _sample_keys(de_dir, prepared)
        prepared_types.append((cell_type, entry, prepared, keys))
        sources.extend([*prepared["sources"], sample_path])
    common = set(prepared_types[0][3])
    for _, _, _, keys in prepared_types[1:]:
        common.intersection_update(keys)
    common = sorted(common)
    if len(common) < minimum_samples:
        raise ValueError(f"Only {len(common)} common samples; at least {minimum_samples} required")
    graph = nx.Graph()
    columns = []
    node_ids = []
    type_counts = []
    for cell_type, entry, prepared, keys in prepared_types:
        positions = {key: i for i, key in enumerate(keys)}
        matrix = prepared["matrix"][[positions[key] for key in common], :]
        for column, gene in enumerate(prepared["age"].index):
            node_id = json.dumps([cell_type, gene], ensure_ascii=False, separators=(',', ':'))
            attrs = dict(prepared["graph"].nodes[gene])
            attrs.pop("age_trajectory_cluster", None)
            for annotation_type, _, other, _ in prepared_types:
                cluster = other["trajectory_cluster_map"].get(gene)
                if cluster is not None:
                    attrs[f"age_trajectory_cluster__{annotation_type}"] = cluster
            attrs.update(label=f"{entry['label']} :: {gene}", cell_type=entry["label"],
                         cell_type_id=cell_type, gene=gene)
            graph.add_node(node_id, **attrs)
            node_ids.append(node_id)
            columns.append(matrix[:, column])
        type_counts.append({"cell_type_id": cell_type, "cell_type": entry["label"],
                            "n_samples_available": len(keys), "n_genes_selected": matrix.shape[1],
                            "missing_residual_genes": prepared["missing"],
                            "n_trajectory_clusters_assigned": prepared["n_trajectory_assigned"],
                            "trajectory_clusters_provided": prepared["trajectory_clusters_provided"]})
    max_effect = max((abs(graph.nodes[node]["age_log2FoldChange"]) for node in node_ids), default=0.0)
    max_base_mean = max((graph.nodes[node].get("age_baseMean", 0.0) for node in node_ids), default=0.0)
    max_base_mean = max(0.0, max_base_mean)
    for node in node_ids:
        attrs = graph.nodes[node]
        attrs["viz"] = _node_viz(attrs["age_log2FoldChange"], attrs.get("age_baseMean", np.nan),
                                 max_effect, max_base_mean)
    matrix = np.column_stack(columns) if columns else np.empty((len(common), 0))
    centered = matrix - matrix.mean(axis=0)
    norms = np.linalg.norm(centered, axis=0)
    valid = np.isfinite(centered).all(axis=0) & (norms > 0)
    normalized = np.zeros_like(centered)
    normalized[:, valid] = centered[:, valid] / norms[valid]
    corr = normalized.T @ normalized
    n_studies = len({study for study, _ in common})
    for i, source in enumerate(node_ids):
        for j in range(i + 1, len(node_ids)):
            if not (valid[i] and valid[j]):
                continue
            target = node_ids[j]
            r = float(np.clip(corr[i, j], -1, 1))
            alignment = int(np.sign(graph.nodes[source]["age_log2FoldChange"]) *
                            np.sign(graph.nodes[target]["age_log2FoldChange"]))
            weight = max(0.0, r * alignment)
            if weight > 0 and weight >= cutoff:
                graph.add_edge(source, target, weight=weight, correlation=r, age_alignment=alignment,
                               edge_type="within_type" if graph.nodes[source]["cell_type_id"] == graph.nodes[target]["cell_type_id"] else "cross_type",
                               n_samples=len(common), n_studies=n_studies,
                               viz={"color": {"r": 220 if r > 0 else 40, "g": 50 if r > 0 else 90,
                                              "b": 50 if r > 0 else 220, "a": 1.0}})
    output_dir.mkdir(parents=True, exist_ok=True)
    _write_gephi_graph(graph, output_dir / "residual_graph.gexf")
    manifest = {
        "schema_version": 1, "tissue": tissue, "cell_types": type_counts,
        "top_genes_per_type": top_genes, "padj_exclusive": max_padj,
        "aligned_weight_cutoff": cutoff, "minimum_common_samples": minimum_samples,
        "matching": "exact study and sample intersection", "n_common_samples": len(common),
        "common_samples_by_study": dict(sorted(pd.Series([key[0] for key in common]).value_counts().items())),
        "n_nodes": graph.number_of_nodes(), "n_edges": graph.number_of_edges(),
        "zero_or_invalid_variance_nodes": [node_ids[i] for i in np.flatnonzero(~valid)],
        "visualization": {"node_color_max_abs_effect": max_effect,
                          "node_size_max_base_mean": max_base_mean,
                          "scaling": "shared across all selected types"},
        "sources": [{"path": str(p.resolve()), "sha256": hashlib.sha256(p.read_bytes()).hexdigest()} for p in dict.fromkeys(sources)],
    }
    (output_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--tissue", required=True)
    parser.add_argument("--cell-types", required=True, help="Comma-separated tissue-qualified IDs from the DE index")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--top-genes", type=int)
    parser.add_argument("--max-padj", type=float)
    parser.add_argument("--cutoff", type=float)
    parser.add_argument("--minimum-samples", type=int)
    parser.add_argument("--config", type=Path, default=Path("config/pipeline.json"))
    args = parser.parse_args()
    types = [item.strip() for item in args.cell_types.split(',') if item.strip()]
    export_cross_type_graph(args.analysis_root, args.tissue, types, args.output_dir,
                            top_genes=args.top_genes, max_padj=args.max_padj,
                            cutoff=args.cutoff, minimum_samples=args.minimum_samples, config_path=args.config)


if __name__ == "__main__":
    main()
