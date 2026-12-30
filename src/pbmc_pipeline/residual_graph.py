"""Export age-aligned residual correlations for exploration in Gephi."""

import argparse
import hashlib
import json
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from networkx.readwrite.gexf import GEXFWriter

from .config import resolve_residual_graph_settings


def _table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, dtype={"gene": str}, keep_default_na=False, na_values={
        "padj": ["", "NA"], "pvalue": ["", "NA"], "log2FoldChange": ["", "NA"]
    })


def _write_gephi_graph(graph: nx.Graph, path: Path) -> None:
    """Use NetworkX's GEXF 1.3 writer with the standard XML Schema namespace."""
    writer = GEXFWriter(version="1.3")
    # Correct only the known NetworkX 1.3 namespace typo; a future fixed writer
    # keeps its own header untouched.
    if writer.xml.get("xmlns:xsi") == "http://w3.org/2001/XMLSchema-instance":
        writer.xml.set("xmlns:xsi", "http://www.w3.org/2001/XMLSchema-instance")
    writer.add_graph(graph)
    with path.open("wb") as handle:
        writer.write(handle)


def _node_viz(effect: float, base_mean: float, effect_scale: float,
              max_base_mean: float) -> dict:
    intensity = abs(effect) / effect_scale if effect_scale else 0.0
    faded = round(255 * (1 - intensity))
    color = {"r": 255 if effect >= 0 else faded, "g": faded,
             "b": faded if effect >= 0 else 255, "a": 1.0}
    size = 10.0
    if pd.notna(base_mean) and base_mean >= 0 and max_base_mean > 0:
        size += 30.0 * float(np.log1p(base_mean) / np.log1p(max_base_mean))
    return {"color": color, "size": size}


def _prepare_type(de_dir: Path, top_genes: int, max_padj: float) -> dict:
    """Load a type's selected residual columns and decorated nodes."""
    if top_genes < 1 or not 0 < max_padj <= 1:
        raise ValueError("top_genes must be positive and max_padj in (0,1]")
    metadata_path = de_dir / "run_metadata.json"
    metadata = json.loads(metadata_path.read_text())
    models = metadata["models"]
    age_model = next((m for m in models if m.get("model") == "merged" and m.get("status") == "complete"), None)
    trajectory = next((m for m in models if m.get("purpose") == "age_trajectory" and m.get("status") == "complete"), None)
    if age_model is None or trajectory is None:
        raise ValueError("a completed continuous-age fit and age-trajectory fit are required")
    age_path = de_dir / age_model["results_by_covariate"]["age"]
    residual_path = de_dir / trajectory["pearson_residuals"]
    age = _table(age_path)
    if age["gene"].duplicated().any():
        raise ValueError("duplicate genes in age model")
    age["padj"] = pd.to_numeric(age["padj"], errors="coerce")
    age["log2FoldChange"] = pd.to_numeric(age["log2FoldChange"], errors="coerce")
    age = age.sort_values(["padj", "gene"], kind="stable", na_position="last").head(top_genes)
    age = age.loc[age.padj.lt(max_padj) & np.isfinite(age.log2FoldChange)].copy()
    with np.load(residual_path, allow_pickle=False) as data:
        genes = pd.Index(data["genes"].astype(str))
        matrix = np.asarray(data["residuals"], dtype=float)
        samples = data["pseudobulk_id"]
    if genes.has_duplicates or matrix.shape != (len(samples), len(genes)):
        raise ValueError("invalid residual matrix dimensions or duplicate gene identifiers")
    missing = age.loc[~age.gene.isin(genes), "gene"].tolist()
    age = age.loc[age.gene.isin(genes)].copy().set_index("gene")
    selected = age.index.tolist()
    matrix = matrix[:, genes.get_indexer(selected)]
    graph = nx.Graph()
    effect_scale = float(age.log2FoldChange.abs().max()) if len(age) else 0.0
    base_means = pd.to_numeric(age.get("baseMean", pd.Series(index=age.index, dtype=float)), errors="coerce")
    base_means = base_means.where(np.isfinite(base_means) & (base_means >= 0))
    max_base_mean = float(base_means.max()) if base_means.notna().any() else 0.0
    for gene, row in age.iterrows():
        attrs = {"label": gene, "viz": _node_viz(
            float(row.log2FoldChange), base_means.loc[gene], effect_scale, max_base_mean
        )}
        for column in ("log2FoldChange", "baseMean", "pvalue", "padj", "n_samples_model"):
            if column in row and pd.notna(row[column]) and str(row[column]) != "":
                value = pd.to_numeric(row[column], errors="coerce")
                if np.isfinite(value):
                    attrs[f"age_{column}"] = float(value)
        graph.add_node(gene, **attrs)
    sources = [metadata_path, age_path, residual_path]
    for model in models:
        if model.get("status") != "complete" or model.get("model") not in {"merged", "combined", "alzheimer_disease"} or model.get("purpose") == "age_trajectory":
            continue
        for covariate, relative in model.get("results_by_covariate", {}).items():
            if covariate in {"age", "age_bin"}:
                continue
            path = de_dir / relative
            table = _table(path)
            sources.append(path)
            for row in table.itertuples(index=False):
                if row.gene not in graph:
                    continue
                contrast = str(getattr(row, "contrast", ""))
                prefix = f"{model['model']}_{covariate}_{contrast}"
                for column in ("log2FoldChange", "pvalue", "padj", "n_samples_model"):
                    value = pd.to_numeric(getattr(row, column, None), errors="coerce")
                    if value is not None and np.isfinite(value):
                        graph.nodes[row.gene][f"{prefix}_{column}"] = float(value)
    n_trajectory_assigned = 0
    trajectory_cluster_map = {}
    trajectory_clusters = de_dir / "age_trajectory_clusters.csv"
    if trajectory_clusters.is_file():
        clusters = pd.read_csv(
            trajectory_clusters, dtype={"gene": str, "cell_type": str, "trajectory_cluster": str},
            keep_default_na=False,
        )
        required = {"gene", "cell_type", "trajectory_cluster"}
        if not required.issubset(clusters.columns):
            raise ValueError(f"trajectory cluster table must contain {sorted(required)}")
        if not metadata.get("cell_type"):
            raise ValueError("cell type is required to match trajectory clusters")
        clusters = clusters.loc[clusters.cell_type == metadata["cell_type"]]
        if clusters.gene.duplicated().any():
            raise ValueError("duplicate trajectory cluster entries for this cell type")
        trajectory_cluster_map = {row.gene: row.trajectory_cluster for row in clusters.itertuples(index=False)
                                  if row.trajectory_cluster}
        for row in clusters.itertuples(index=False):
            if row.gene in graph and row.trajectory_cluster:
                graph.nodes[row.gene]["age_trajectory_cluster"] = row.trajectory_cluster
                n_trajectory_assigned += 1
        sources.append(trajectory_clusters)
    return {
        "graph": graph, "age": age, "matrix": matrix, "samples": samples,
        "metadata": metadata, "trajectory": trajectory, "sources": sources,
        "missing": missing, "effect_scale": effect_scale, "max_base_mean": max_base_mean,
        "n_trajectory_assigned": n_trajectory_assigned, "trajectory_cluster_map": trajectory_cluster_map,
        "trajectory_clusters_provided": trajectory_clusters.is_file(),
    }


def export_graph(de_dir: Path, output_dir: Path, top_genes: int | None = None,
                 max_padj: float | None = None, cutoff: float | None = None,
                 *, config_path: Path = Path("config/pipeline.json")) -> dict:
    """Export one type from its published DE directory and model manifest."""
    settings = resolve_residual_graph_settings(config_path, top_genes=top_genes,
                                               max_padj=max_padj, correlation_cutoff=cutoff)
    top_genes, max_padj, cutoff = settings.top_genes, settings.max_padj, settings.correlation_cutoff
    prepared = _prepare_type(de_dir, top_genes, max_padj)
    graph, age, matrix, samples = (prepared[k] for k in ("graph", "age", "matrix", "samples"))
    metadata, sources = prepared["metadata"], [config_path, *prepared["sources"]]
    missing, effect_scale = prepared["missing"], prepared["effect_scale"]
    max_base_mean = prepared["max_base_mean"]
    n_trajectory_assigned = prepared["n_trajectory_assigned"]
    selected = age.index.tolist()
    centered = matrix - matrix.mean(axis=0) if len(samples) else matrix
    norms = np.linalg.norm(centered, axis=0)
    valid = np.isfinite(centered).all(axis=0) & (norms > 0)
    normalized = np.zeros_like(centered)
    normalized[:, valid] = centered[:, valid] / norms[valid]
    corr = normalized.T @ normalized
    signs = np.sign(age.log2FoldChange.to_numpy())
    for i, gene in enumerate(selected):
        for j in range(i + 1, len(selected)):
            if not (valid[i] and valid[j]):
                continue
            r = float(np.clip(corr[i, j], -1, 1))
            alignment = int(signs[i] * signs[j])
            weight = max(0.0, r * alignment)
            if weight > 0 and weight >= cutoff:
                graph.add_edge(
                    gene, selected[j], weight=weight, correlation=r, age_alignment=alignment,
                    viz={"color": {"r": 220 if r > 0 else 40, "g": 50 if r > 0 else 90,
                                   "b": 50 if r > 0 else 220, "a": 1.0}},
                )
    output_dir.mkdir(parents=True, exist_ok=True)
    _write_gephi_graph(graph, output_dir / "residual_graph.gexf")
    manifest = {
        "schema_version": 1, "cell_type": metadata.get("cell_type"), "tissue": metadata.get("tissue"),
        "top_genes": top_genes, "padj_exclusive": max_padj, "aligned_weight_cutoff": cutoff,
        "n_samples": len(samples), "n_nodes": graph.number_of_nodes(), "n_edges": graph.number_of_edges(),
        "visualization": {
            "node_color": "white at zero; red for positive and blue for negative age log2 fold change, scaled by maximum absolute effect in this graph",
            "node_color_max_abs_effect": effect_scale,
            "node_size": "10 + 30 * log1p(baseMean) / log1p(maximum baseMean); missing values use 10",
            "node_size_max_base_mean": max_base_mean,
            "edge_color": "red for positive raw correlation; blue for negative raw correlation",
        },
        "trajectory_clusters_provided": prepared["trajectory_clusters_provided"],
        "n_trajectory_clusters_assigned": n_trajectory_assigned,
        "missing_residual_genes": missing, "zero_or_invalid_variance_genes": [selected[i] for i in np.flatnonzero(~valid)],
        "sources": [{"path": str(p.resolve()), "sha256": hashlib.sha256(p.read_bytes()).hexdigest()} for p in dict.fromkeys(sources)],
    }
    (output_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("de_dir", type=Path, help="Published per-type differential_expression directory")
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--top-genes", type=int)
    parser.add_argument("--max-padj", type=float)
    parser.add_argument("--cutoff", type=float)
    parser.add_argument("--config", type=Path, default=Path("config/pipeline.json"))
    args = parser.parse_args()
    export_graph(args.de_dir, args.output_dir, args.top_genes, args.max_padj, args.cutoff, config_path=args.config)


if __name__ == "__main__":
    main()


def _indexed_graph_dir(per_type_dir: Path, cell_type_id: str) -> Path:
    if not isinstance(cell_type_id, str) or cell_type_id in {"", ".", ".."} or Path(cell_type_id).name != cell_type_id:
        raise ValueError(f"Invalid cell-type ID in DE index: {cell_type_id!r}")
    return per_type_dir / cell_type_id / "residual_graph"


def _clear_graph_artifacts(directory: Path) -> None:
    """Remove only files owned by this exporter, leaving unrelated files intact."""
    for name in ("residual_graph.gexf", "manifest.json"):
        (directory / name).unlink(missing_ok=True)


def export_indexed_graphs(per_type_dir: Path, output_root: Path, tissues: list[str],
                          top_genes: int | None = None, max_padj: float | None = None,
                          cutoff: float | None = None, *,
                          config_path: Path = Path("config/pipeline.json")) -> dict:
    """Export indexed types independently of tissue trajectory analysis."""
    records = []
    destination = output_root / "residual_graphs" / "manifest.json"
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps({"schema_version": 1, "status": "running", "graphs": []}, indent=2) + "\n")
    for tissue in tissues:
        index_path = per_type_dir / "manifests" / f"{tissue}.json"
        try:
            index = json.loads(index_path.read_text())
            if index.get("kind") != "site_differential_expression_index" or index.get("tissue") != tissue:
                raise ValueError("unexpected DE index identity")
            for item in index["cell_types"]:
                record = {"tissue": tissue, "cell_type": item["label"], "id": item["id"]}
                graph_dir = None
                try:
                    graph_dir = _indexed_graph_dir(per_type_dir, item["id"])
                    _clear_graph_artifacts(graph_dir)
                    de_dir = per_type_dir / item["directory"]
                    metadata = json.loads((de_dir / "run_metadata.json").read_text())
                    if metadata.get("tissue") != tissue or metadata.get("cell_type") != item["label"]:
                        raise ValueError("DE metadata does not match index")
                    models = metadata.get("models", [])
                    if not any(m.get("model") == "merged" and m.get("status") == "complete" for m in models) or not any(m.get("purpose") == "age_trajectory" and m.get("status") == "complete" for m in models):
                        record.update(status="skipped", reason="required DE fits unavailable")
                    else:
                        export_graph(de_dir, graph_dir, top_genes, max_padj, cutoff, config_path=config_path)
                        record.update(status="complete", output=str(graph_dir.relative_to(output_root)))
                except Exception as exc:  # noqa: BLE001 - retain independent graph results
                    if graph_dir is not None:
                        try:
                            _clear_graph_artifacts(graph_dir)
                        except OSError as cleanup_error:
                            record["cleanup_error"] = f"{type(cleanup_error).__name__}: {cleanup_error}"
                    record.update(status="failed", error=f"{type(exc).__name__}: {exc}")
                records.append(record)
        except Exception as exc:  # noqa: BLE001 - retain independent tissue results
            records.append({"tissue": tissue, "status": "failed", "error": f"{type(exc).__name__}: {exc}"})
    result = {"schema_version": 1, "status": "partial" if any(r["status"] == "failed" for r in records) else "complete", "graphs": records}
    destination.write_text(json.dumps(result, indent=2) + "\n")
    return result
