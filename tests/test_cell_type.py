import json

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from pbmc_pipeline.cell_type import (
    _marker_table,
    add_unintegrated_umap,
    analyse_cell_type,
    split_cell_types,
)

PIPELINE = {
    "processing": {"output_compression": "gzip"},
    "tissues": {
        tissue: {
            "cell_type_column": "harmonized_celltype",
            "pseudobulk_groupby": ["sample", "harmonized_celltype"],
        }
        for tissue in ("blood", "brain")
    },
    "cell_type_analysis": {
        "l2_parent_l1": {"Memory B cell": "B cell", "Naive CD4 T cell": "T cell"},
    },
}


def test_split_cell_types_writes_raw_count_partitions_without_global_embedding(tmp_path):
    source = ad.AnnData(
        X=sparse.csr_matrix([[1, 0], [2, 3], [4, 5]]),
        obs=pd.DataFrame(
            {
                "harmonized_celltype": ["Memory B cell", "Memory B cell", "Naive CD4 T cell"],
                "study": ["one"] * 3,
                "sample": ["one", "one", "two"],
            },
            index=["a", "b", "c"],
        ),
        var=pd.DataFrame(index=["A", "B"]),
    )
    source.obsm["X_umap"] = np.ones((3, 2))
    source_path = tmp_path / "merged.h5ad"
    source.write_h5ad(source_path)

    document = split_cell_types(source_path, tmp_path / "cells", tmp_path / "cell_types.json", PIPELINE,
                                tissue="blood")

    assert [(item["cell_type"], item["slug"], item["n_cells"]) for item in document["cell_types"]] == [
        ("Memory B cell", "blood-memory-b-cell", 2), ("Naive CD4 T cell", "blood-naive-cd4-t-cell", 1)
    ]
    split = ad.read_h5ad(tmp_path / "cells" / "blood-memory-b-cell.h5ad")
    assert split.obs_names.tolist() == ["a", "b"]
    assert not split.obsm
    assert split.X.toarray().tolist() == [[1, 0], [2, 3]]
    assert "n_cells_in_sample" not in split.obs
    assert "n_cells_in_sample_l1_parent" not in split.obs
    assert json.loads((tmp_path / "cell_types.json").read_text())["split_by"] == "harmonized_celltype"


def test_split_any_tissue_automatically_prefixes_its_slugs(tmp_path):
    source = ad.AnnData(
        X=sparse.csr_matrix([[1, 0], [2, 3]]),
        obs=pd.DataFrame(
            {"harmonized_celltype": ["Astro", "EN_L2_3_IT"], "study": ["fullard26"] * 2},
            index=["a", "b"],
        ),
        var=pd.DataFrame(index=["A", "B"]),
    )
    source_path = tmp_path / "brain.h5ad"
    source.write_h5ad(source_path)

    manifest = split_cell_types(
        source_path, tmp_path / "brain_cells", tmp_path / "brain_types.json", PIPELINE,
        tissue="brain", split_by="harmonized_celltype",
    )

    assert [record["slug"] for record in manifest["cell_types"]] == ["brain-astro", "brain-en-l2-3-it"]
    assert manifest["split_by"] == "harmonized_celltype"
    assert ad.read_h5ad(tmp_path / "brain_cells" / "brain-astro.h5ad").obs["harmonized_celltype"].tolist() == ["Astro"]


def test_split_uses_an_arbitrary_tissue_key_as_prefix(tmp_path):
    source = ad.AnnData(
        X=sparse.csr_matrix([[1]]),
        obs=pd.DataFrame({"harmonized_celltype": ["Stromal cell"]}, index=["a"]),
        var=pd.DataFrame(index=["A"]),
    )
    source_path = tmp_path / "tissue.h5ad"
    source.write_h5ad(source_path)
    pipeline = {**PIPELINE, "tissues": {**PIPELINE["tissues"], "muscle": {
        "cell_type_column": "harmonized_celltype", "pseudobulk_groupby": ["sample", "harmonized_celltype"],
    }}}
    manifest = split_cell_types(source_path, tmp_path / "muscle_cells", tmp_path / "muscle_types.json",
                                pipeline, tissue="muscle")
    assert [record["slug"] for record in manifest["cell_types"]] == ["muscle-stromal-cell"]


def test_analysis_marks_small_cell_type_without_attempting_an_embedding(tmp_path):
    primitive = ad.AnnData(
        X=sparse.csr_matrix([[1, 0], [2, 3], [4, 5]]),
        obs=pd.DataFrame(
            {
                "study": ["one"] * 3,
                "sample": ["one"] * 3,
                "age": [20, 20, 20],
                "n_cells_in_sample": [3] * 3,
                "harmonized_celltype": ["Naive CD4 T cell"] * 3,
                "aifi_l1_parent_for_l2": ["T cell"] * 3,
            },
            index=["a", "b", "c"],
        ),
        var=pd.DataFrame(index=["A", "B"]),
    )
    input_path = tmp_path / "small.h5ad"
    primitive.write_h5ad(input_path)
    pipeline = {
        "processing": {"output_compression": "gzip"},
        "tissues": PIPELINE["tissues"],
        "cell_type_analysis": {
            "min_cells": 4,
            "l2_parent_l1": {"Naive CD4 T cell": "T cell"},
        },
    }

    report = analyse_cell_type(input_path, tmp_path / "analysis", pipeline, tissue="blood")

    assert report["status"] == "insufficient_cells"
    assert ad.read_h5ad(tmp_path / "analysis" / "analysis.h5ad").n_obs == 3


def test_analyse_brain_label_column_without_blood_taxonomy(tmp_path):
    primitive = ad.AnnData(
        X=sparse.csr_matrix([[1, 0], [2, 3]]),
        obs=pd.DataFrame(
            {"harmonized_celltype": ["Astro", "Astro"], "study": ["fullard26"] * 2},
            index=["a", "b"],
        ),
        var=pd.DataFrame(index=["A", "B"]),
    )
    input_path = tmp_path / "brain-astro.h5ad"
    primitive.write_h5ad(input_path)
    pipeline = {
        "processing": {"output_compression": "gzip"},
        "cell_type_analysis": {"min_cells": 50},
    }

    report = analyse_cell_type(
        input_path, tmp_path / "brain_analysis", pipeline,
        split_by="harmonized_celltype", tissue="brain",
    )

    assert report["status"] == "insufficient_cells"
    assert report["cell_type_column"] == "harmonized_celltype"
    assert report["cell_type"] == "Astro"
    assert report["tissue"] == "brain"
    assert report["aifi_l1_parent"] is None


def test_marker_table_adds_group_when_scanpy_returns_a_single_cluster_without_one():
    markers = pd.DataFrame({"names": ["A", "B"], "scores": [2.0, 1.0]})

    result = _marker_table(markers, pd.Series(["0", "0"]))

    assert result["group"].tolist() == ["0", "0"]


def test_unintegrated_umap_uses_native_pcs_and_keeps_integrated_graph_and_embedding():
    rng = np.random.default_rng(23)
    adata = ad.AnnData(
        X=sparse.csr_matrix((24, 0)),
        obs=pd.DataFrame(
            {"study": ["one"] * 12 + ["two"] * 12},
            index=[f"cell-{index}" for index in range(24)],
        ),
    )
    adata.obsm["X_pca"] = rng.normal(size=(24, 5))
    adata.obsm["X_pca_harmony"] = rng.normal(size=(24, 5))
    existing_umap = rng.normal(size=(24, 2))
    adata.obsm["X_umap"] = existing_umap.copy()
    adata.uns["neighbors"] = {"connectivities_key": "connectivities"}
    adata.obsp["connectivities"] = sparse.eye(24, format="csr")
    pipeline = {
        "tissues": PIPELINE["tissues"],
        "processing": {
            "neighbors": {"n_neighbors": 5, "n_pcs": 4},
            "random_seed": 42,
        }
    }

    embedding_key = add_unintegrated_umap(adata, pipeline)

    assert embedding_key == "X_umap_unintegrated"
    assert adata.obsm[embedding_key].shape == (24, 2)
    assert np.array_equal(adata.obsm["X_umap"], existing_umap)
    assert "neighbors" in adata.uns
    assert "connectivities" in adata.obsp
    assert "unintegrated_neighbors" not in adata.uns
    assert "unintegrated_neighbors_connectivities" not in adata.obsp


def test_analysis_uses_harmony_for_local_neighbors_but_keeps_native_pcs(tmp_path, monkeypatch):
    import scanpy as sc

    rng = np.random.default_rng(42)
    counts = rng.poisson(2, size=(30, 12)) + 1
    counts[:15, :6] += 8
    counts[15:, 6:] += 8
    primitive = ad.AnnData(
        X=sparse.csr_matrix(counts),
        obs=pd.DataFrame(
            {
                "study": ["one"] * 15 + ["two"] * 15,
                "sample": ["a"] * 15 + ["b"] * 15,
                "age": [30.0] * 15 + [60.0] * 15,
                "n_cells_in_sample": [15] * 30,
                "harmonized_celltype": ["Naive CD4 T cell"] * 30,
                "aifi_l1_parent_for_l2": ["T cell"] * 30,
            },
            index=[f"cell-{index}" for index in range(30)],
        ),
        var=pd.DataFrame(index=[f"gene-{index}" for index in range(12)]),
    )
    input_path = tmp_path / "type.h5ad"
    primitive.write_h5ad(input_path)
    observed = {}

    def fake_harmony(adata, key, *, basis, adjusted_basis, random_state, **kwargs):
        observed.update({"key": key, "basis": basis, "adjusted_basis": adjusted_basis, **kwargs})
        adata.obsm[adjusted_basis] = adata.obsm[basis].copy()
        return {"method": "harmony", "implementation": "harmonypy"}

    def all_genes_are_hvg(adata, **kwargs):
        adata.var["highly_variable"] = True

    def two_clusters(adata, *, key_added, **kwargs):
        adata.obs[key_added] = ["0"] * 15 + ["1"] * 15

    monkeypatch.setattr("pbmc_pipeline.cell_type._harmony_integrate", fake_harmony)
    monkeypatch.setattr(sc.pp, "highly_variable_genes", all_genes_are_hvg)
    monkeypatch.setattr(sc.tl, "leiden", two_clusters)
    pipeline = {
        "tissues": PIPELINE["tissues"],
        "processing": {
            "output_compression": "gzip", "target_sum": 10_000,
            "hvg": {"min_mean": 0.0125, "min_disp": 0.5},
            "exclude_vdj_regex": "^$", "neighbors": {"n_neighbors": 10, "n_pcs": 5},
            "harmony": {"epsilon_harmony": 0.0001, "max_iter_harmony": 20},
            "random_seed": 42,
        },
        "cell_type_analysis": {
            "min_cells": 5, "clustering": {"resolution": 0.5},
            "l2_parent_l1": {"Naive CD4 T cell": "T cell"},
            "integration": {"method": "harmony", "batch_key": "study", "adjusted_basis": "X_pca_harmony"},
        },
    }

    report = analyse_cell_type(input_path, tmp_path / "analysis", pipeline, tissue="blood")
    analysed = ad.read_h5ad(tmp_path / "analysis" / "analysis.h5ad")

    assert report["status"] == "complete"
    assert observed == {
        "key": "study", "basis": "X_pca", "adjusted_basis": "X_pca_harmony",
        "epsilon_harmony": 0.0001, "max_iter_harmony": 20,
    }
    assert {"X_pca", "X_pca_harmony", "X_umap"}.issubset(analysed.obsm)
    assert analysed.varm["PCs"].shape == (12, 5)
    assert analysed.var["used_for_local_pca"].all()
    assert len(analysed.uns["pca"]["variance_ratio"]) == 5
    assert analysed.uns["neighbors"]["params"]["use_rep"] == "X_pca_harmony"
    markers = pd.read_csv(tmp_path / "analysis" / "markers.tsv", sep="\t")
    assert markers["logfoldchanges"].notna().all()
    assert len(pd.read_csv(tmp_path / "analysis" / "pc_age_correlations.tsv", sep="\t")) == 5
