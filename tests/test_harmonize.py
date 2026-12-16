import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from pbmc_pipeline.harmonize import (
    _harmony_integrate,
    _repair_features,
    harmonize_study,
)

ROOT = Path(__file__).resolve().parents[1]


def _schema():
    return json.loads((ROOT / "config/harmonized_obs_schema.json").read_text())


def _prepared_metadata(schema, index):
    metadata = {
        column: [0.0 if expected_type == "float" else "not_provided"] * len(index)
        for column, expected_type in schema["required"].items()
    }
    metadata.update({
        "study": ["test"] * len(index), "tissue": ["blood"] * len(index),
        "study_celltype": ["unknown"] * len(index),
        "sample": ["sample_1", "sample_2"], "subject": ["subject_1", "subject_2"],
        "batch_single_cell": ["batch_1", "batch_2"],
    })
    return pd.DataFrame(metadata, index=pd.Index(index, name="cell_id"))


def test_harmonized_output_keeps_only_selected_counts_in_x(tmp_path, monkeypatch):
    source = ad.AnnData(
        X=np.array([[0.1, 0.2], [0.3, 0.4]], dtype=np.float32),
        obs=pd.DataFrame(index=["cell_a", "cell_b"]),
        var=pd.DataFrame(index=["gene_a", "gene_b"]),
    )
    source.raw = source.copy()
    counts = np.array([[1, 2], [3, 4]], dtype=np.int32)
    source.layers["counts"] = counts
    source.layers["normalized"] = source.X.copy()
    expression = tmp_path / "source.h5ad"
    source.write_h5ad(expression)

    schema = _schema()
    prepared_path = tmp_path / "prepared.csv.gz"
    prepared = _prepared_metadata(schema, source.obs_names)
    prepared["study_doi"] = "10.0000/test"
    prepared.to_csv(prepared_path, compression="infer")
    output = tmp_path / "harmonized.h5ad"
    monkeypatch.setattr("pbmc_pipeline.harmonize._annotate_celltypist", lambda *args: {})
    harmonize_study(
        ROOT,
        "test",
        {
            "publication_doi": "10.0000/test", "tissue": "blood", "counts_source": "layer:counts",
            "features": {"duplicate_policy": "error"},
            "preparation": {"allow_cell_subset": False},
            "annotation": {"method": "celltypist", "levels": ["l3"]},
        },
        {"processing": {"output_compression": "gzip"}},
        schema,
        input_path=expression,
        prepared_obs_path=prepared_path,
        output_path=output,
        report_path=tmp_path / "report.json",
    )

    result = ad.read_h5ad(output)
    assert np.array_equal(result.X, counts)
    assert result.raw is None
    assert list(result.layers) == []
    assert result.obs["total_counts"].tolist() == [3, 7]
    assert result.obs["n_genes_by_counts"].tolist() == [2, 2]
    assert result.obs["percent_mito"].tolist() == [0.0, 0.0]
    assert isinstance(result.obs["study_doi"].dtype, pd.CategoricalDtype)
    assert result.obs["study_doi"].cat.categories.tolist() == ["10.0000/test"]
    assert json.loads((tmp_path / "report.json").read_text())["tissue"] == "blood"


def test_harmonization_report_records_ensembl_symbol_discrepancies(tmp_path, monkeypatch):
    source = ad.AnnData(
        X=np.array([[1, 2, 3], [4, 5, 6]], dtype=np.int32),
        obs=pd.DataFrame(index=["cell_a", "cell_b"]),
        var=pd.DataFrame({
            "gene_id": ["ENSG1", "ENSG2", "ENSG3"],
            "gene_symbol": ["OLD_SYMBOL", "RIGHT_SYMBOL", "ENSG3"],
        }, index=["ENSG1", "ENSG2", "ENSG3"]),
    )
    expression = tmp_path / "source.h5ad"
    source.write_h5ad(expression)
    prepared_path = tmp_path / "prepared.csv.gz"
    prepared = _prepared_metadata(_schema(), source.obs_names)
    prepared["study_doi"] = "10.0000/test"
    prepared.to_csv(prepared_path, compression="infer")
    reference_path = tmp_path / "input_data/ensembl/genes.gtf"
    reference_path.parent.mkdir(parents=True)
    reference_path.write_text(
        '1\tEnsembl\tgene\t1\t10\t.\t+\t.\tgene_id "ENSG1"; gene_name "NEW_SYMBOL";\n'
        '1\tEnsembl\tgene\t11\t20\t.\t+\t.\tgene_id "ENSG2"; gene_name "RIGHT_SYMBOL";\n'
    )
    (tmp_path / "config").mkdir()
    (tmp_path / "config/input_sources.json").write_text(json.dumps({
        "artifacts": [{
            "id": "ensembl_human_grch38_gtf",
            "path": "input_data/ensembl/genes.gtf",
            "source_page": "https://example.test/ensembl",
        }],
    }))
    report_path = tmp_path / "report.json"
    monkeypatch.setattr("pbmc_pipeline.harmonize._annotate_celltypist", lambda *args: {})

    harmonize_study(
        tmp_path, "test", {
            "publication_doi": "10.0000/test", "tissue": "blood", "counts_source": "X",
            "features": {"source_column": "gene_symbol", "duplicate_policy": "error"},
            "preparation": {"allow_cell_subset": False},
            "annotation": {"method": "celltypist", "levels": ["l3"]},
        },
        {"processing": {"output_compression": "gzip"}}, _schema(),
        input_path=expression, prepared_obs_path=prepared_path,
        output_path=tmp_path / "harmonized.h5ad", report_path=report_path,
    )

    audit = json.loads(report_path.read_text())["gene_annotation_audit"]
    assert audit["status"] == "complete"
    assert audit["reference"]["name"] == "Ensembl 116 GRCh38"
    assert audit["pairs"] == [{
        "id_source": "gene_id", "symbol_source": "gene_symbol",
        "unique_id_symbol_pairs": 3, "matched_to_ensembl": 2, "mismatches": 1,
        "mismatch_fraction": 0.5, "unmapped_ids": 1,
        "unnamed_reference_ids": 0, "absent_reference_ids": 1,
        "unnamed_reference_examples": [], "absent_reference_examples": ["ENSG3"],
        "mismatch_examples": [{
            "gene_id": "ENSG1", "source_symbol": "OLD_SYMBOL",
            "ensembl_symbol": "NEW_SYMBOL",
        }],
        "unmapped_examples": ["ENSG3"],
    }]


def test_harmonization_report_separates_reference_generated_symbols_from_source_symbols(tmp_path):
    from pbmc_pipeline.harmonize import _gene_annotation_audit

    reference_path = tmp_path / "input_data/ensembl/genes.gtf"
    reference_path.parent.mkdir(parents=True)
    reference_path.write_text(
        '1\tEnsembl\tgene\t1\t10\t.\t+\t.\tgene_id "ENSG1"; gene_name "GENE1";\n'
    )
    (tmp_path / "config").mkdir()
    (tmp_path / "config/input_sources.json").write_text(json.dumps({
        "artifacts": [{
            "id": "ensembl_human_grch38_gtf",
            "path": "input_data/ensembl/genes.gtf",
        }],
    }))
    var = pd.DataFrame({
        "gene_id": ["ENSG1", "ENSG2"],
        "feature_name": ["GENE1", "ENSG2"],
    }, index=["ENSG1", "ENSG2"])

    audit = _gene_annotation_audit(
        tmp_path, var, {"source_column": "feature_name"},
        {"input_files": {"feature_annotation": {"path": "input_data/ensembl/genes.gtf"}}},
    )

    assert audit["status"] == "reference_mapping"
    assert audit["mapping"] == {
        "id_source": "gene_id", "unique_gene_ids": 2, "mapped_gene_ids": 1,
        "unmapped_gene_ids": 1, "unmapped_examples": ["ENSG2"],
        "unnamed_reference_ids": 0, "absent_reference_ids": 1,
        "unnamed_reference_examples": [], "absent_reference_examples": ["ENSG2"],
    }


def test_feature_repair_clears_stale_gene_id_index_name_before_write(tmp_path):
    source = ad.AnnData(
        X=np.array([[1, 2]], dtype=np.int32),
        var=pd.DataFrame(
            {"gene_id": ["ENSG1", "ENSG2"], "gene_symbol": ["A", "B"]},
            index=pd.Index(["ENSG1", "ENSG2"], name="gene_id"),
        ),
    )

    repaired, _ = _repair_features(
        source, {"source_column": "gene_symbol", "duplicate_policy": "error"}
    )

    assert repaired.var_names.tolist() == ["A", "B"]
    assert repaired.var_names.name is None
    repaired.write_h5ad(tmp_path / "repaired.h5ad")


def test_harmony2_adapter_keeps_the_scanpy_cells_by_pcs_orientation():
    adata = ad.AnnData(
        X=np.ones((40, 2)),
        obs=pd.DataFrame(
            {"study": ["one"] * 20 + ["two"] * 20},
            index=[f"cell_{index}" for index in range(40)],
        ),
    )
    adata.obsm["X_pca"] = np.random.default_rng(42).normal(size=(40, 5)).astype(np.float32)

    details = _harmony_integrate(
        adata,
        "study",
        basis="X_pca",
        adjusted_basis="X_pca_harmony",
        random_state=42,
    )

    assert adata.obsm["X_pca_harmony"].shape == adata.obsm["X_pca"].shape
    assert details["implementation"] == "harmonypy"


def test_celltypist_prediction_resolves_configured_reference(tmp_path, monkeypatch):
    import sys
    from types import SimpleNamespace

    from pbmc_pipeline.harmonize import _predict_celltypist

    data = ad.AnnData(X=np.ones((2, 1)), obs=pd.DataFrame(index=["a", "b"]))
    data.uns["neighbors"] = {"params": {}}
    loaded = []

    def load(path):
        loaded.append(path)
        return path

    def annotate(adata, model, majority_voting):
        assert majority_voting
        label = "broad type" if model.endswith("l1.pkl") else "canonical type"
        return SimpleNamespace(predicted_labels=pd.DataFrame(
            {"majority_voting": [label, label]}, index=adata.obs_names
        ))

    monkeypatch.setitem(sys.modules, "celltypist", SimpleNamespace(
        models=SimpleNamespace(Model=SimpleNamespace(load=load)), annotate=annotate
    ))
    pipeline = {"models": {"broad": "some-l1.pkl", "fine": "some-l2.pkl"},
                "annotation_references": {"custom": {
                    "kind": "pretrained", "label_prefix": "custom",
                    "model_keys": {"l1": "broad", "l2": "fine"},
                    "canonical_prediction": "l2"}}}
    _predict_celltypist(
        data, {"levels": ["l1", "l2"], "reference": "custom"}, pipeline, tmp_path, "demo"
    )
    assert loaded == [str(tmp_path / "some-l1.pkl"), str(tmp_path / "some-l2.pkl")]
    assert data.obs["custom_l1_majority"].tolist() == ["broad type"] * 2
    assert data.obs["custom_l2_majority"].tolist() == ["canonical type"] * 2
    assert data.obs["harmonized_celltype"].tolist() == ["canonical type"] * 2
