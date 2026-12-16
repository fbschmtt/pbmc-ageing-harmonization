from __future__ import annotations

from pathlib import Path
from runpy import run_path

import anndata as ad
import numpy as np
import pandas as pd

_h5ad_pairs = run_path(
    Path(__file__).resolve().parents[1] / "scripts/audit_gene_annotations.py"
)["_h5ad_pairs"]


def test_reference_audit_distinguishes_unnamed_from_absent_ids(tmp_path):
    import json

    from pbmc_pipeline.harmonize import _gene_annotation_audit

    (tmp_path / "config").mkdir()
    (tmp_path / "config/input_sources.json").write_text(json.dumps({
        "artifacts": [{"id": "ensembl_human_grch38_gtf", "path": "genes.gtf"}],
    }))
    (tmp_path / "genes.gtf").write_text(
        '1\tEnsembl\tgene\t1\t10\t.\t+\t.\tgene_id "ENSG1"; gene_name "GENE1";\n'
        '1\tEnsembl\tgene\t11\t20\t.\t+\t.\tgene_id "ENSG2";\n'
    )
    var = pd.DataFrame({"gene_id": ["ENSG1", "ENSG2", "ENSG3"],
                        "symbol": ["GENE1", "ENSG2", "ENSG3"]})
    result = _gene_annotation_audit(tmp_path, var, {"source_column": "symbol"}, {})
    pair = result["pairs"][0]
    assert pair["unnamed_reference_ids"] == 1
    assert pair["absent_reference_ids"] == 1
    assert pair["unmapped_ids"] == 2
    mapping = _gene_annotation_audit(
        tmp_path, var, {"source_column": "symbol"},
        {"input_files": {"feature_annotation": {"path": "genes.gtf"}}},
    )["mapping"]
    assert mapping["unnamed_reference_ids"] == 1
    assert mapping["absent_reference_ids"] == 1


def test_annotation_audit_compares_gene_ids_with_symbol_var_names(tmp_path):
    path = tmp_path / "study.h5ad"
    ad.AnnData(
        X=np.array([[1, 2]]),
        var=pd.DataFrame(
            {"gene_ids": ["ENSG00000000001", "ENSG00000000002"]},
            index=["GENE1", "STALE_SYMBOL"],
        ),
    ).write_h5ad(path)

    rows = _h5ad_pairs(
        "example",
        {"features": {}},
        path,
        {"ENSG00000000001": "GENE1", "ENSG00000000002": "GENE2"},
    )

    assert len(rows) == 1
    assert rows[0]["id_source"] == "gene_ids"
    assert rows[0]["symbol_source"] == "var_names"
    assert rows[0]["matched_to_ensembl"] == 2
    assert rows[0]["mismatches"] == 1
    assert "ENSG00000000002:STALE_SYMBOL->GENE2" in rows[0]["mismatch_examples"]
