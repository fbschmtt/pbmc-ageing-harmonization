from __future__ import annotations

from pathlib import Path
from runpy import run_path

import anndata as ad
import numpy as np
import pandas as pd

_h5ad_pairs = run_path(
    Path(__file__).resolve().parents[1] / "scripts/audit_gene_annotations.py"
)["_h5ad_pairs"]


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
