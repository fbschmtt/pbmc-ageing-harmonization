"""Compare study-provided gene symbols with a versioned Ensembl GTF."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import anndata as ad
import pandas as pd

from pbmc_pipeline.gene_annotations import (
    ENSEMBL_GENE_ID_RE,
    audit_gene_annotation_pairs,
    read_ensembl_gtf,
)
from pbmc_pipeline.source import iter_10x_tar_features


def _reference_symbol(gene_id: str, reference: dict[str, str]) -> str | None:
    if gene_id in reference:
        return reference[gene_id]
    # Ensembl stable IDs may carry a version suffix in some H5AD annotations.
    return reference.get(gene_id.rsplit(".", 1)[0]) if "." in gene_id else None


def _h5ad_pairs(study_id: str, config: dict, path: Path,
                reference: dict[str, str]) -> list[dict]:
    source = ad.read_h5ad(path, backed="r")
    try:
        var = source.var
        return _with_study_id(
            study_id,
            audit_gene_annotation_pairs(var, config.get("features", {}), reference),
        )
    finally:
        source.file.close()


def _feature_table_pairs(study_id: str, features: pd.DataFrame,
                         reference: dict[str, str]) -> list[dict]:
    if features.shape[1] < 2:
        return []
    second_column = features.iloc[:, 1].astype("string")
    if second_column.map(lambda value: bool(ENSEMBL_GENE_ID_RE.fullmatch(str(value)))).all():
        ids = features.iloc[:, 0].astype("string").drop_duplicates()
        ids = ids[ids.map(lambda value: bool(ENSEMBL_GENE_ID_RE.fullmatch(str(value))))]
        mapped = ids.map(lambda value: _reference_symbol(str(value), reference))
        missing = ids[mapped.isna()]
        return [{
            "study": study_id,
            "id_source": "feature_column_1",
            "symbol_source": "Ensembl_reference_lookup",
            "unique_id_symbol_pairs": len(ids),
            "matched_to_ensembl": int(mapped.notna().sum()),
            "mismatches": 0,
            "unmapped_ids": len(missing),
            "mismatch_examples": "",
            "unmapped_examples": "; ".join(missing.head(20)),
        }]
    var = pd.DataFrame({
        "gene_id": features.iloc[:, 0].astype("string").to_numpy(),
        "gene_symbol": features.iloc[:, 1].astype("string").to_numpy(),
    }, index=pd.Index(features.iloc[:, 0].astype(str)))
    return _with_study_id(
        study_id,
        audit_gene_annotation_pairs(var, {"source_column": "gene_symbol"}, reference),
    )


def _with_study_id(study_id: str, pairs: list[dict]) -> list[dict]:
    rows = []
    for pair in pairs:
        rows.append({
            **pair,
            "study": study_id,
            "mismatch_examples": "; ".join(
                f"{item['gene_id']}:{item['source_symbol']}->{item['ensembl_symbol']}"
                for item in pair["mismatch_examples"]
            ),
            "unmapped_examples": "; ".join(pair["unmapped_examples"]),
        })
    return rows


def _audit_one(study_id: str, config: dict, root: Path,
               reference: dict[str, str]) -> list[dict]:
    if config.get("input_format") == "10x_mtx":
        features_path = root / config["input_files"]["features"]
        if not features_path.is_file():
            return []
        features = pd.read_csv(features_path, sep="\t", header=None, dtype="string",
                               keep_default_na=False)
        return _feature_table_pairs(study_id, features, reference)

    path = root / config["input"]
    if path.suffix == ".h5ad" and path.is_file():
        return _h5ad_pairs(study_id, config, path, reference)
    if path.suffix == ".tar" and path.is_file():
        results = []
        for features in iter_10x_tar_features(path):
            features = features.astype("string")
            results.extend(_feature_table_pairs(study_id, features, reference))
        return list({(row["id_source"], row["symbol_source"]): row for row in results}.values())
    return []


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    arguments = parser.parse_args()
    root = arguments.project_root.resolve()
    studies = json.loads((root / "config/studies.json").read_text())["studies"]
    input_sources = json.loads((root / "config/input_sources.json").read_text())["artifacts"]
    reference_artifact = next(a for a in input_sources if a["id"] == "ensembl_human_grch38_gtf")
    reference = read_ensembl_gtf(root / reference_artifact["path"])
    rows = [row for study_id, config in studies.items()
            for row in _audit_one(study_id, config, root, reference)]
    output = arguments.output if arguments.output.is_absolute() else root / arguments.output
    output.parent.mkdir(parents=True, exist_ok=True)
    columns = ["study", "id_source", "symbol_source", "unique_id_symbol_pairs",
               "matched_to_ensembl", "mismatches", "unmapped_ids",
               "mismatch_examples", "unmapped_examples"]
    pd.DataFrame(rows, columns=columns).to_csv(output, sep="\t", index=False,
                                               quoting=csv.QUOTE_MINIMAL)
    print(f"Audited {len(rows)} ID/symbol source pairs; wrote {output}")
    for row in rows:
        print(f"{row['study']} {row['id_source']} vs {row['symbol_source']}: "
              f"{row['mismatches']} mismatches / {row['matched_to_ensembl']} mapped, "
              f"{row['unmapped_ids']} IDs without a reference symbol")


if __name__ == "__main__":
    main()
