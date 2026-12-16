"""Shared helpers for gene identifiers and configured feature labels."""
from __future__ import annotations

import gzip
import re
from functools import lru_cache
from pathlib import Path

import pandas as pd

ENSEMBL_FEATURE_RE = re.compile(r"^ENS[A-Z]*\d+(?:\.\d+)?$")
ENSEMBL_GENE_ID_RE = re.compile(r"^ENSG\d+(?:\.\d+)?$")
_ID_COLUMNS = {"gene_id", "gene_ids", "ensembl_id", "ensembl_ids"}
_SYMBOL_COLUMNS = {"gene_name", "gene_symbol", "feature_name", "symbol", "gene"}


def feature_labels(var: pd.DataFrame, spec: dict) -> pd.Series:
    """Return source labels after the configured column and split rule."""
    names = (var[spec["source_column"]].astype("string")
             if spec.get("source_column") else pd.Series(var.index, index=var.index, dtype="string"))
    if "split" in spec:
        rule = spec["split"]
        names = names.str.split(rule["separator"]).str[rule["index"]]
    return names


@lru_cache(maxsize=4)
def read_ensembl_gene_records(path: Path) -> dict[str, str | None]:
    """Read gene IDs, including records without a gene_name attribute."""
    opener = gzip.open if path.suffix == ".gz" else open
    symbols: dict[str, str | None] = {}
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            attributes = dict(re.findall(r'([A-Za-z0-9_]+) "([^"]*)"', fields[8]))
            gene_id = attributes.get("gene_id")
            gene_name = attributes.get("gene_name")
            if not gene_id:
                continue
            previous = symbols.setdefault(gene_id, gene_name)
            if previous != gene_name:
                raise ValueError(
                    f"Ensembl GTF has conflicting gene names for {gene_id}: "
                    f"{previous!r} and {gene_name!r}"
                )
    if not symbols:
        raise ValueError(f"No gene_id/gene_name records found in Ensembl GTF: {path}")
    return symbols


@lru_cache(maxsize=4)
def read_ensembl_gtf(path: Path) -> dict[str, str]:
    """Read Ensembl gene stable IDs with their available display symbols."""
    symbols = {gene_id: name for gene_id, name in read_ensembl_gene_records(path).items() if name}
    if not symbols:
        raise ValueError(f"No gene_id/gene_name records found in Ensembl GTF: {path}")
    return symbols


def audit_gene_annotation_pairs(
    var: pd.DataFrame, spec: dict, reference: dict[str, str], *,
    reference_ids: set[str] | None = None,
) -> list[dict[str, object]]:
    """Compare source ID/symbol pairs with their current Ensembl gene names."""
    ids = {column: var[column].astype("string") for column in var.columns
           if column.casefold() in _ID_COLUMNS}
    var_names = pd.Series(var.index.astype(str), index=var.index, dtype="string")
    if not any(var_names.equals(candidate) for candidate in ids.values()):
        ids["var_names"] = var_names
    symbols = {column: var[column].astype("string") for column in var.columns
               if column.casefold() in _SYMBOL_COLUMNS}
    if not var_names.map(_is_ensembl_gene_id).all():
        symbols["var_names"] = var_names
    configured = spec.get("source_column")
    if configured in var.columns:
        symbols[configured] = feature_labels(var, spec)

    audits = []
    for id_source, gene_ids in ids.items():
        for symbol_source, source_symbols in symbols.items():
            if id_source == symbol_source:
                continue
            audit = _compare_gene_symbols(id_source, symbol_source, gene_ids,
                                          source_symbols, reference)
            if audit is not None:
                if reference_ids is not None:
                    unmatched = audit["unmapped_all_ids"]
                    unnamed = [value for value in unmatched if value.rsplit(".", 1)[0] in reference_ids]
                    absent = [value for value in unmatched if value.rsplit(".", 1)[0] not in reference_ids]
                    audit.update({
                        "unnamed_reference_ids": len(unnamed),
                        "absent_reference_ids": len(absent),
                        "unnamed_reference_examples": unnamed[:10],
                        "absent_reference_examples": absent[:10],
                    })
                del audit["unmapped_all_ids"]
                audits.append(audit)
    return audits


def _is_ensembl_gene_id(value: object) -> bool:
    return bool(ENSEMBL_GENE_ID_RE.fullmatch(str(value)))


def _reference_symbol(gene_id: str, reference: dict[str, str]) -> str | None:
    if gene_id in reference:
        return reference[gene_id]
    # Stable IDs can carry a version suffix in some source annotations.
    return reference.get(gene_id.rsplit(".", 1)[0]) if "." in gene_id else None


def _compare_gene_symbols(
    id_source: str,
    symbol_source: str,
    gene_ids: pd.Series,
    source_symbols: pd.Series,
    reference: dict[str, str],
) -> dict[str, object] | None:
    frame = pd.DataFrame({"gene_id": gene_ids.astype("string"),
                          "source_symbol": source_symbols.astype("string")})
    frame = frame.dropna()
    frame = frame[frame["gene_id"].str.fullmatch(ENSEMBL_GENE_ID_RE, na=False)]
    frame = frame[frame["source_symbol"].str.strip().ne("")].drop_duplicates()
    if frame.empty:
        return None
    frame["ensembl_symbol"] = frame["gene_id"].map(
        lambda value: _reference_symbol(str(value), reference)
    )
    comparable = frame[frame["ensembl_symbol"].notna()]
    mismatch = comparable[
        comparable["source_symbol"].str.casefold()
        != comparable["ensembl_symbol"].str.casefold()
    ]
    unmapped = frame[frame["ensembl_symbol"].isna()]
    return {
        "id_source": id_source,
        "symbol_source": symbol_source,
        "unique_id_symbol_pairs": len(frame),
        "matched_to_ensembl": len(comparable),
        "mismatches": len(mismatch),
        "mismatch_fraction": len(mismatch) / len(comparable) if len(comparable) else None,
        "unmapped_ids": int(unmapped["gene_id"].nunique()),
        "mismatch_examples": [
            {"gene_id": row.gene_id, "source_symbol": row.source_symbol,
             "ensembl_symbol": row.ensembl_symbol}
            for row in mismatch.head(10).itertuples(index=False)
        ],
        "unmapped_examples": unmapped["gene_id"].drop_duplicates().head(10).tolist(),
        "unmapped_all_ids": unmapped["gene_id"].drop_duplicates().tolist(),
    }
