"""Validate the disjoint-sample contract for shards of one study."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


class ShardValidationError(ValueError):
    """A study's shards cannot be processed independently."""


def validate_feature_universes(study_id: str, paths: dict[str, Path], features: dict,
                               counts_source: str) -> None:
    """Check repaired feature names without loading any expression matrix."""
    if len(paths) < 2:
        return
    import anndata as ad
    import h5py

    from .gene_annotations import feature_labels

    expected = None
    first_shard = None
    for shard, path in paths.items():
        with h5py.File(path, "r") as handle:
            var = ad.io.read_elem(handle["raw/var" if counts_source == "raw" else "var"])
        data = ad.AnnData(var=var)
        names = feature_labels(data.var, features)
        missing = names.isna() | names.str.strip().eq("")
        if missing.any():
            names = names.copy()
            names.loc[missing] = pd.Series(data.var_names.astype(str), index=names.index).loc[missing]
        if names.isna().any() or names.astype(str).str.strip().isin(["", "<NA>", "nan", "None"]).any():
            raise ShardValidationError(f"{study_id}/{shard}: unresolved feature names")
        if names.duplicated().any() and features.get("duplicate_policy", "error") != "sum":
            raise ShardValidationError(f"{study_id}/{shard}: duplicate feature names")
        observed = frozenset(names.astype(str))
        if expected is not None and observed != expected:
            raise ShardValidationError(f"{study_id}: incompatible gene universes in shards {first_shard} and {shard}")
        expected, first_shard = observed, shard


def validate_shard_metadata(study_id: str, shards: dict[str, Path]) -> dict:
    """Require each cell, sample, and one-to-one subject identity in one shard."""
    if not shards or len(set(shards.values())) != len(shards):
        raise ShardValidationError("Shard inputs must be nonempty and distinct")
    sample_owner: dict[str, str] = {}
    subject_owner: dict[str, str] = {}
    cell_owner: dict[str, str] = {}
    summary = []
    for shard_id, path in shards.items():
        metadata = pd.read_csv(
            path, usecols=["cell_id", "sample", "subject", "study"], dtype="string",
            keep_default_na=False, na_values=[""],
        )
        if metadata.empty:
            raise ShardValidationError(f"{study_id}/{shard_id}: empty metadata")
        if metadata[["cell_id", "sample", "subject", "study"]].isna().any().any():
            raise ShardValidationError(f"{study_id}/{shard_id}: missing identity")
        if metadata["study"].ne(study_id).any():
            raise ShardValidationError(f"{study_id}/{shard_id}: study identity mismatch")
        for column, owners in (
            ("sample", sample_owner), ("subject", subject_owner), ("cell_id", cell_owner),
        ):
            values = metadata[column].unique()
            if any(not value.strip() for value in values):
                raise ShardValidationError(f"{study_id}/{shard_id}: blank {column}")
            overlaps = [(value, owners[value]) for value in values if value in owners]
            if overlaps:
                details = ", ".join(f"{value} ({other}, {shard_id})" for value, other in overlaps[:10])
                raise ShardValidationError(f"{study_id}: overlapping {column} across shards: {details}")
            owners.update({value: shard_id for value in values})
        if not metadata["cell_id"].is_unique:
            raise ShardValidationError(f"{study_id}/{shard_id}: duplicate cell_id")
        summary.append({"shard": shard_id, "cells": len(metadata),
                        "samples": int(metadata["sample"].nunique()),
                        "subjects": int(metadata["subject"].nunique())})
    return {"schema_version": 1, "study": study_id, "status": "complete", "shards": summary}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", required=True)
    parser.add_argument("--shards", nargs="+", required=True, help="Shard ID and metadata path separated by =")
    parser.add_argument("--expressions", nargs="+", help="Shard ID and H5AD path separated by =")
    parser.add_argument("--features-json", default="{}")
    parser.add_argument("--counts-source", default="X")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    shards = {}
    for item in args.shards:
        shard, separator, path = item.partition("=")
        if not separator or not shard or not path or shard in shards:
            parser.error("--shards requires unique shard_id=path entries")
        shards[shard] = Path(path)
    result = validate_shard_metadata(args.study, shards)
    if args.expressions:
        expressions = {}
        for item in args.expressions:
            shard, separator, path = item.partition("=")
            if not separator or not shard or not path or shard in expressions:
                parser.error("--expressions requires unique shard_id=path entries")
            expressions[shard] = Path(path)
        if set(expressions) != set(shards):
            parser.error("--expressions must identify the same shards as --shards")
        validate_feature_universes(args.study, expressions, json.loads(args.features_json), args.counts_source)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
