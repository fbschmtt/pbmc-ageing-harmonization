"""Deterministic, backed input fixture generation for sharded studies."""
from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd


def select_fixture_indices(obs: pd.DataFrame, cells: int, seed: int,
                           label_column: str | None = None) -> np.ndarray:
    """Sample cells, retaining at least one of every observed reference label."""
    if cells < 1:
        raise ValueError("Fixture cell count must be positive")
    rng = np.random.default_rng(seed)
    selected = []
    if label_column is not None:
        if label_column not in obs or obs[label_column].isna().any():
            raise ValueError("Fixture reference labels are missing")
        groups = obs[label_column].astype(str).to_numpy()
        labels = sorted(set(groups))
        if len(labels) > cells:
            raise ValueError("Fixture cell count is smaller than the number of reference labels")
        selected = [int(rng.choice(np.flatnonzero(groups == label))) for label in labels]
    if len(obs) <= cells:
        return np.arange(len(obs))
    remaining = np.setdiff1d(np.arange(len(obs)), selected, assume_unique=False)
    extra = rng.choice(remaining, size=cells - len(selected), replace=False)
    return np.sort(np.concatenate([np.asarray(selected, dtype=int), extra]))


def create_h5ad_fixture(source: Path, target: Path, cells: int, seed: int,
                        *, label_column: str | None = None, overwrite: bool = False) -> bool:
    """Read and sample one H5AD in backed mode, preserving its source metadata."""
    if target.exists() and not overwrite:
        return False
    data = ad.read_h5ad(source, backed="r")
    try:
        indices = select_fixture_indices(data.obs, cells, seed, label_column)
        subset = data[indices].to_memory()
    finally:
        data.file.close()
    target.parent.mkdir(parents=True, exist_ok=True)
    subset.write_h5ad(target, compression="gzip")
    return True
