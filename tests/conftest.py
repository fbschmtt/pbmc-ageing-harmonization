"""Small cross-module fixtures. Keep scientific imports local to the tests that need them."""
import pytest


@pytest.fixture
def literal_ids():
    """Distinct biological IDs that CSV readers can coerce to numbers or missing data."""
    return ["001", "1", "NA"]


@pytest.fixture
def two_study_counts():
    """Study A measured a zero for G. Study B never measured H. Both use sample 1."""
    import anndata as ad
    import pandas as pd
    from scipy import sparse

    obs = pd.DataFrame({
        "study": ["a", "a", "b", "b", "a"],
        "sample": ["1", "2", "1", "4", "5"],
        "age": [20, 29, 25, 30, 22],
        "n_cells": [10, 12, 20, 20, 2],
        "total_counts": [100, 100, 100, 100, 100],
        "sex": ["female", "not_provided", "male", "male", "male"],
    }, index=["x1", "x2", "x3", "x4", "x5"])
    var = pd.DataFrame({"available_in_a": [True, True], "available_in_b": [True, False]}, index=["G", "H"])
    counts = sparse.csr_matrix([[10, 90], [0, 100], [40, 0], [100, 0], [80, 20]])
    return ad.AnnData(counts, obs=obs, var=var)
