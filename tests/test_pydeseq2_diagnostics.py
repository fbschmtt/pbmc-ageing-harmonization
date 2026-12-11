from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.stats import f

from pbmc_pipeline.pydeseq2_diagnostics import (
    cook_gene_sample_diagnostics,
    cook_replacement_counts,
    fitted_means_from_final_coefficients,
)


def _fitted_dataset(*, refit_cooks_attribute=None):
    n_samples = 8
    design = pd.DataFrame({
        "Intercept": np.ones(n_samples),
        "age": np.linspace(-1.0, 1.0, n_samples),
    })
    size_factors = np.ones(n_samples)
    counts = np.column_stack((np.arange(1, 8, dtype=float).tolist() + [1000.0],
                              np.arange(2, 10, dtype=float)))
    cutoff = f.ppf(0.99, design.shape[1], n_samples - design.shape[1])
    cooks = np.zeros_like(counts)
    cooks[0, 0] = cutoff + 1.0
    cooks[1, 0] = cutoff + 1.0
    cooks[2, 1] = cutoff + 1.0
    dataset = SimpleNamespace(
        n_vars=2,
        var_names=pd.Index(["GENE1", "GENE2"]),
        X=counts,
        obs=pd.DataFrame({
            "size_factors": size_factors,
            "replaceable": [True, False, True, True, True, True, True, True],
            "study": ["study_a"] * n_samples,
            "study_site": ["site_a"] * n_samples,
            "sample": [f"sample_{i}" for i in range(n_samples)],
            "age": np.arange(n_samples, dtype=float),
        }, index=[f"pb_{i}" for i in range(n_samples)]),
        var=pd.DataFrame({"replaced": [True, True], "refitted": [True, True]},
                         index=["GENE1", "GENE2"]),
        obsm={"design_matrix": design},
        varm={"LFC": pd.DataFrame(
            [[2.0, 0.5], [1.0, -0.25]],
            index=["GENE1", "GENE2"], columns=design.columns,
        )},
        layers={"cooks": cooks},
    )
    if refit_cooks_attribute is not None:
        dataset.refit_cooks = refit_cooks_attribute
    return dataset, cutoff


def test_fitted_means_use_current_coefficients_and_size_factors() -> None:
    dataset, _ = _fitted_dataset()
    dataset.obsm["_mu_LFC"] = np.full((8, 2), 999.0)

    observed = fitted_means_from_final_coefficients(dataset)
    expected = np.exp(
        dataset.obsm["design_matrix"].to_numpy()
        @ dataset.varm["LFC"].to_numpy().T
    ) * dataset.obs["size_factors"].to_numpy()[:, None]

    np.testing.assert_allclose(observed, expected)
    assert not np.all(observed == dataset.obsm["_mu_LFC"])


def test_cook_counts_from_cached_anndata_distinguish_flags_from_replacements() -> None:
    dataset, cutoff = _fitted_dataset()

    counts = cook_replacement_counts(dataset).set_index("gene")
    assert counts.loc["GENE1", "n_cook_outlier_samples"] == 2
    assert counts.loc["GENE1", "n_cook_replaced"] == 1
    assert counts.loc["GENE2", "n_cook_outlier_samples"] == 1
    assert counts.loc["GENE2", "n_cook_replaced"] == 1

    samples = cook_gene_sample_diagnostics(dataset, "GENE1")
    assert samples.loc[0, "cook_outlier"]
    assert samples.loc[0, "count_replaced"]
    assert samples.loc[0, "replacement_count"] == 4
    assert samples.loc[1, "cook_outlier"]
    assert not samples.loc[1, "count_replaced"]
    assert pd.isna(samples.loc[1, "replacement_count"])
    assert samples["cooks_cutoff"].eq(cutoff).all()


def test_disabled_cook_refitting_reports_no_replaced_counts() -> None:
    dataset, _ = _fitted_dataset(refit_cooks_attribute=False)

    counts = cook_replacement_counts(dataset)

    assert counts["n_cook_outlier_samples"].sum() == 3
    assert counts["n_cook_replaced"].sum() == 0
