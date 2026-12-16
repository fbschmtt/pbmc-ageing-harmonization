import pandas as pd

from pbmc_pipeline.covariates import (
    categorical_contrast_label,
    categorical_levels,
    normalize_cmv_status,
    normalize_smoking_status,
)
from pbmc_pipeline.reporting import (
    aifi_l2_concordance,
    alzheimer_age_scope,
    count_studies_with_contrast,
    gene_presence_indicators,
    pseudobulk_celltype_fractions,
    sample_cell_type_fractions,
    sample_cluster_fractions,
    signed_value_at_largest_absolute_magnitude,
    tissue_report_label,
)


def test_alzheimer_age_scope_uses_fitted_cutoff_then_config():
    assert alzheimer_age_scope({'age_bin_support': {'strict_age_cutoff_exclusive': 80}}, 90) == (
        'older than 20 and younger than 80'
    )
    assert alzheimer_age_scope({}, 85) == 'older than 20 and younger than 85'


def test_count_studies_with_contrast_counts_distinct_contrast_fits():
    results = pd.DataFrame({"study": ["a", "a", "b", "c", None],
                            "contrast": ["per hour", "per hour", "per hour", "age", "per hour"]})
    assert count_studies_with_contrast(results, "per hour") == 2
    assert count_studies_with_contrast(results, "age") == 1
    assert count_studies_with_contrast(results, "other") == 0
    assert count_studies_with_contrast(pd.DataFrame(), "age") == 0


def test_tissue_report_label_describes_single_mixed_and_missing_tissues():
    assert tissue_report_label(pd.DataFrame({"tissue": ["brain", "brain"]})) == "Brain"
    assert tissue_report_label(pd.DataFrame({"tissue": ["brain", "blood"]})) == "Blood, brain"
    assert tissue_report_label(pd.DataFrame({"tissue": [None, "brain"]})) == "Brain, unknown"
    assert tissue_report_label(pd.DataFrame(index=[0])) == "Unknown"


def test_categorical_reference_levels_are_explicit_and_cmv_labels_are_harmonized():
    cmv = normalize_cmv_status(pd.Series(["Positive", "Negative", "no", "yes"]))
    smoking = normalize_smoking_status(
        pd.Series([" YES ", "no", "not_provided", "former"])
    )

    assert cmv.tolist() == ["yes", "no", "no", "yes"]
    assert smoking.iloc[:2].tolist() == ["yes", "no"]
    assert smoking.iloc[2:].isna().all()
    assert categorical_levels("sex", pd.Series(["male", "female"])) == ["female", "male"]
    assert categorical_levels("cmv", cmv) == ["no", "yes"]
    assert categorical_levels("smoking_status", pd.Series(["yes", "no"])) == ["no", "yes"]
    assert categorical_contrast_label("sex", "male", "female") == "SEX: male vs female"
    assert categorical_contrast_label("cmv", "yes", "no") == "CMV: yes vs no"
    assert categorical_contrast_label(
        "smoking_status", "yes", "no"
    ) == "SMOKING STATUS: yes vs no"


def test_signed_largest_magnitude_retains_direction_and_ignores_invalid_values():
    values = pd.Series([1.4, -3.2, 2.7, float("nan"), float("inf"), "invalid"])

    assert signed_value_at_largest_absolute_magnitude(values) == -3.2


def test_gene_presence_indicators_uses_merge_provenance_columns():
    var = pd.DataFrame({"available_in_b": [True, False], "available_in_a": [True, True], "other": [1, 2]})
    indicators = gene_presence_indicators(var)
    assert indicators.columns.tolist() == ["a", "b"]
    assert indicators.iloc[1].tolist() == [True, False]


def test_aifi_l2_concordance_normalizes_per_study_label():
    obs = pd.DataFrame({
        "aifi_l2_majority": ["T", "T", "B"],
        "benchmark_harmony_aifi_l2_majority": ["T", "B", "B"],
    })
    matrix = aifi_l2_concordance(obs, "benchmark_harmony_aifi_l2_majority")
    assert matrix.loc["T", "T"] == 0.5
    assert matrix.loc["B", "B"] == 1.0


def test_pseudobulk_celltype_fractions_weights_each_row_by_cell_count():
    obs = pd.DataFrame({
        "study": ["one", "one", "one"],
        "harmonized_celltype": ["T", "T", "B"],
        "n_cells": [90, 10, 100],
    })

    fractions = pseudobulk_celltype_fractions(obs)

    assert fractions.loc["one", "T"] == 0.5
    assert fractions.loc["one", "B"] == 0.5


def test_sample_cell_type_fractions_uses_retained_pbmc_denominator():
    adata = type("Adata", (), {})()
    adata.obs = pd.DataFrame({
        "study": ["one", "one", "two"],
        "sample": ["a", "a", "b"],
        "age": [30.0, 30.0, 60.0],
        "n_cells_in_sample": [10, 10, 4],
    })

    fractions = sample_cell_type_fractions(
        adata,
        denominator="n_cells_in_sample",
        fraction_name="fraction_of_retained_pbmc",
    )

    assert fractions["fraction_of_retained_pbmc"].tolist() == [0.2, 0.25]


def test_sample_cell_type_fractions_weights_pseudobulks_and_keeps_zero_counts():
    adata = type("Adata", (), {})()
    adata.obs = pd.DataFrame({
        "study": ["one", "one", "one", "one"],
        "sample": ["positive", "positive", "zero", "below_cutoff"],
        "age": [30.0, 30.0, 40.0, 50.0],
        "n_cells_in_sample_l1_parent": [10, 10, 12, 9],
        "n_cells": [2, 3, 0, 4],
    })

    fractions = sample_cell_type_fractions(
        adata,
        denominator="n_cells_in_sample_l1_parent",
        fraction_name="fraction_within_parent",
        min_denominator_cells=10,
        count_column="n_cells",
    )

    by_sample = fractions.set_index("sample")
    assert by_sample["n_cells_type"].to_dict() == {"positive": 5, "zero": 0}
    assert by_sample["fraction_within_parent"].to_dict() == {
        "positive": 0.5,
        "zero": 0.0,
    }


def test_sample_cluster_fractions_are_within_the_split_cell_type():
    adata = type("Adata", (), {})()
    adata.obs = pd.DataFrame({
        "study": ["one"] * 3,
        "sample": ["a"] * 3,
        "age": [30.0] * 3,
        "cluster": ["0", "0", "1"],
    })

    fractions = sample_cluster_fractions(adata)

    assert fractions.set_index("cluster")["fraction_within_cell_type"].to_dict() == {"0": 2 / 3, "1": 1 / 3}


def test_fraction_helpers_exclude_samples_below_the_minimum_denominator():
    adata = type("Adata", (), {})()
    adata.obs = pd.DataFrame({
        "study": ["one"] * 11,
        "sample": ["included"] * 10 + ["excluded"],
        "age": [30.0] * 10 + [60.0],
        "n_cells_in_sample": [10] * 10 + [1],
        "cluster": ["0"] * 10 + ["1"],
    })

    cell_type = sample_cell_type_fractions(
        adata,
        denominator="n_cells_in_sample",
        fraction_name="fraction",
        min_denominator_cells=10,
    )
    clusters = sample_cluster_fractions(adata, min_denominator_cells=10)

    assert cell_type["sample"].tolist() == ["included"]
    assert clusters["sample"].unique().tolist() == ["included"]


def test_cluster_fractions_include_zero_for_eligible_samples_without_a_cluster():
    adata = type("Adata", (), {})()
    adata.obs = pd.DataFrame({
        "study": ["one"] * 4,
        "sample": ["a", "a", "b", "b"],
        "age": [30.0, 30.0, 50.0, 50.0],
        "cluster": ["0", "0", "1", "1"],
    })
    result = sample_cluster_fractions(adata, min_denominator_cells=2)
    assert result.set_index(["sample", "cluster"])["fraction_within_cell_type"].to_dict() == {
        ("a", "0"): 1.0, ("a", "1"): 0.0, ("b", "0"): 0.0, ("b", "1"): 1.0,
    }
