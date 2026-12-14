from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from pbmc_pipeline.age_trajectory import prepare_age_trajectory_metadata
from pbmc_pipeline.config import AgeTrajectorySettings, read_json
from pbmc_pipeline.differential_expression import (
    _abundance_parent_map,
    _availability_mask,
    _center_continuous_design_columns,
    _design_with_covariates,
    _fit_per_study_age_models,
    _maximal_per_study_covariates,
    _model_result_path,
    _prepare_developmental_metadata,
    _prepare_metadata,
    _run_model,
    _sample_abundance_input,
    _select_study_optional_covariates,
    _write_age_model_diagnostics,
    combine_cell_type_differential_expression,
    list_pseudobulk_cell_types,
)
from pbmc_pipeline.differential_expression import (
    main as differential_expression_main,
)


def test_per_study_age_model_helper_preserves_order_and_covariate_decisions(
    monkeypatch, tmp_path,
):
    metadata = pd.DataFrame({
        "study": ["study_b", "study_b", "study_a", "study_a"],
        "age": [50, 60, 30, 40],
        "sex": ["female", "male", "female", "male"],
        "log10_total_counts": [4.0, 5.0, 3.0, 4.0],
        "bmi": [20.0, 25.0, 22.0, 27.0],
    })
    calls = []

    def fake_run_model(**kwargs):
        calls.append(kwargs)
        return {"study": kwargs["study"], "covariates": kwargs["covariates"]}

    monkeypatch.setattr(
        "pbmc_pipeline.differential_expression._run_model", fake_run_model,
    )
    models = _fit_per_study_age_models(
        adata=object(),
        obs=pd.DataFrame(index=metadata.index),
        metadata=metadata,
        cell_type="CD14 monocyte",
        spec={
            "per_study_design": "~ study_site + age + sex + log10_total_counts",
            "alpha": 0.05,
        },
        optional_covariates=["bmi", "cmv"],
        selected_optional_covariates_by_study={"study_a": ["bmi"], "study_b": []},
        optional_covariate_selection_by_study={
            "study_a": [{"covariate": "bmi", "status": "included"}],
        },
        cpus=2,
        output_dir=tmp_path,
        test_mode=False,
        synthetic_test_data=False,
    )

    assert [call["study"] for call in calls] == ["study_a", "study_b"]
    assert models[0]["covariates"] == ["age", "sex", "log10_total_counts", "bmi"]
    assert models[0]["optional_covariates"] == ["bmi"]
    assert models[0]["optional_covariate_selection"] == [
        {"covariate": "bmi", "status": "included"},
    ]
    assert models[1]["covariates"] == ["age", "sex", "log10_total_counts"]
    assert models[1]["optional_covariates"] == []


def test_combined_de_keeps_measured_zeros_and_preserves_study_sample_pairs(two_study_counts):
    adata = two_study_counts
    assert adata.X[1, 0] == adata.X[2, 1] == 0
    mask = _availability_mask(adata.var, ["a", "b"], context="combined")
    assert adata.var_names[mask].tolist() == ["G"]
    obs = adata.obs.assign(harmonized_celltype="T")
    samples = _sample_abundance_input(obs, {"T": "parent"}, "T")
    assert set(samples.loc[samples["sample"] == "1", "study"]) == {"a", "b"}


def test_brain_abundance_accepts_harmonized_celltype_without_aifi_parent_mapping() -> None:
    obs = pd.DataFrame({
        "study": ["fullard26", "fullard26"], "sample": ["s1", "s1"],
        "study_site": ["H", "H"], "age": [70, 70], "sex": ["female", "female"],
        "n_cells": [12, 8], "harmonized_celltype": ["EN_L2_3_IT", "EN_L3_5_IT_1"],
    })
    pipeline = {
        "tissues": {"brain": {"abundance_parent": {
            "mode": "cell_type_hierarchy", "mapping": "brain_abundance_group",
        }}},
        "cell_type_analysis": {"brain_abundance_group": {
            "EN_L2_3_IT": "Brain — neurons — excitatory",
            "EN_L3_5_IT_1": "Brain — neurons — excitatory",
        }},
    }
    parent_map = _abundance_parent_map(
        pipeline, "brain", obs["harmonized_celltype"], {},
    )
    abundance = _sample_abundance_input(obs, parent_map, "EN_L2_3_IT", "harmonized_celltype")
    assert abundance["harmonized_celltype"].tolist() == ["EN_L2_3_IT"]
    assert abundance["cell_type_parent"].tolist() == ["Brain — neurons — excitatory"]
    assert abundance["n_cells_in_sample_l1_parent"].tolist() == [20]
    assert abundance["n_cells"].tolist() == [12]
    assert (abundance["n_cells"] / abundance["n_cells_in_sample_l1_parent"]).tolist() == [0.6]
    assert "aifi_l2_majority" not in abundance


def test_brain_de_cli_selects_reference_celltypist_labels(tmp_path, monkeypatch) -> None:
    import sys

    import pbmc_pipeline.differential_expression as de

    pipeline = {
        "tissues": {
            "blood": {"cell_type_column": "harmonized_celltype"},
            "brain": {"cell_type_column": "harmonized_celltype"},
        },
        "differential_expression": {},
    }
    observed = {}
    monkeypatch.setattr(de, "load_analysis_configuration", lambda _: pipeline)
    monkeypatch.setattr(de, "list_pseudobulk_cell_types", lambda _path, config: observed.update(config=config) or [])
    output = tmp_path / "cell-types.tsv"
    monkeypatch.setattr(sys, "argv", ["ageing-differential-expression", "--input", "brain.h5ad",
                                        "--config", "config.json", "--list-cell-types",
                                        "--cell-types-output", str(output), "--tissue", "brain"])
    differential_expression_main()
    assert observed["config"]["differential_expression"]["split_by"] == "harmonized_celltype"


def test_synthetic_brain_pseudobulk_uses_brain_tissue_and_subclass_labels(tmp_path) -> None:
    import anndata as ad

    from pbmc_pipeline.synthetic_de import create_synthetic_pseudobulk

    path = create_synthetic_pseudobulk(
        tmp_path / "brain.h5ad", trajectory_settings=TRAJECTORY_SETTINGS,
        optional_covariates=OPTIONAL_COVARIATES_BY_TISSUE["brain"], tissue="brain",
    )
    data = ad.read_h5ad(path)
    assert set(data.obs["tissue"].astype(str)) == {"brain"}
    assert set(data.obs["harmonized_celltype"].astype(str)) == {"Astro", "EN_L2_3_IT"}
    assert "aifi_l2_majority" not in data.obs
    assert data.obs["pmi"].notna().all()
from pbmc_pipeline.synthetic_de import (
    _default_samples_per_study,
    create_synthetic_pseudobulk,
)

ROOT = Path(__file__).resolve().parents[1]
_DE_CONFIG = read_json(ROOT / "config/pipeline.json")["differential_expression"]
TRAJECTORY_SETTINGS = AgeTrajectorySettings.from_mapping(_DE_CONFIG["age_trajectory"])
OPTIONAL_COVARIATES_BY_TISSUE = _DE_CONFIG["optional_covariates_by_tissue"]


def test_center_continuous_design_columns_preserves_categorical_columns() -> None:
    design = pd.DataFrame({
        "Intercept": [1.0, 1.0, 1.0],
        "age": [20.0, 40.0, 60.0],
        "sex[T.male]": [0.0, 1.0, 0.0],
        "log10_total_counts": [4.0, 5.0, 6.0],
    })

    centered = _center_continuous_design_columns(design)

    assert centered["age"].tolist() == [-20.0, 0.0, 20.0]
    assert centered["log10_total_counts"].tolist() == [-1.0, 0.0, 1.0]
    assert centered["Intercept"].tolist() == design["Intercept"].tolist()
    assert centered["sex[T.male]"].tolist() == design["sex[T.male]"].tolist()
    assert design["log10_total_counts"].tolist() == [4.0, 5.0, 6.0]


def test_sample_abundance_input_includes_zero_types_and_groups_by_study_and_sample() -> None:
    obs = pd.DataFrame({
        "study": ["study_a"] * 5 + ["study_b"],
        "sample": ["shared"] * 3 + ["zero_type"] * 2 + ["shared"],
        "study_site": ["site_a"] * 5 + ["site_b"],
        "subject": ["donor_a"] * 3 + ["donor_b"] * 2 + ["donor_c"],
        "age": [30] * 3 + [40] * 2 + [50],
        "sex": ["female"] * 3 + ["male"] * 2 + ["female"],
        "smoking_status": ["no"] * 3 + ["yes"] * 2 + ["no"],
        "n_cells": [2, 3, 5, 4, 6, 7],
        "harmonized_celltype": ["T1", "T2", "Other", "T2", "Other", "Other"],
    })

    abundance = _sample_abundance_input(
        obs,
        {"T1": "T parent", "T2": "T parent", "Other": "Other parent"},
        "T1",
    ).set_index(["study", "sample"])

    assert abundance["n_cells_in_sample"].to_dict() == {
        ("study_a", "shared"): 10,
        ("study_a", "zero_type"): 10,
        ("study_b", "shared"): 7,
    }
    assert abundance["n_cells_in_sample_l1_parent"].to_dict() == {
        ("study_a", "shared"): 5,
        ("study_a", "zero_type"): 4,
        ("study_b", "shared"): 0,
    }
    assert abundance["n_cells"].to_dict() == {
        ("study_a", "shared"): 2,
        ("study_a", "zero_type"): 0,
        ("study_b", "shared"): 0,
    }
    assert abundance["smoking_status"].to_dict() == {
        ("study_a", "shared"): "no",
        ("study_a", "zero_type"): "yes",
        ("study_b", "shared"): "no",
    }
    assert abundance["harmonized_celltype"].unique().tolist() == ["T1"]
    assert abundance["cell_type_parent"].unique().tolist() == ["T parent"]
    assert abundance.loc[("study_a", "zero_type"), "study_site"] == "site_a"
    assert abundance.loc[("study_a", "zero_type"), "subject"] == "donor_b"


def test_developmental_covariate_results_do_not_overwrite_merged_results(tmp_path: Path) -> None:
    cell_type_dir = tmp_path / "cd14-monocyte"

    merged_sex = _model_result_path(
        cell_type_dir, model_name="merged", covariate="sex"
    )
    developmental_sex = _model_result_path(
        cell_type_dir, model_name="developmental", covariate="sex"
    )
    developmental_age = _model_result_path(
        cell_type_dir, model_name="developmental", covariate="age"
    )

    assert merged_sex == cell_type_dir / "combined" / "sex.csv"
    assert developmental_sex == cell_type_dir / "developmental" / "sex.csv"
    assert developmental_age == cell_type_dir / "developmental.csv"
    assert merged_sex != developmental_sex


def test_age_trajectory_requires_seven_supported_bins_and_excludes_age_90_plus() -> None:
    ages = (
        [24] * 10 + [34] * 10 + [44] * 10 + [54] * 10 + [64] * 10
        + [74] * 10 + [84] * 10 + [94] * 9
    )
    metadata = pd.DataFrame({
        "age": ages,
        "study": ["study_a"] * len(ages),
    })

    retained, support = prepare_age_trajectory_metadata(metadata, TRAJECTORY_SETTINGS)

    assert retained is not None
    assert retained["age_bin"].cat.categories.tolist() == [
        "20-30", "30-40", "40-50", "50-60", "60-70",
        "70-80", "80-90",
    ]
    assert support["dropped_bins"] == []
    assert support["samples_in_dropped_bins"] == 0
    assert support["samples_excluded_by_age_cutoff"] == 9
    assert support["manually_excluded_age_bins"] == ["90-100"]
    assert support["samples_in_manually_excluded_bins"] == 9
    assert support["age_bin_counts_before_filtering"]["90-100"] == 9
    assert support["n_samples_after_age_cutoff"] == 70
    assert support["n_samples_retained"] == 70


def test_age_trajectory_requires_reference_bin_and_minimum_bin_count() -> None:
    metadata = pd.DataFrame({"age": [34] * 10 + [44] * 10, "study": ["s"] * 20})

    retained, support = prepare_age_trajectory_metadata(metadata, TRAJECTORY_SETTINGS)

    assert retained is None
    assert support["status"] == "skipped"
    assert "reference age bin '20-30'" in support["reason"]


def test_age_trajectory_empty_valid_age_set_reports_zero_retained_samples() -> None:
    metadata = pd.DataFrame({"age": [np.nan, np.nan], "study": ["s", "s"]})

    retained, support = prepare_age_trajectory_metadata(metadata, TRAJECTORY_SETTINGS)

    assert retained is None
    assert support["status"] == "skipped"
    assert support["n_samples_retained"] == 0


def test_test_mode_bypasses_cell_count_cutoff_but_keeps_adult_filter() -> None:
    obs = pd.DataFrame(
        {
            "study": ["study_a", "study_a", "study_a"],
            "study_site": ["site_1", "site_1", "site_1"],
            "sample": ["adult_low_cells", "adult_enough_cells", "under_20"],
            "subject": ["donor_low", "donor_enough", "donor_young"],
            "age": [35, 50, 19],
            "sex": ["female", "male", "female"],
            "n_cells": [2, 12, 2],
            "total_counts": [200, 300, 150],
            "ethnicity": ["group_a", "group_b", "group_c"],
            "technology": ["10X3'v3", "10X5'v2", "10X3'v2"],
            "batch_single_cell": ["run_1", "run_2", "run_3"],
        },
        index=["pb_1", "pb_2", "pb_3"],
    )
    inclusion = {
        "minimum_age_years_inclusive": 20,
        "minimum_cells_per_pseudobulk_inclusive": 10,
    }

    standard, standard_counts, standard_excluded = _prepare_metadata(obs, inclusion)
    test, test_counts, excluded = _prepare_metadata(obs, inclusion, test_mode=True)

    assert standard["sample"].tolist() == ["adult_enough_cells"]
    assert standard["subject"].tolist() == ["donor_enough"]
    assert standard["log10_total_counts"].tolist() == [np.log10(300)]
    assert standard[["ethnicity", "technology", "batch_single_cell"]].iloc[0].tolist() == [
        "group_b", "10X5'v2", "run_2",
    ]
    assert standard_counts["n_cells_filter_bypassed"] == 0
    assert standard_excluded[-1]["reasons"] == ["age_below_minimum", "n_cells_below_minimum"]
    assert test["sample"].tolist() == ["adult_low_cells", "adult_enough_cells"]
    assert test_counts["n_cells_below_minimum"] == 2
    assert test_counts["n_cells_filter_bypassed"] == 1
    assert test_counts["eligible_before_duplicate_check"] == 2
    assert [item["pseudobulk_id"] for item in excluded] == ["pb_3"]
    assert excluded[0]["reasons"] == ["age_below_minimum"]


def test_configured_subject_prefix_exclusion_removes_all_aida_lonza_site_samples() -> None:
    obs = pd.DataFrame(
        {
            "study": ["aida25", "aida25", "aida25", "cima"],
            "study_site": ["aida_JP", "aida_SG", "aida_JP", "cima"],
            "sample": ["aida_JP_LONZA1", "aida_SG_LONZA1", "aida_JP_DONOR1", "cima_LONZA1"],
            "subject": ["LONZA1", "LONZA1", "DONOR1", "LONZA1"],
            "age": [30, 30, 45, 40],
            "sex": ["male"] * 4,
            "n_cells": [20] * 4,
            "total_counts": [1000] * 4,
        },
        index=["lonza_jp", "lonza_sg", "aida_donor", "cima_donor"],
    )
    inclusion = {
        "minimum_age_years_inclusive": 20,
        "minimum_cells_per_pseudobulk_inclusive": 10,
        "exclude_subject_prefixes_by_study": {"aida25": ["LONZA"]},
    }

    retained, exclusion_counts, excluded = _prepare_metadata(obs, inclusion)

    assert retained["sample"].tolist() == ["aida_JP_DONOR1", "cima_LONZA1"]
    assert exclusion_counts["configured_sample_exclusion"] == 2
    assert [item["pseudobulk_id"] for item in excluded] == ["lonza_jp", "lonza_sg"]
    assert all(item["reasons"] == ["configured_sample_exclusion"] for item in excluded)


def test_positive_diagnosis_is_excluded_but_not_assessed_and_catching_are_retained() -> None:
    obs = pd.DataFrame({
        "study": ["fullard26"] * 3 + ["catching26"],
        "study_site": ["H"] * 3 + ["bank"],
        "sample": ["positive", "negative", "not_assessed", "catching"],
        "age": [70] * 4, "sex": ["female"] * 4, "n_cells": [20] * 4,
        "total_counts": [1000] * 4,
        "alzheimer_disease_status": ["Yes", "No", "Not assessed", pd.NA],
    }, index=["p1", "p2", "p3", "p4"])
    inclusion = {
        "minimum_age_years_inclusive": 20,
        "minimum_cells_per_pseudobulk_inclusive": 10,
        "exclude_positive_diagnosis_fields_by_study": {
            "fullard26": ["alzheimer_disease_status"],
        },
    }
    retained, counts, excluded = _prepare_metadata(obs, inclusion)
    assert retained.index.tolist() == ["p2", "p3", "p4"]
    assert counts["positive_diagnosis"] == 1
    assert excluded[0]["reasons"] == ["positive_diagnosis"]


def test_developmental_metadata_uses_a_half_open_age_range() -> None:
    obs = pd.DataFrame(
        {
            "study": ["study_a"] * 4,
            "study_site": ["site_1"] * 4,
            "sample": ["infant", "young", "near_cutoff", "adult"],
            "age": [0, 12, 19.9, 20],
            "sex": ["female", "male", "female", "male"],
            "n_cells": [12] * 4,
            "total_counts": [200] * 4,
        },
        index=["pb_0", "pb_12", "pb_19_9", "pb_20"],
    )
    metadata, support, exclusions, _ = _prepare_developmental_metadata(
        obs,
        {
            "minimum_age_years_inclusive": 20,
            "minimum_cells_per_pseudobulk_inclusive": 10,
        },
        {"minimum_age_years_inclusive": 0, "maximum_age_years_exclusive": 20},
        test_mode=False,
    )

    assert metadata["age"].tolist() == [0, 12, 19.9]
    assert support == {
        "minimum_age_years_inclusive": 0,
        "maximum_age_years_exclusive": 20,
        "n_samples_before_maximum_age_filter": 4,
        "n_samples_excluded_at_or_above_maximum_age": 1,
        "n_samples_retained": 3,
    }
    assert exclusions["age_below_minimum"] == 0


def test_synthetic_fixture_is_small_reproducible_and_estimable(tmp_path) -> None:
    first_path = create_synthetic_pseudobulk(
        tmp_path / "first.h5ad", trajectory_settings=TRAJECTORY_SETTINGS,
        optional_covariates=OPTIONAL_COVARIATES_BY_TISSUE["blood"], tissue="blood",
    )
    second_path = create_synthetic_pseudobulk(
        tmp_path / "second.h5ad", trajectory_settings=TRAJECTORY_SETTINGS,
        optional_covariates=OPTIONAL_COVARIATES_BY_TISSUE["blood"], tissue="blood",
    )
    first = ad.read_h5ad(first_path)
    second = ad.read_h5ad(second_path)

    assert first.shape == (216, 98)
    assert first.obs["study"].nunique() == 3
    assert first.obs["study_site"].nunique() == 4
    assert first.obs["sample"].nunique() == 36
    assert first.obs["harmonized_celltype"].nunique() == 2
    assert first.obs.groupby("study", observed=True)["technology"].first().to_dict() == {
        "synthetic_study_a": "10X3'v2",
        "synthetic_study_b": "10X5'v2",
        "synthetic_study_c": "10X3'v3",
    }
    assert first.obs.groupby("study", observed=True)["include_intronic"].first().to_dict() == {
        "synthetic_study_a": "yes",
        "synthetic_study_b": "no",
        "synthetic_study_c": "not_provided",
    }
    assert first.obs["n_cells"].min() == 15
    assert (first.obs["age"] >= 0).all()
    assert (first.obs["age"] < 90).all()
    assert first.obs.groupby("harmonized_celltype", observed=True)["age"].apply(
        lambda ages: (ages < 20).sum()
    ).eq(24).all()
    assert first.obs.groupby(["study", "harmonized_celltype"], observed=True).size().eq(36).all()
    assert (first.obs["total_counts"] > 0).all()
    assert (
        first.obs.groupby(["study", "harmonized_celltype"], observed=True)["total_counts"]
        .sum().ge(1_000_000).all()
    )
    age_bin_counts = (
        first.obs.assign(age_bin=(first.obs["age"] // 10 * 10).astype(int))
        .groupby(["harmonized_celltype", "age_bin"], observed=True)
        .size()
    )
    assert age_bin_counts.eq(12).all()
    synthetic_metadata = first.uns["synthetic_test_data"]
    stored_trajectory_settings = synthetic_metadata["age_trajectory_settings"].copy()
    stored_trajectory_settings = {
        key: value.tolist() if isinstance(value, np.ndarray) else value
        for key, value in stored_trajectory_settings.items()
    }
    assert stored_trajectory_settings == TRAJECTORY_SETTINGS.to_mapping()
    assert synthetic_metadata["count_scale_factor"] == 5
    assert len(synthetic_metadata["expected_age_trajectory_profiles"]) == 5
    assert synthetic_metadata["marker_purposes"]["per_study_age_outside_intersection"] == {
        "synthetic_study_a": ["SYNTH_STUDY_A_ONLY"],
        "synthetic_study_b": ["SYNTH_STUDY_B_ONLY"],
    }
    assert _default_samples_per_study(
        replace(TRAJECTORY_SETTINGS, minimum_samples_per_bin=13), study_count=3
    ) == 45
    assert first.obs.groupby("study", observed=True)["bmi"].apply(
        lambda values: values.notna().any()
    ).to_dict() == {
        "synthetic_study_a": True,
        "synthetic_study_b": False,
        "synthetic_study_c": True,
    }
    assert first.obs.groupby("study", observed=True)["study_site"].nunique().to_dict() == {
        "synthetic_study_a": 2,
        "synthetic_study_b": 1,
        "synthetic_study_c": 1,
    }
    first_study_site_sex_counts = (
        first.obs.loc[first.obs["study"] == "synthetic_study_a"]
        .groupby(["harmonized_celltype", "study_site", "sex"], observed=True)
        .size()
    )
    expected_samples_per_site_sex = first.obs.loc[
        first.obs["study"] == "synthetic_study_a", "sample"
    ].nunique() // 4
    assert first_study_site_sex_counts.eq(expected_samples_per_site_sex).all()
    assert first.obs.groupby("study", observed=True)["cmv"].apply(
        lambda values: values.notna().any()
    ).to_dict() == {
        "synthetic_study_a": True,
        "synthetic_study_b": False,
        "synthetic_study_c": False,
    }
    assert (first.X != second.X).nnz == 0
    assert first.uns["synthetic_test_data"]["not_biological_evidence"] is True


def test_per_study_design_excludes_optional_covariates_below_coverage_cutoff() -> None:
    metadata = pd.DataFrame({
        "study": ["study_a"] * 5,
        "sample": [f"sample_{index}" for index in range(5)],
        "subject": [f"subject_{index}" for index in range(5)],
        "study_site": ["site_a"] * 5,
        "age": [30, 40, 50, 60, 70],
        "sex": ["female", "male", "female", "male", "female"],
        "log10_total_counts": np.log10([100, 120, 140, 160, 180]),
        "bmi": [22.0, 24.0, np.nan, 28.0, 30.0],
        "cmv": ["no", "yes", pd.NA, "yes", "no"],
        "smoking_status": ["no", "yes", "no", "yes", "no"],
        "pmi": [3.0, np.nan, 7.0, np.nan, np.nan],
    })

    selected, decisions = _select_study_optional_covariates(
        metadata,
        {
            "minimum_age_years_inclusive": 20,
            "exclude_subject_prefixes_by_study": {},
            "exclude_positive_diagnosis_fields_by_study": {},
        },
        ["bmi", "cmv", "smoking_status", "pmi"],
        minimum_coverage=0.95,
    )
    covariates = _maximal_per_study_covariates(metadata, selected["study_a"])

    assert covariates == ["age", "sex", "log10_total_counts", "smoking_status"]
    assert [
        (decision["covariate"], decision["reason"])
        for decision in decisions["study_a"]
    ] == [
        ("bmi", "below_minimum_coverage"),
        ("cmv", "below_minimum_coverage"),
        ("smoking_status", "included"),
        ("pmi", "below_minimum_coverage"),
    ]
    assert _design_with_covariates(
        "~ study_site + age + sex + log10_total_counts", covariates
    ) == (
        "~ study_site + age + sex + log10_total_counts + smoking_status"
    )


def test_combined_covariate_fit_is_allowed_with_a_single_study(monkeypatch, tmp_path) -> None:
    import pbmc_pipeline.differential_expression as de

    index = [f"sample_{number}" for number in range(8)]
    obs = pd.DataFrame(
        {
            "study": ["aifi"] * 8,
            "study_site": ["aifi"] * 8,
            "sample": index,
            "age": [24, 31, 38, 45, 52, 60, 68, 76],
            "sex": ["female", "male"] * 4,
            "cmv": ["no", "yes", "no", pd.NA, "no", "yes", "no", "yes"],
            "n_cells": [20] * 8,
            "total_counts": [200 + 10 * number for number in range(8)],
            "log10_total_counts": np.log10([200 + 10 * number for number in range(8)]),
        },
        index=index,
    )
    var = pd.DataFrame({"available_in_aifi": [True, True]}, index=["G1", "G2"])
    counts = np.array([[100 + 5 * number, 100 + 5 * number] for number in range(8)])
    adata = ad.AnnData(X=counts, obs=obs, var=var)
    captured = {}

    def fake_fit(counts, genes, metadata, **kwargs):
        captured["design"] = kwargs["design"]
        captured["metadata_index"] = metadata.index.tolist()
        return {
            "cmv": pd.DataFrame({
                "gene": ["G1", "G2"],
                "padj": [0.01, 0.9],
                "log2FoldChange": [1.2, 0.1],
                "contrast": ["yes vs no"] * 2,
            })
        }

    monkeypatch.setattr(de, "_fit_covariate_model", fake_fit)
    result = _run_model(
        adata=adata,
        obs=obs,
        metadata=obs.copy(),
        cell_type="CD14 monocyte",
        model_name="combined",
        study=None,
        design="~ study_site + age + sex + log10_total_counts + cmv",
        covariates=["cmv"],
        alpha=0.05,
        cpus=1,
        output_dir=tmp_path,
        test_mode=False,
        synthetic_test_data=True,
    )

    assert result["status"] == "complete"
    assert result["studies"] == ["aifi"]
    assert result["study_sample_counts"] == {"aifi": 7}
    assert result["design"] == "~ age + sex + log10_total_counts + cmv"
    assert captured["design"] == "~ age + sex + log10_total_counts + cmv"
    assert result["study_sites"] == ["aifi"]
    assert result["study_site_sample_counts"] == {"aifi": 7}
    assert captured["metadata_index"] == [index[position] for position in (0, 1, 2, 4, 5, 6, 7)]
    assert result["n_samples_before_complete_case_filter"] == 8
    assert result["n_samples_excluded_missing_design_covariates"] == 1
    assert result["missing_values_by_design_covariate"] == {
        "study_site": 0, "age": 0, "sex": 0, "log10_total_counts": 0, "cmv": 1,
    }


def test_age_model_diagnostics_record_the_shared_gene_universe_and_raw_counts(tmp_path) -> None:
    obs = pd.DataFrame(
        {
            "study": ["one", "two"],
            "study_site": ["site_one", "site_two"],
            "sample": ["one_sample", "two_sample"],
            "age": [30.0, 60.0],
            "sex": ["female", "male"],
            "n_cells": [20, 25],
            "total_counts": [10, 31],
            "log10_total_counts": np.log10([10, 31]),
            "ethnicity": ["group_a", "group_b"],
            "technology": ["10X3'v3", "10X5'v2"],
            "batch_single_cell": ["run_1", "run_2"],
        },
        index=["one::one_sample::T", "two::two_sample::T"],
    )
    adata = ad.AnnData(
        X=np.array([[2, 3, 5], [7, 11, 13]], dtype=np.int64),
        obs=obs,
        var=pd.DataFrame(
            {"available_in_one": [True, True, False], "available_in_two": [True, False, True]},
            index=["shared", "one_only", "two_only"],
        ),
    )

    output = _write_age_model_diagnostics(
        adata=adata,
        obs=obs,
        metadata=obs.copy(),
        cell_type="T",
        output_dir=tmp_path,
    )

    assert output == tmp_path / "t" / "age_model_diagnostics.csv"
    diagnostics = pd.read_csv(output)
    assert diagnostics["genes_in_age_intersection"].tolist() == [1, 1]
    assert diagnostics["counts_in_age_gene_intersection"].tolist() == [2, 7]
    assert diagnostics["total_counts"].tolist() == [10, 31]
    assert diagnostics["ethnicity"].tolist() == ["group_a", "group_b"]
    assert diagnostics["technology"].tolist() == ["10X3'v3", "10X5'v2"]
    assert diagnostics["batch_single_cell"].tolist() == ["run_1", "run_2"]


def test_synthetic_fixture_requires_production_cell_cutoff(tmp_path) -> None:
    import pytest

    with pytest.raises(ValueError, match="configured DE cell cutoff"):
        create_synthetic_pseudobulk(
            tmp_path / "too_small.h5ad",
            trajectory_settings=TRAJECTORY_SETTINGS,
            optional_covariates=OPTIONAL_COVARIATES_BY_TISSUE["blood"],
            cells_per_pseudobulk=9, tissue="blood",
        )


def test_parallel_cell_type_results_rebuild_the_standard_de_manifest(tmp_path) -> None:
    input_path = create_synthetic_pseudobulk(
        tmp_path / "pseudobulk.h5ad", trajectory_settings=TRAJECTORY_SETTINGS,
        optional_covariates=OPTIONAL_COVARIATES_BY_TISSUE["blood"], tissue="blood",
    )
    pipeline = read_json(ROOT / "config" / "pipeline.json")
    cell_types = list_pseudobulk_cell_types(input_path, pipeline)
    assert len(cell_types) == 2
    assert [slug for slug, _ in cell_types] == ["cd14-monocyte", "naive-cd4-t-cell"]

    task_results = []
    for slug, cell_type in cell_types:
        result_dir = tmp_path / "task_results" / slug
        result_dir.mkdir(parents=True)
        (result_dir / "age.csv").write_text("gene\n", encoding="utf-8")
        (result_dir / "cell_type_result.json").write_text(json.dumps({
            "cell_type": cell_type,
            "slug": slug,
            "tissue": "blood",
            "n_pseudobulks": 24,
            "metadata_exclusions": {},
            "excluded_samples": [],
            "models": [{
                "model": "per_study",
                "study": "study_a",
                "status": "complete",
                "results_by_covariate": {"age": "age.csv"},
            }],
        }))
        task_results.append(result_dir)

    report = combine_cell_type_differential_expression(
        input_path,
        tmp_path / "analysis" / "combined" / "differential_expression",
        pipeline,
        task_results,
        synthetic_test_data=True,
        per_type_output_dir=tmp_path / "analysis" / "per_type",
    )

    assert report["status"] == "complete"
    assert list(report["results_by_cell_type"]) == [slug for slug, _ in cell_types]
    result_dir = (
        tmp_path / "analysis" / "per_type" / f"blood-{cell_types[0][0]}" / "differential_expression"
    )
    assert (result_dir / "cell_type_result.json").is_file()
    index_record = report["results_by_cell_type"][cell_types[0][0]]
    assert index_record["directory"] == f"../../per_type/blood-{cell_types[0][0]}/differential_expression"
    manifest_parent = tmp_path / "analysis" / "combined" / "differential_expression"
    assert (manifest_parent / index_record["directory"]).resolve() == (
        tmp_path / "analysis" / "per_type" / f"blood-{cell_types[0][0]}" / "differential_expression"
    ).resolve()
    site_index = json.loads(
        (
            tmp_path / "analysis" / "per_type" / "manifests" / "blood.json"
        ).read_text(encoding="utf-8")
    )
    assert site_index["cell_types"][0]["directory"] == (
        f"blood-{cell_types[0][0]}/differential_expression"
    )
