import pandas as pd

from pbmc_pipeline.studies import catching26, fullard26


def test_fullard_maps_open_ended_age_to_85_without_capping_exact_age(tmp_path):
    fields = ["AD_status", "DLBD_status", "FTD_status", "Tauopathy_status", "Vascular_status",
              "ASCVD_status", "Schizophrenia", "Bipolar_Disorder", "Parkinson_disease",
              "Tardive_dyskinesia"]
    data = {field: ["No", "Yes", "No"] for field in fields}
    data.update({"subclass": ["Micro", "Astro", "Micro"], "donor_id": ["a", "b", "c"],
                 "subtype": ["Micro", "Astro_WIF1", "Micro"],
                 "disease": ["normal"] * 3, "sex": ["male", "female", "male"],
                 "genetic_ancestry": ["African", "European", "African"],
                 "self_reported_ethnicity": ["unknown"] * 3,
                 "assay": ["10x 3' v3"] * 3, "Source": ["H", "R", "M"],
                 "development_stage": ["6-month-old stage", "80 year-old and over stage", "unknown"]})
    source = pd.DataFrame(data, index=["cell1", "cell2", "cell3"])
    result = fullard26.prepare_cells(source, tmp_path)
    assert result.index.equals(source.index)
    assert result["age"].iloc[0] == 0.5
    assert result["age"].iloc[1] == 85
    assert pd.isna(result["age"].iloc[2])
    assert result["alzheimer_disease_status"].tolist() == ["No", "Yes", "No"]
    assert result["study_celltype"].tolist() == ["Micro", "Astro_WIF1", "Micro"]
    assert result["diagnosis_summary"].tolist() == ["normal"] * 3
    assert result["genetic_ancestry"].tolist() == ["African", "European", "African"]
    assert result["pmi"].isna().all()
    assert not any(column.startswith("fullard_") for column in result.columns)
    assert result["study_site"].tolist() == [
        "fullard26_HBCC", "fullard26_RADC", "fullard26_MSSM",
    ]
    assert result["disease_status"].tolist() == ["not_provided"] * 3


def test_catching_uses_embedded_source_fields(tmp_path):
    source = pd.DataFrame({"cell_type": ["MG"], "SampleID": ["HBCC-1"], "Age": [68.6],
                           "Sex": ["Male"], "Ancestry": ["African"], "Brain_bank": ["HBCC"],
                           "Race": ["Black or African-American"], "Ethnicity": ["Not Hispanic or Latino"],
                           "batch": [9], "PMI": [25.0], "cohort": ["HBCC"],
                           "doublet_score": [0.1], "pct_counts_rb": [1.2], "leiden_2": [7]},
                          index=["cell1"])
    result = catching26.prepare_cells(source, tmp_path)
    assert result.loc["cell1", "sample"] == "HBCC-1"
    assert result.loc["cell1", "age"] == 68.6
    assert result.loc["cell1", "batch_single_cell"] == "catching26_9"
    assert result.loc["cell1", "study_site"] == "catching26_HBCC_HBCC"
    assert result.loc["cell1", "study_celltype"] == "MG"
    assert result.loc["cell1", "pmi"] == 25.0
    assert "cohort" not in result
    assert result.loc["cell1", "genetic_ancestry"] == "African"
    assert not {"catching_doublet_score", "catching_pct_counts_rb", "catching_leiden_2"} & set(result)


def test_fullard_mixed_year_and_month_stages(tmp_path):
    fields = ["AD_status", "DLBD_status", "FTD_status", "Tauopathy_status", "Vascular_status",
              "ASCVD_status", "Schizophrenia", "Bipolar_Disorder", "Parkinson_disease",
              "Tardive_dyskinesia"]
    data = {field: ["No"] * 3 for field in fields}
    data.update({"subclass": ["Micro", "Astro", "Micro"], "donor_id": ["a", "b", "c"],
                 "subtype": ["Micro", "Astro_WIF1", "Micro"],
                 "disease": ["normal"] * 3, "sex": ["male", "female", "male"],
                 "genetic_ancestry": ["African", "European", "African"],
                 "self_reported_ethnicity": ["unknown"] * 3,
                 "assay": ["10x 3' v3"] * 3, "Source": ["H", "R", "H"],
                 "development_stage": ["48-year-old stage", "6-month-old stage", "89-year-old stage"]})
    result = fullard26.prepare_cells(pd.DataFrame(data), tmp_path)
    assert result["age"].tolist() == [48.0, 0.5, 89.0]
