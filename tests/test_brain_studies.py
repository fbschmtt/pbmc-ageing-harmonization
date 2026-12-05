import pandas as pd

from pbmc_pipeline.studies import catching26, fullard26


def test_fullard_retains_disease_and_does_not_invent_age(tmp_path):
    fields = ["AD_status", "DLBD_status", "FTD_status", "Tauopathy_status", "Vascular_status",
              "ASCVD_status", "Schizophrenia", "Bipolar_Disorder", "Parkinson_disease",
              "Tardive_dyskinesia"]
    data = {field: ["No", "Yes"] for field in fields}
    data.update({"subclass": ["Micro", "Astro"], "donor_id": ["a", "b"],
                 "sex": ["male", "female"], "genetic_ancestry": ["African", "European"],
                 "self_reported_ethnicity": ["unknown", "unknown"],
                 "assay": ["10x 3' v3"] * 2, "Source": ["H", "R"],
                 "development_stage": ["6-month-old stage", "80 year-old and over stage"]})
    source = pd.DataFrame(data, index=["cell1", "cell2"])
    result = fullard26.prepare_cells(source, tmp_path)
    assert result.index.equals(source.index)
    assert result["age"].iloc[0] == 0.5
    assert pd.isna(result["age"].iloc[1])
    assert result["fullard_AD_status"].tolist() == ["No", "Yes"]
    assert result["study_site"].tolist() == ["fullard26_H", "fullard26_R"]
    assert result["disease_status"].tolist() == ["not_provided"] * 2


def test_catching_uses_embedded_source_fields(tmp_path):
    source = pd.DataFrame({"cell_type": ["MG"], "SampleID": ["HBCC-1"], "Age": [68.6],
                           "Sex": ["Male"], "Ancestry": ["African"], "Brain_bank": ["HBCC"],
                           "Race": ["Black or African-American"], "Ethnicity": ["Not Hispanic or Latino"],
                           "batch": [9]}, index=["cell1"])
    result = catching26.prepare_cells(source, tmp_path)
    assert result.loc["cell1", "sample"] == "HBCC-1"
    assert result.loc["cell1", "age"] == 68.6
    assert result.loc["cell1", "batch_single_cell"] == "catching26_9"
    assert result.loc["cell1", "study_site"] == "catching26_HBCC"


def test_fullard_mixed_year_and_month_stages(tmp_path):
    fields = ["AD_status", "DLBD_status", "FTD_status", "Tauopathy_status", "Vascular_status",
              "ASCVD_status", "Schizophrenia", "Bipolar_Disorder", "Parkinson_disease",
              "Tardive_dyskinesia"]
    data = {field: ["No", "No"] for field in fields}
    data.update({"subclass": ["Micro", "Astro"], "donor_id": ["a", "b"],
                 "sex": ["male", "female"], "genetic_ancestry": ["African", "European"],
                 "self_reported_ethnicity": ["unknown", "unknown"],
                 "assay": ["10x 3' v3"] * 2, "Source": ["H", "R"],
                 "development_stage": ["48-year-old stage", "6-month-old stage"]})
    result = fullard26.prepare_cells(pd.DataFrame(data), tmp_path)
    assert result["age"].tolist() == [48.0, 0.5]
