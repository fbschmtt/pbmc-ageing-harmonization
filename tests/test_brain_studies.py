import pandas as pd
import pytest

from pbmc_pipeline.studies import catching26, fullard26, mathys23, rohani26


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
    assert "AD_status" not in result.columns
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
    assert result.loc["cell1", "technology"] == "10X Multiome"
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


def test_mathys_maps_ad_pathology_to_shared_diagnosis_fields(tmp_path):
    source = pd.DataFrame({
        "Cell_Type": ["Micro", "Astro"],
        "Individual": ["d1", "d2"],
        "msex": ["0", "1"],
        "race": ["1", "2"],
        "Batch": ["b1", "b1"],
        "age_death": ["(70,75]", "90+"],
        "pmi": ["5", "6"],
        "Pathologic_diagnosis_of_AD": ["yes", "no"],
    })
    result = mathys23.prepare_cells(source, tmp_path)
    assert result["alzheimer_disease_status"].tolist() == ["Yes", "No"]
    assert result["diagnosis_summary"].tolist() == [
        "Alzheimer's disease pathology: positive",
        "Alzheimer's disease pathology: negative",
    ]
    assert "Pathologic_diagnosis_of_AD" not in result.columns
    assert result["ethnicity"].tolist() == ["white", "black or african-american"]
    assert result.loc[0, ["technology", "aligner", "genome", "frozen", "include_intronic"]].tolist() == [
        "10X3'v3", "Cell Ranger 3.0.2", "GRCh38", "yes", "yes",
    ]


def test_rohani_converts_post_conceptional_weeks_to_negative_years(tmp_path):
    source = pd.DataFrame({
        "celltype_v2": ["OPC", "OPC", "OPC"],
        "library": ["a", "b", "c"],
        "Age": [0.0, 38.0, 5.0],
        "Age_Unit": ["PCW", "PCW", "Years"],
        "batch": ["run1", "run1", "run2"],
    }, index=["cell1", "cell2", "cell3"])
    workbook = tmp_path / "input_data" / "rohani26" / "media-6.xlsx"
    workbook.parent.mkdir(parents=True)
    donors = pd.DataFrame({
        "SubjectID": ["donor-a", "donor-b", "donor-c"],
        "Age": [0.0, 38.0, 5.0],
        "AgeUnits": ["PCW", "PCW", "Years"],
        "AgeDays": [0, 266, 1826],
        "Period": [1, 8, 10],
        "Epoch": [0, 2, 3],
        "AncestryReported": ["Caucasian"] * 3,
        "PMI_hours": [5.0, 6.0, 7.0],
        "pH": [6.4, 6.5, 6.6],
        "RIN": [7.0, 7.1, 7.2],
        "SexReported": ["XX", "XY", "XX"],
        "SexForAnalysis": ["XX", "XY", "XX"],
        "XIST_depth_RNA": [1.0, 2.0, 3.0],
        "AncestryPCA": ["Caucasian", "African American", "Hispanic"],
        "has_snRNA": ["Yes"] * 3,
        "Usable_sn_eQTL": ["Yes"] * 3,
        "paired_snRNA_libraries": ["a_GEX", "b_GEX", "c_GEX"],
    })
    libraries = pd.DataFrame({
        "LibraryID": ["a_GEX", "b_GEX", "c_GEX"],
        "LibraryModality": ["GEX"] * 3,
        "SubjectID": ["donor-a", "donor-b", "donor-c"],
        "BioSampleID": ["a", "b", "c"],
    })
    with pd.ExcelWriter(workbook) as writer:
        donors.to_excel(writer, sheet_name="Table S1", index=False, startrow=1)
        libraries.to_excel(writer, sheet_name="Table S2", index=False, startrow=1)

    enriched = rohani26.enrich_source_obs(source, tmp_path)
    result = rohani26.prepare_cells(enriched, tmp_path)
    assert result["age"].iloc[0] == pytest.approx(-38 / (365.2425 / 7))
    assert result["age"].iloc[1] == pytest.approx(0.0)
    assert result["age"].iloc[2] == 5.0
    assert result["sample"].tolist() == ["a", "b", "c"]
    assert result["subject"].tolist() == ["donor-a", "donor-b", "donor-c"]
    assert result["sex"].tolist() == ["female", "male", "female"]
    assert result["pmi"].tolist() == [5.0, 6.0, 7.0]
    assert result["technology"].tolist() == ["10X Multiome"] * 3
    assert result["genetic_ancestry"].tolist() == ["Caucasian", "African American", "Hispanic"]
    assert result["ethnicity"].tolist() == ["caucasian", "caucasian", "caucasian"]
    assert result["ethnicity_fine"].tolist() == ["caucasian", "caucasian", "caucasian"]
