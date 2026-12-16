"""Metadata mappings for the Fullard dorsolateral prefrontal cortex dataset."""
from __future__ import annotations

import pandas as pd

from .common import canonical

_DIAGNOSIS_STATUS_FIELDS = {
    "alzheimer_disease_status": "AD_status",
    "lewy_body_dementia_status": "DLBD_status",
    "frontotemporal_dementia_status": "FTD_status",
    "tauopathy_status": "Tauopathy_status",
    "vascular_disease_status": "Vascular_status",
    "atherosclerotic_cardiovascular_disease_status": "ASCVD_status",
    "schizophrenia_status": "Schizophrenia",
    "bipolar_disorder_status": "Bipolar_Disorder",
    "parkinson_disease_status": "Parkinson_disease",
    "tardive_dyskinesia_status": "Tardive_dyskinesia",
}

_OPEN_ENDED_AGE_STAGE = "80 year-old and over stage"
_OPEN_ENDED_AGE_PROXY = 85.0


def prepare_cells(source, root):
    del root
    prepared = canonical(source, "fullard26", {
        "study_celltype": {"source": "subtype"},
        "sample": {"source": "donor_id"},
        "subject": {"source": "donor_id"},
        "sex": {"source": "sex", "lower": True},
        "bmi": {"constant": None},
        "cmv": {"constant": "not_provided"},
        "ethnicity": {"source": "self_reported_ethnicity", "lower": True},
        "ethnicity_fine": {"source": "self_reported_ethnicity", "lower": True},
        "technology": {"source": "assay", "map": {"10x 3' v3": "10X3'v3"},
                       "default": "not_provided"},
        "aligner": {"constant": "STARsolo"},
        # inferred: PsychAD processing methods report the hg38 reference.
        "genome": {"constant": "GRCh38"},
        "demultiplexing": {"constant": "genetic"},
        "frozen": {"constant": "not_provided"},
        "include_intronic": {"constant": "yes"},
        "smoking_status": {"constant": "not_provided"},
        "disease_status": {"constant": "not_provided"},
        "study_site": {
            "source": "Source",
            "map": {"H": "HBCC", "R": "RADC", "M": "MSSM"},
            "prefix": "fullard26_",
        },
        "country": {"constant": "not_provided"},
        "batch_single_cell": {"constant": "not_provided"},
    })
    stages = source["development_stage"].astype("string")
    prepared["diagnosis_summary"] = source["disease"].astype("string").fillna("not_provided")
    years = pd.to_numeric(stages.str.extract(r"^(\d+)-year-old stage$", expand=False), errors="coerce")
    months = pd.to_numeric(stages.str.extract(r"^(\d+)-month-old stage$", expand=False), errors="coerce")
    prepared["age"] = years.astype("Float64").fillna(months.astype("Float64") / 12).astype(float)
    # inferred: 85 is a numeric proxy for the source's open-ended 80+ age stage.
    prepared.loc[stages.eq(_OPEN_ENDED_AGE_STAGE), "age"] = _OPEN_ENDED_AGE_PROXY
    prepared["genetic_ancestry"] = source["genetic_ancestry"].astype("string").fillna("not_provided")
    # Keep the source's structured evaluation fields under shared, descriptive names.
    for target, source_name in _DIAGNOSIS_STATUS_FIELDS.items():
        prepared[target] = source[source_name].astype("string").fillna("not_provided")
    return prepared
