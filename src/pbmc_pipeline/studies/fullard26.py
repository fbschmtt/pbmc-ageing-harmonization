"""Metadata mappings for the Fullard dorsolateral prefrontal cortex dataset."""
from __future__ import annotations

import pandas as pd

from .common import canonical


def prepare_cells(source, root):
    del root
    prepared = canonical(source, "fullard26", {
        "study_celltype": {"source": "subclass"},
        "sample": {"source": "donor_id"},
        "subject": {"source": "donor_id"},
        "sex": {"source": "sex", "lower": True},
        "bmi": {"constant": None},
        "cmv": {"constant": "not_provided"},
        "ethnicity": {"source": "self_reported_ethnicity", "lower": True},
        "ethnicity_fine": {"source": "self_reported_ethnicity", "lower": True},
        "technology": {"source": "assay", "map": {"10x 3' v3": "10X3'v3"},
                       "default": "not_provided"},
        "aligner": {"constant": "not_provided"},
        "genome": {"constant": "not_provided"},
        "demultiplexing": {"constant": "not_provided"},
        "frozen": {"constant": "not_provided"},
        "include_intronic": {"constant": "not_provided"},
        "smoking_status": {"constant": "not_provided"},
        "disease_status": {"constant": "not_provided"},
        "study_site": {"source": "Source", "prefix": "fullard26_"},
        "country": {"constant": "not_provided"},
        "batch_single_cell": {"constant": "not_provided"},
    })
    stages = source["development_stage"].astype("string")
    years = pd.to_numeric(stages.str.extract(r"^(\d+)-year-old stage$", expand=False), errors="coerce")
    months = pd.to_numeric(stages.str.extract(r"^(\d+)-month-old stage$", expand=False), errors="coerce")
    prepared["age"] = years.astype("Float64").fillna(months.astype("Float64") / 12).astype(float)
    prepared["fullard_genetic_ancestry"] = source["genetic_ancestry"].astype("string").fillna("not_provided")
    # Keep source diagnosis fields in harmonized observations for future modeling.
    for name in ("AD_status", "DLBD_status", "FTD_status", "Tauopathy_status", "Vascular_status",
                 "ASCVD_status", "Schizophrenia", "Bipolar_Disorder", "Parkinson_disease",
                 "Tardive_dyskinesia"):
        prepared[f"fullard_{name}"] = source[name].astype("string").fillna("not_provided")
    return prepared
