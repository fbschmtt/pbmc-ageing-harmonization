"""Metadata mappings for the Mathys aged human prefrontal cortex dataset."""
from __future__ import annotations

import re

import pandas as pd

from .common import canonical, safe_left_join


def enrich_source_obs(source, root):
    """Join donor-level source fields for canonical mapping and audit output."""
    donor = pd.read_csv(root / "input_data/mathys23/individual_metadata_deidentified.tsv",
                        sep="\t", dtype="string", keep_default_na=False)
    donor = donor.rename(columns={"subject": "Individual"})
    return safe_left_join(source, donor, ["Individual"])


def _age_midpoint(value):
    value = str(value).strip()
    match = re.fullmatch(r"\((\d+),(\d+)\]", value)
    if match:
        return (int(match.group(1)) + int(match.group(2))) / 2
    if value == "90+":
        # inferred: numeric proxy for the open-ended 90+ source age category.
        return 95.0
    return pd.NA


def prepare_cells(source, root):
    del root
    prepared = canonical(source, "mathys23", {
        "study_celltype": {"source": "Cell_Type"},
        "sample": {"source": "Individual"},
        "subject": {"source": "Individual"},
        "sex": {"source": "msex", "map": {"0": "female", "1": "male"}},
        "bmi": {"constant": None},
        "cmv": {"constant": "not_provided"},
        "ethnicity": {
            "source": "race", "map": {"1": "white", "2": "black or african-american"},
            "default": "not_provided",
        },
        "ethnicity_fine": {
            "source": "race", "map": {"1": "white", "2": "black or african-american"},
            "default": "not_provided",
        },
        "technology": {"constant": "single-nucleus multiome (RNA modality)"},
        "aligner": {"constant": "not_provided"},
        "genome": {"constant": "not_provided"},
        "demultiplexing": {"constant": "not_provided"},
        "frozen": {"constant": "not_provided"},
        "include_intronic": {"constant": "not_provided"},
        "smoking_status": {"constant": "not_provided"},
        "disease_status": {"constant": "not_provided"},
        "study_site": {"constant": "mathys23_ROSMAP"},
        "country": {"constant": "not_provided"},
        "batch_single_cell": {"source": "Batch", "prefix": "mathys23_"},
    })
    prepared["age"] = source["age_death"].map(_age_midpoint).astype("Float64")
    prepared["pmi"] = pd.to_numeric(source["pmi"], errors="coerce").astype("Float64")
    diagnosis = source["Pathologic_diagnosis_of_AD"].astype("string").str.strip().str.lower()
    prepared["alzheimer_disease_status"] = diagnosis.map({"yes": "Yes", "no": "No"}).fillna("not_provided")
    prepared["diagnosis_summary"] = prepared["alzheimer_disease_status"].map(
        {"Yes": "Alzheimer's disease pathology: positive", "No": "Alzheimer's disease pathology: negative"}
    ).fillna("not_provided")
    return prepared
