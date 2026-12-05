"""Metadata mappings for the Catching prefrontal cortex dataset."""
from __future__ import annotations

from .common import canonical


def prepare_cells(source, root):
    del root
    prepared = canonical(source, "catching26", {
        "study_celltype": {"source": "cell_type"},
        "sample": {"source": "SampleID"},
        "subject": {"source": "SampleID"},
        "age": {"source": "Age", "dtype": "float"},
        "sex": {"source": "Sex", "lower": True},
        "bmi": {"constant": None},
        "cmv": {"constant": "not_provided"},
        "ethnicity": {"source": "Race", "lower": True},
        "ethnicity_fine": {"source": "Ethnicity", "lower": True},
        "technology": {"constant": "not_provided"},
        "aligner": {"constant": "not_provided"},
        "genome": {"constant": "not_provided"},
        "demultiplexing": {"constant": "not_provided"},
        "frozen": {"constant": "not_provided"},
        "include_intronic": {"constant": "not_provided"},
        "smoking_status": {"constant": "not_provided"},
        "disease_status": {"constant": "not_provided"},
        "study_site": {"source": "Brain_bank", "prefix": "catching26_"},
        "country": {"constant": "not_provided"},
        "batch_single_cell": {"source": "batch", "prefix": "catching26_"},
    })
    prepared["catching_ancestry"] = source["Ancestry"].astype("string").fillna("not_provided")
    return prepared
