"""Metadata mappings for the Catching prefrontal cortex dataset."""
from __future__ import annotations

import pandas as pd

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
        # Reported study-level assay; the supplied H5AD contains the RNA modality.
        "technology": {"constant": "10X Multiome"},
        "aligner": {"constant": "Cell Ranger ARC 2.0.2"},
        # The supplied expression matrix uses this RNA reference; the paper
        # reports vhg38 for chromatin accessibility.
        "genome": {"constant": "vGRCh38-2024-A"},
        "demultiplexing": {"constant": "not_provided"},
        "frozen": {"constant": "not_provided"},
        # inferred: ARC 2.0 default mode counts intronic alignments.
        "include_intronic": {"constant": "yes"},
        "smoking_status": {"constant": "not_provided"},
        "disease_status": {"constant": "not_provided"},
        "study_site": {
            "concat": ["cohort", "Brain_bank"], "separator": "_", "prefix": "catching26_",
        },
        "country": {"constant": "not_provided"},
        "batch_single_cell": {"source": "batch", "prefix": "catching26_"},
    })
    prepared["genetic_ancestry"] = source["Ancestry"].astype("string").fillna("not_provided")
    prepared["pmi"] = pd.to_numeric(source["PMI"], errors="raise").astype("Float64")
    # Source PMIs are reported in hours; the canonical field preserves that unit.
    return prepared
