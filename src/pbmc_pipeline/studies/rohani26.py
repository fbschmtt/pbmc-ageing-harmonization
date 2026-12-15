"""Metadata mappings for the Rohani BrainVar RNA dataset."""
from __future__ import annotations

import logging

import pandas as pd

from ..metadata import MetadataError
from .common import canonical, safe_left_join

_PCW_AT_BIRTH = 38.0
_WEEKS_PER_YEAR = 365.2425 / 7
_DONOR_METADATA_PATH = "input_data/rohani26/media-6.xlsx"
LOGGER = logging.getLogger(__name__)


def enrich_source_obs(source, root):
    """Join Table S1 donor metadata to RNA libraries through Table S2 BioSampleID."""
    workbook = root / _DONOR_METADATA_PATH
    donors = pd.read_excel(workbook, sheet_name="Table S1", skiprows=1, dtype={"SubjectID": "string"})
    libraries = pd.read_excel(
        workbook,
        sheet_name="Table S2",
        skiprows=1,
        usecols=["LibraryModality", "SubjectID", "BioSampleID"],
        dtype={"SubjectID": "string", "BioSampleID": "string"},
    )
    donors["SubjectID"] = donors["SubjectID"].astype("string").str.strip()
    libraries["SubjectID"] = libraries["SubjectID"].astype("string").str.strip()
    libraries["BioSampleID"] = libraries["BioSampleID"].astype("string").str.strip()
    donors = donors.rename(columns={
        "Age": "donor_age",
        "AgeUnits": "donor_age_unit",
        "SexForAnalysis": "donor_sex_for_analysis",
        "SexReported": "donor_sex_reported",
        "AncestryPCA": "donor_ancestry_pca",
        "AncestryReported": "donor_ancestry_reported",
        "PMI_hours": "donor_pmi_hours",
        "pH": "donor_ph",
        "RIN": "donor_rin",
        "AgeDays": "donor_age_days_since_conception",
        "Period": "donor_period",
        "Epoch": "donor_epoch",
        "XIST_depth_RNA": "donor_xist_depth_rna",
        "paired_snRNA_libraries": "donor_paired_snRNA_libraries",
    })
    if donors["SubjectID"].isna().any() or donors["SubjectID"].duplicated().any():
        raise MetadataError("Rohani Table S1 must have one row per non-missing SubjectID")
    gex = libraries.loc[libraries["LibraryModality"].astype("string").str.upper().eq("GEX")].copy()
    if gex["BioSampleID"].isna().any() or gex["BioSampleID"].duplicated().any():
        raise MetadataError("Rohani Table S2 GEX rows must have unique non-missing BioSampleID values")
    donor_columns = [
        "SubjectID", "donor_age", "donor_age_unit", "donor_sex_for_analysis",
        "donor_sex_reported", "donor_ancestry_pca", "donor_ancestry_reported",
        "donor_pmi_hours", "donor_ph", "donor_rin", "donor_age_days_since_conception",
        "donor_period", "donor_epoch", "donor_xist_depth_rna",
        "has_snRNA", "Usable_sn_eQTL", "donor_paired_snRNA_libraries",
    ]
    missing_columns = sorted(set(donor_columns) - set(donors.columns))
    if missing_columns:
        raise MetadataError(f"Rohani Table S1 is missing required columns: {missing_columns}")
    mapping = gex[["BioSampleID", "SubjectID"]].merge(
        donors[donor_columns], on="SubjectID", how="left", validate="many_to_one",
    ).rename(columns={"BioSampleID": "library"})
    source_libraries = source["library"].astype("string").str.strip()
    mapped_libraries = set(mapping["library"].dropna().astype(str))
    missing = sorted(set(source_libraries.dropna().astype(str)) - mapped_libraries)
    if missing:
        raise MetadataError(f"Rohani Table S2 does not map expression libraries: {missing[:10]}")
    enriched = source.copy()
    enriched["library"] = source_libraries
    enriched = safe_left_join(enriched, mapping, ["library"])
    source_age = pd.to_numeric(enriched["Age"], errors="coerce")
    donor_age = pd.to_numeric(enriched["donor_age"], errors="coerce")
    age_mismatch = source_age.notna() & donor_age.notna() & (source_age - donor_age).abs().gt(1e-6)
    source_units = enriched["Age_Unit"].astype("string").str.strip().str.casefold()
    donor_units = enriched["donor_age_unit"].astype("string").str.strip().str.casefold()
    unit_mismatch = source_units.notna() & donor_units.notna() & source_units.ne(donor_units)
    if age_mismatch.any() or unit_mismatch.any():
        cells = enriched.index[age_mismatch | unit_mismatch].astype(str).tolist()
        raise MetadataError(f"Rohani Table S1 age disagrees with cell metadata for cells: {cells[:10]}")

    if enriched["SubjectID"].isna().any():
        raise MetadataError("Rohani GEX BioSampleID must map to a donor SubjectID")
    library_sizes = (
        enriched.groupby(["SubjectID", "library"], observed=True)
        .size().rename("input_cell_count").reset_index()
    )
    input_cell_counts = library_sizes.set_index(["SubjectID", "library"])[
        "input_cell_count"
    ].to_dict()
    ranked = library_sizes.sort_values(
        ["SubjectID", "input_cell_count", "library"],
        ascending=[True, False, True], kind="stable",
    )
    selected = ranked.drop_duplicates("SubjectID", keep="first").copy()
    chosen_by_donor = selected.set_index("SubjectID")["library"].to_dict()
    for subject, donor_libraries in ranked.groupby("SubjectID", sort=False):
        if len(donor_libraries) < 2:
            continue
        ordered_libraries = [
            f"{row.library}={int(row.input_cell_count)}"
            f"{' (selected)' if row.library == chosen_by_donor[subject] else ''}"
            for row in donor_libraries.itertuples(index=False)
        ]
        LOGGER.info(
            "sample_selection study=rohani26 subject=%s libraries_by_input_cells_desc=%s",
            subject,
            ", ".join(ordered_libraries),
        )
    retained = pd.Series(
        [chosen_by_donor[subject] == library for subject, library in
         zip(enriched["SubjectID"], enriched["library"], strict=True)],
        index=enriched.index,
    )
    enriched["rohani_input_cell_count"] = pd.array(
        [input_cell_counts[(subject, library)] for subject, library in
         zip(enriched["SubjectID"], enriched["library"], strict=True)],
        dtype="Int64",
    )
    excluded = ranked.merge(
        selected[["SubjectID", "library"]].rename(columns={"library": "selected_library"}),
        on="SubjectID", how="left", validate="many_to_one",
    )
    excluded = excluded.loc[excluded["library"].ne(excluded["selected_library"])]
    enriched = enriched.loc[retained].copy()
    enriched.attrs["sample_selection"] = {
        "strategy": "largest input cell count per donor",
        "tie_break": "alphabetically smallest BioSampleID (library)",
        "cell_count_source": "aligned input cells in meta.tsv / expression matrix",
        "donors": int(selected["SubjectID"].nunique()),
        "input_biosamples": len(library_sizes),
        "retained_biosamples": len(selected),
        "excluded_biosamples": [
            {
                "subject": str(row.SubjectID),
                "library": str(row.library),
                "input_cell_count": int(row.input_cell_count),
                "selected_library": str(row.selected_library),
            }
            for row in excluded.itertuples(index=False)
        ],
    }
    return enriched


def prepare_cells(source, root):
    del root
    prepared = canonical(source, "rohani26", {
        "study_celltype": {"source": "celltype_v2"},
        "sample": {"source": "library"},
        "subject": {"source": "SubjectID"},
        "sex": {"source": "donor_sex_for_analysis", "map": {"XX": "female", "XY": "male"}},
        "bmi": {"constant": None},
        "cmv": {"constant": "not_provided"},
        # Source label is reported ancestry, used as best-effort shared
        # ethnicity metadata; genetic PCA ancestry remains separate below.
        "ethnicity": {"source": "donor_ancestry_reported", "lower": True},
        "ethnicity_fine": {"source": "donor_ancestry_reported", "lower": True},
        "technology": {"constant": "single-nucleus multiome (RNA modality)"},
        "aligner": {"constant": "Cell Ranger 6.0.1"},
        "genome": {"constant": "GRCh38"},
        "demultiplexing": {"constant": "not_provided"},
        "frozen": {"constant": "not_provided"},
        "include_intronic": {"constant": "yes"},
        "smoking_status": {"constant": "not_provided"},
        "disease_status": {"constant": "not_provided"},
        "study_site": {"constant": "rohani26_BrainVar"},
        "country": {"constant": "not_provided"},
        "batch_single_cell": {"source": "batch", "prefix": "rohani26_"},
    })
    batch = source["batch"].astype("string").replace("", pd.NA)
    prepared["batch_single_cell"] = ("rohani26_" + batch).fillna(
        "rohani26__sample__" + prepared["sample"].astype("string")
    )
    # Keep reported age units consistent and reject unexpected unit labels.
    units = source["donor_age_unit"].astype("string").str.lower()
    age = pd.to_numeric(source["donor_age"], errors="raise").astype("Float64")
    unsupported = ~units.isin(["years", "year", "pcw"])
    if unsupported.any():
        raise ValueError(f"Unsupported Rohani age units: {sorted(units[unsupported].unique())}")
    # inferred: conception is 40 gestational weeks before birth, including the
    # 2-week LMP offset; PCW starts at conception, so 38 PCW is age zero.
    prepared["age"] = age.where(
        units.isin(["years", "year"]), (age - _PCW_AT_BIRTH) / _WEEKS_PER_YEAR
    ).astype("Float64")
    prepared["pmi"] = pd.to_numeric(source["donor_pmi_hours"], errors="coerce").astype("Float64")
    prepared["genetic_ancestry"] = source["donor_ancestry_pca"].astype("string").fillna("not_provided")
    return prepared
