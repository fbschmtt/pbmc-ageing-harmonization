"""Shared study-specific sample inclusion rules."""

import pandas as pd


def positive_diagnosis_mask(obs: pd.DataFrame, studies: pd.Series, fields: dict) -> pd.Series:
    """Find explicit positive diagnoses in the configured fields for each study."""
    excluded = pd.Series(False, index=obs.index)
    for study, columns in fields.items():
        study_mask = studies == study
        for column in columns:
            if column in obs:
                diagnosis = obs[column].astype('string').str.strip().str.casefold()
                excluded |= study_mask & diagnosis.isin({'yes', 'positive', 'true', '1'})
    return excluded
