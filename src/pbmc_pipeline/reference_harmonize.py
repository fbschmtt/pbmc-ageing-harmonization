"""Observation contract for tissue-specific reference annotations."""
from __future__ import annotations

import copy


def reference_schema(schema: dict) -> dict:
    """Use a tissue-neutral prediction field for trained-reference outputs."""
    result = copy.deepcopy(schema)
    for level in ("l1", "l2", "l3"):
        result["required"].pop(f"aifi_{level}_majority", None)
    return result

