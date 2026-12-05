"""Standalone validation uses the same shard gates as the workflow."""
from pathlib import Path

import pytest

from pbmc_pipeline import validate_study as module


def test_validate_study_checks_all_shards_before_harmonizing(tmp_path, monkeypatch):
    study = {
        "annotation": {"reference": "blood"}, "counts_source": "X",
        "input": "h.h5ad", "test_input": "h.h5ad",
        "shards": [{"id": name, "input": f"{name}.h5ad", "test_input": f"{name}.h5ad"}
                   for name in ("h", "r", "m")],
    }
    pipeline = {"test_input_root": "test_data", "annotation_references": {"blood": {"kind": "pretrained"}}}
    monkeypatch.setattr(module, "load_configuration", lambda *_: (pipeline, {"studies": {"study": study}}, {}))
    events = []
    monkeypatch.setattr(module, "prepare_study", lambda *args: events.append(("prepare", args[4].name)))
    monkeypatch.setattr(module, "validate_shard_metadata", lambda _, paths: events.append(("metadata", tuple(paths))))
    monkeypatch.setattr(module, "validate_feature_universes", lambda _, paths, *args: events.append(("features", tuple(paths))))
    monkeypatch.setattr(module, "harmonize_study", lambda *args, **kw: events.append(("harmonize", kw["input_path"].name)))

    module.validate_study(tmp_path, "study", tmp_path / "out", test=True)
    assert events == [("prepare", "h.h5ad"), ("prepare", "r.h5ad"), ("prepare", "m.h5ad"),
                      ("metadata", ("h", "r", "m")), ("features", ("h", "r", "m")),
                      ("harmonize", "h.h5ad"), ("harmonize", "r.h5ad"), ("harmonize", "m.h5ad")]


def test_validation_rejects_bad_shards_before_harmonization(tmp_path, monkeypatch):
    study = {"annotation": {}, "counts_source": "X", "input": "x", "test_input": "x"}
    pipeline = {"test_input_root": "test_data", "annotation_references": {"blood": {"kind": "pretrained"}}}
    monkeypatch.setattr(module, "load_configuration", lambda *_: (pipeline, {"studies": {"study": study}}, {}))
    monkeypatch.setattr(module, "prepare_study", lambda *args: None)
    def reject(*args):
        raise ValueError("overlapping samples")
    monkeypatch.setattr(module, "validate_shard_metadata", reject)
    monkeypatch.setattr(module, "harmonize_study", lambda *args, **kwargs: pytest.fail("must not run"))
    with pytest.raises(ValueError, match="overlapping samples"):
        module.validate_study(Path(tmp_path), "study", tmp_path / "out", test=True)
