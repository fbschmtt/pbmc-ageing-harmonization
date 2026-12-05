import numpy as np
import pytest

from pbmc_pipeline.celltypist_reference import balanced_indices


def test_balanced_sampling_respects_limit_and_reproducibility():
    first = balanced_indices([100_000, 80_000, 70_000], 100_000, 42)
    again = balanced_indices([100_000, 80_000, 70_000], 100_000, 42)
    assert [len(x) for x in first] == [33_333] * 3
    assert all(np.array_equal(a, b) for a, b in zip(first, again, strict=True))
    assert all(len(np.unique(x)) == len(x) for x in first)


def test_smallest_source_limits_all_sources():
    assert [len(x) for x in balanced_indices([12, 4, 8], 100, 1)] == [4, 4, 4]


@pytest.mark.parametrize("lengths,limit", [([], 10), ([1, 0, 3], 10), ([1, 2, 3], 2)])
def test_invalid_training_sources_fail(lengths, limit):
    with pytest.raises(ValueError):
        balanced_indices(lengths, limit, 0)


def test_training_reads_sources_sequentially(tmp_path, monkeypatch):
    import sys
    from types import SimpleNamespace

    import anndata as ad
    import pandas as pd
    from scipy import sparse

    from pbmc_pipeline.celltypist_reference import train_reference

    paths = []
    for number in range(3):
        path = tmp_path / f"source-{number}.h5ad"
        obj = ad.AnnData(
            X=sparse.csr_matrix([[1, 2], [2, 1], [1, 1]]),
            obs=pd.DataFrame({"subclass": ["A", "B", "A"]}, index=["a", "b", "c"]),
            var=pd.DataFrame({"feature_name": ["X", "Y"]}, index=["g1", "g2"]),
        )
        obj.write_h5ad(path)
        paths.append(path)

    open_count = 0
    original_read = ad.read_h5ad

    class TrackedSource:
        def __init__(self, source):
            self.source = source
            self.file = self
            self.n_obs = source.n_obs

        def __getitem__(self, item):
            return self.source[item]

        def close(self):
            nonlocal open_count
            self.source.file.close()
            open_count -= 1

    def tracked_read(path, *args, **kwargs):
        nonlocal open_count
        obj = original_read(path, *args, **kwargs)
        if kwargs.get("backed"):
            open_count += 1
            assert open_count == 1
            return TrackedSource(obj)
        return obj

    class FakeModel:
        features = ("X", "Y")

        def write(self, path):
            with open(path, "wb") as file:
                file.write(b"model")

    def fake_train(data, **kwargs):
        assert data.n_obs == 6
        assert kwargs["labels"] == "subclass"
        assert kwargs["with_mean"]
        assert kwargs["feature_selection"]
        assert kwargs["top_genes"] == 100
        return FakeModel()

    monkeypatch.setattr(ad, "read_h5ad", tracked_read)
    monkeypatch.setitem(sys.modules, "celltypist", SimpleNamespace(train=fake_train))
    report = train_reference(paths, tmp_path / "model.pkl", tmp_path / "report.json", 6, 42,
                             label_column="subclass", reference_study="fullard26",
                             features={"source_column": "feature_name", "duplicate_policy": "sum"})
    assert open_count == 0
    assert [source["selected_cells"] for source in report["sources"]] == [2, 2, 2]
    assert not list(tmp_path.glob("celltypist-training-*"))


def test_sampling_supports_any_number_of_reference_files():
    assert [len(x) for x in balanced_indices([20], 8, 42)] == [8]
    assert [len(x) for x in balanced_indices([20, 20], 8, 42)] == [4, 4]


def test_reference_configuration_rejects_bad_limits():
    import json
    from pathlib import Path

    from pbmc_pipeline.config import ConfigurationError, validate_annotation_references

    root = Path(__file__).resolve().parents[1]
    pipeline = json.loads((root / "config/pipeline.json").read_text())
    validate_annotation_references(pipeline)
    pipeline["annotation_references"]["brain"]["max_cells"] = 2
    with pytest.raises(ConfigurationError, match="max_cells"):
        validate_annotation_references(pipeline)


def test_training_cli_uses_named_configured_reference(tmp_path, monkeypatch):
    import sys
    from pathlib import Path

    from pbmc_pipeline import celltypist_reference

    captured = {}

    def fake_train(paths, model, report, max_cells, seed, **kwargs):
        captured.update(paths=paths, max_cells=max_cells, seed=seed, **kwargs)
        return {}

    root = Path(__file__).resolve().parents[1]
    monkeypatch.setattr(celltypist_reference, "train_reference", fake_train)
    monkeypatch.setattr(sys, "argv", ["train", "--project-root", str(root), "--reference", "brain",
                                    "--model", str(tmp_path / "model.pkl"),
                                    "--report", str(tmp_path / "report.json")])
    celltypist_reference.main()
    assert len(captured["paths"]) == 3
    assert captured["max_cells"] == 100_000
    assert captured["reference_study"] == "fullard26"
    assert captured["label_column"] == "subclass"
    assert captured["top_genes"] == 100


def test_configuration_rejects_reference_from_other_tissue():
    import json
    from pathlib import Path

    from pbmc_pipeline.config import ConfigurationError, validate_configuration

    root = Path(__file__).resolve().parents[1]
    pipeline = json.loads((root / "config/pipeline.json").read_text())
    studies = json.loads((root / "config/studies.json").read_text())
    schema = json.loads((root / "config/harmonized_obs_schema.json").read_text())
    studies["studies"]["onek1k"]["annotation"]["reference"] = "brain"
    with pytest.raises(ConfigurationError, match="reference tissue does not match"):
        validate_configuration(pipeline, studies, schema)
