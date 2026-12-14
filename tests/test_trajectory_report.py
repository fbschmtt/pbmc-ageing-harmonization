import json
from pathlib import Path

import anndata as ad
import pandas as pd
import pytest

from pbmc_pipeline import trajectory_report


def test_tissue_report_filter_keeps_residual_clustering_tissue_scoped(tmp_path, monkeypatch):
    de_dir = tmp_path / "analysis" / "per_type"
    for tissue, cell_type in (("blood", "Monocyte"), ("brain", "Astro")):
        cell_dir = de_dir / f"{tissue}-{cell_type.lower()}"
        (cell_dir / "combined").mkdir(parents=True)
        (cell_dir / "run_metadata.json").write_text(json.dumps({
            "cell_type": cell_type,
            "tissue": tissue,
            "models": [{"purpose": "age_trajectory", "status": "complete"}],
            "age_trajectory": {"status": "complete", "retained_bins": []},
        }))

    seen = {}

    def fake_residuals(directory, settings, output_dir, *, tissue=None):
        seen["tissue"] = tissue
        return {}, {}, {"status": "complete", "cross_cell_type": {"status": "complete"}}

    monkeypatch.setattr(
        "pbmc_pipeline.trajectory_analysis._read_cell_type_residuals", fake_residuals
    )
    from pbmc_pipeline.config import AgeTrajectorySettings
    from pbmc_pipeline.trajectory_analysis import analyze_age_trajectories

    settings = AgeTrajectorySettings.from_mapping(
        json.loads((Path(__file__).parents[1] / "config/pipeline.json").read_text())
        ["differential_expression"]["age_trajectory"]
    )
    metadata = analyze_age_trajectories(
        de_dir, tmp_path / "analysis" / "brain" / "trajectory", settings, tissue="brain"
    )

    assert seen["tissue"] == "brain"
    assert metadata["tissue_scope"] == "brain"
    assert [record["cell_type"] for record in metadata["cell_type_support"]] == ["Astro"]


def test_trajectory_report_orchestrator_records_partial_runs_and_continues(tmp_path, monkeypatch):
    output_root = tmp_path / "analysis"
    calls = []
    blood_input = tmp_path / "blood_pseudobulk_merged.h5ad"
    brain_input = tmp_path / "brain_pseudobulk_merged.h5ad"
    blood_input.touch()
    brain_input.touch()

    def fake_report(**kwargs):
        calls.append(kwargs["tissue"])
        if kwargs["tissue"] == "blood":
            raise RuntimeError("blood render failed")
        return kwargs["output_dir"] / "report.html"

    monkeypatch.setattr(trajectory_report, "generate_trajectory_report", fake_report)
    manifest_path = None
    with pytest.raises(RuntimeError, match="Trajectory report run was partial"):
        manifest_path = trajectory_report.generate_trajectory_reports(
            differential_expression_dirs=[tmp_path / "analysis" / "per_type"],
            pseudobulk_paths=[blood_input, brain_input],
            output_root=output_root,
            config_path=Path(__file__).parents[1] / "config/pipeline.json",
            template_path=Path("reports/trajectory_analysis_report.py"),
            project_root=Path.cwd(),
        )
    manifest_path = output_root / "trajectory_report_manifest.json"
    manifest = json.loads(manifest_path.read_text())

    assert calls == ["blood", "brain", None]
    assert manifest["status"] == "partial"
    assert [row["status"] for row in manifest["reports"]] == ["failed", "complete", "complete"]


def test_trajectory_report_orchestrator_runs_tissue_report_without_global_scope(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(
        trajectory_report,
        "generate_trajectory_report",
        lambda **kwargs: calls.append(kwargs["tissue"]) or kwargs["output_dir"] / "report.html",
    )
    output_root = tmp_path / "analysis"
    brain_input = tmp_path / "brain_pseudobulk_merged.h5ad"
    brain_input.touch()
    trajectory_report.generate_trajectory_reports(
        differential_expression_dirs=[tmp_path / "analysis" / "per_type"],
        pseudobulk_paths=[brain_input],
        output_root=output_root,
        config_path=Path(__file__).parents[1] / "config/pipeline.json",
        template_path=Path("reports/trajectory_analysis_report.py"),
        project_root=Path.cwd(),
    )

    manifest = json.loads((output_root / "trajectory_report_manifest.json").read_text())
    assert calls == ["brain"]
    assert manifest["status"] == "complete"
    assert [row["scope"] for row in manifest["reports"]] == ["brain"]


def test_trajectory_report_orchestrator_reads_tissue_from_synthetic_inputs(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(
        trajectory_report,
        "generate_trajectory_report",
        lambda **kwargs: calls.append((kwargs["tissue"], kwargs["pseudobulk_path"]))
        or kwargs["output_dir"] / "report.html",
    )
    blood_input = tmp_path / "analysis" / "combined" / "synthetic_de" / "pseudobulk_merged.h5ad"
    brain_input = tmp_path / "analysis" / "brain" / "combined" / "synthetic_de" / "pseudobulk_merged.h5ad"
    blood_input.parent.mkdir(parents=True)
    brain_input.parent.mkdir(parents=True)
    ad.AnnData(obs=pd.DataFrame({"tissue": ["blood"]})).write_h5ad(blood_input)
    ad.AnnData(obs=pd.DataFrame({"tissue": ["brain"]})).write_h5ad(brain_input)

    trajectory_report.generate_trajectory_reports(
        differential_expression_dirs=[tmp_path / "analysis" / "per_type"],
        pseudobulk_paths=[blood_input, brain_input],
        output_root=tmp_path / "analysis",
        config_path=Path(__file__).parents[1] / "config/pipeline.json",
        template_path=Path("reports/trajectory_analysis_report.py"),
        project_root=Path.cwd(),
    )

    assert [tissue for tissue, _path in calls] == ["blood", "brain", None]
    assert calls[-1][1] == [blood_input, brain_input]
