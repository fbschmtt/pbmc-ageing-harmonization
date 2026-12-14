import json
from pathlib import Path

import pytest

from scripts.check_trajectory_reports import check_reports


def test_trajectory_report_check_requires_tissue_and_global_reports(tmp_path):
    outdir = tmp_path
    analysis = outdir / "analysis"
    records = []
    config = json.loads((Path(__file__).parents[1] / "config/pipeline.json").read_text())
    scopes = [*config["tissues"], *( ["cross_tissue"] if len(config["tissues"]) > 1 else [])]
    for scope in scopes:
        relative = f"analysis/{scope}/combined/trajectory" if scope != "cross_tissue" else "analysis/combined/trajectory"
        report_dir = outdir / relative
        report_dir.mkdir(parents=True)
        (report_dir / "report.html").write_text("<html></html>")
        support = (
            [{"cell_type": f"{tissue}::Type"} for tissue in config["tissues"]]
            if scope == "cross_tissue" else [{"cell_type": "Type"}]
        )
        metadata = {"tissue_scope": scope, "cell_type_support": support}
        if scope == "cross_tissue":
            metadata["n_cross_cell_type_trajectories"] = 1
        (report_dir / "analysis_metadata.json").write_text(json.dumps(metadata))
        records.append({"scope": scope, "output": relative, "status": "complete", "report": "report.html"})
    analysis.mkdir(parents=True, exist_ok=True)
    (analysis / "trajectory_report_manifest.json").write_text(
        json.dumps({"status": "complete", "reports": records})
    )

    check_reports(outdir)


def test_trajectory_report_check_rejects_a_missing_scope(tmp_path):
    analysis = tmp_path / "analysis"
    analysis.mkdir()
    (analysis / "trajectory_report_manifest.json").write_text(
        json.dumps({"status": "complete", "reports": []})
    )

    with pytest.raises(ValueError, match="Trajectory report scopes differ"):
        check_reports(tmp_path)
