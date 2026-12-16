import json
import subprocess

import anndata as ad
import pandas as pd

from pbmc_pipeline.merge_qc import generate_merge_qc_report


def test_merge_qc_runner_uses_a_writable_temporary_matplotlib_cache(tmp_path, monkeypatch):
    template = tmp_path / "merge_qc_report.py"
    template.write_text("{}")
    pseudobulk = tmp_path / "merged.h5ad"
    ad.AnnData(obs=pd.DataFrame({"tissue": ["brain"]}, index=["sample"])).write_h5ad(pseudobulk)
    run_report = tmp_path / "merged.json"
    run_report.write_text(json.dumps({"kind": "pseudobulk_merge"}))
    studies_config = tmp_path / "studies.json"
    studies_config.write_text("{}")
    calls = []

    def record(command, **kwargs):
        calls.append((command, kwargs))
        if "--execute" in command:
            notebook = tmp_path / "output" / "harmonization" / "harmonization_qc" / "merged" / "executed.ipynb"
            notebook.write_text(
                '{"cells": [], "metadata": {}, "nbformat": 4, "nbformat_minor": 5}'
            )
        if command[command.index("--to") + 1] == "html":
            report = tmp_path / "output" / "harmonization" / "harmonization_qc" / "merged" / "report.html"
            report.write_text(
                '<nav><!-- REPORT_TOC_PLACEHOLDER --></nav>'
                '<h2 id="merge-summary">Merge Summary</h2>'
            )

        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr("pbmc_pipeline.notebook.subprocess.run", record)
    html = generate_merge_qc_report(
        root=tmp_path,
        inputs=[pseudobulk],
        reports=[run_report],
        output_dir=tmp_path / "output" / "harmonization" / "harmonization_qc" / "merged",
        template_path=template,
        studies_config_path=studies_config,
    )

    assert html == tmp_path / "output" / "harmonization" / "harmonization_qc" / "merged" / "report.html"
    assert len(calls) == 3
    matplotlib_cache = calls[0][1]["env"]["MPLCONFIGDIR"]
    assert matplotlib_cache.startswith("/tmp/pbmc-notebook-")
    assert matplotlib_cache.endswith("/matplotlib")
    assert '<a href="#merge-summary">Merge Summary</a>' in html.read_text()
    notebook = json.loads((html.parent / "executed.ipynb").read_text())
    assert notebook["metadata"]["title"] == "Brain merge QC | Ageing harmonization"
