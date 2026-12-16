import json
import os
import subprocess
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from pbmc_pipeline.notebook import render_notebook
from pbmc_pipeline.report_monitoring import (
    _report_cell_end,
    _report_cell_start,
    _report_object_summary,
    report_phase,
    start_report_monitoring,
)
from pbmc_pipeline.report_toc import populate_html_toc


def test_report_toc_links_repeated_and_generated_headings_to_unique_targets(tmp_path):
    report = tmp_path / 'report.html'
    report.write_text('''<nav><!-- REPORT_TOC_PLACEHOLDER --></nav>
<h1 id="Model">Model</h1><h2 id="Residuals">Residuals<a class="anchor-link" href="#Residuals">¶</a></h2>
<h3 id="Against-Age">Against Age</h3><h1 id="Other">Other</h1>
<h2 id="Residuals">Residuals<a class="anchor-link" href="#Residuals">¶</a></h2>
<h3 id="Against-Age">Against Age</h3><div id="cell"><h3>Against Depth</h3><h3>Against Age</h3></div>
<h2 id="Mean%E2%80%93dispersion">Mean–dispersion<a class="anchor-link" href="#Mean%E2%80%93dispersion">¶</a></h2>''')
    populate_html_toc(report, minimum_heading_level=1)
    from bs4 import BeautifulSoup

    soup = BeautifulSoup(report.read_text(), 'html.parser')
    headings = soup.select('h1, h2, h3')
    ids = [heading.get('id') for heading in headings]
    assert all(ids) and len(ids) == len(set(ids))
    from urllib.parse import unquote

    assert [unquote(link['href'][1:]) for link in soup.select('nav a')] == ids
    assert all(unquote(a['href'][1:]) == h['id'] for h in headings for a in h.select('a.anchor-link'))


def test_report_monitoring_is_reusable_and_stops_cleanly(tmp_path, monkeypatch):
    log_path = tmp_path / "report-progress.log"
    monkeypatch.setenv("DE_REPORT_PROGRESS_LOG", str(log_path))
    monkeypatch.setenv("DE_REPORT_MEMORY_INTERVAL_SECONDS", "60")
    monkeypatch.setenv("DE_REPORT_HEARTBEAT_INTERVAL_SECONDS", "30")
    stop_event, threads = start_report_monitoring()
    try:
        with report_phase("unit", step=1):
            _report_cell_start(SimpleNamespace(raw_cell="# heading\nprint('ready')"))
            _report_cell_end(SimpleNamespace())
    finally:
        stop_event.set()
        for thread in threads:
            thread.join(timeout=2)

    assert all(not thread.is_alive() for thread in threads)
    log = log_path.read_text()
    assert "phase_start name=unit step=1" in log
    assert "cell_start cell_index=" in log
    assert "cell_end cell_index=" in log
    assert "memory_monitor_threads_started" in log
    assert "global.report_array:ndarray:shape=3" in _report_object_summary({
        "report_array": np.ones(3),
    })


def test_notebook_lifecycle_isolates_all_tool_phases_without_changing_parent_environment(tmp_path, monkeypatch):
    template = tmp_path / "report.py"
    template.write_text("# %%\nprint('report')\n")
    output = tmp_path / "output"
    environment_before = dict(os.environ)
    calls = []

    def run(command, **kwargs):
        env = kwargs["env"]
        for key in ("MPLCONFIGDIR", "NUMBA_CACHE_DIR", "JUPYTER_DATA_DIR", "IPYTHONDIR",
                    "JUPYTER_CONFIG_DIR", "JUPYTER_RUNTIME_DIR"):
            assert Path(env[key]).is_dir()
            assert env[key].startswith("/tmp/pbmc-notebook-")
        assert env["REPORT_INPUT"] == "test-data"
        calls.append(command)
        if "--execute" in command:
            (output / "executed.ipynb").write_text(json.dumps({"cells": [], "metadata": {},
                                                            "nbformat": 4, "nbformat_minor": 5}))
        elif "html" in command:
            (output / "report.html").write_text('<nav><!-- REPORT_TOC_PLACEHOLDER --></nav><h2 id="results">Results</h2>')
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr("pbmc_pipeline.notebook.subprocess.run", run)
    result = render_notebook(template_path=template, output_dir=output, project_root=tmp_path,
                             environment={"REPORT_INPUT": "test-data"}, title="Test report")
    assert len(calls) == 3
    assert "--ExecutePreprocessor.timeout=-1" in calls[1]
    assert '<a href="#results">Results</a>' in result.read_text()
    assert json.loads((output / "executed.ipynb").read_text())["metadata"]["title"] == "Test report"
    assert dict(os.environ) == environment_before


def test_execution_failure_preserves_the_previous_html_and_cleans_isolated_caches(tmp_path, monkeypatch):
    template = tmp_path / "report.py"
    template.write_text("# %%\nraise ValueError('bad report input')\n")
    output = tmp_path / "output"
    output.mkdir()
    (output / "report.html").write_text("previous successful report")
    calls = []
    caches = []

    def run(command, **kwargs):
        calls.append(command)
        caches.append(Path(kwargs["env"]["JUPYTER_RUNTIME_DIR"]))
        assert caches[-1].is_dir()
        failed = "--execute" in command
        return subprocess.CompletedProcess(command, 1 if failed else 0,
                                           stdout="kernel output\n", stderr="bad report input\n")

    monkeypatch.setattr("pbmc_pipeline.notebook.subprocess.run", run)
    with pytest.raises(subprocess.CalledProcessError) as error:
        render_notebook(template_path=template, output_dir=output, project_root=tmp_path,
                        environment={}, title="Report", log_path=output / "render.log")
    assert error.value.stderr == "bad report input\n"
    assert len(calls) == 2  # An execution failure must stop before HTML export.
    assert (output / "report.html").read_text() == "previous successful report"
    assert "bad report input" in (output / "render.log").read_text()
    assert all(not path.exists() for path in caches)
