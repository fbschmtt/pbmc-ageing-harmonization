from html import unescape
from pathlib import Path

from scripts.render_report_index import render_report_index


def _write_report(path: Path, title: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"<html><head><title>{title}</title></head></html>", encoding="utf-8")


def test_report_index_links_published_reports_from_output_root(tmp_path: Path) -> None:
    _write_report(
        tmp_path / "harmonization/harmonization_qc/merged/blood/report.html",
        "Blood merged QC | PBMC",
    )
    _write_report(
        tmp_path / "harmonization/harmonization_qc/merged/brain/report.html",
        "Brain merged QC | PBMC",
    )
    _write_report(
        tmp_path / "harmonization/harmonization_qc/study_a/report.html",
        "Study A QC | PBMC",
    )
    _write_report(
        tmp_path / "harmonization/integration_benchmark/report.html",
        "Integration benchmark | PBMC",
    )
    _write_report(
        tmp_path / "harmonization/integration_benchmark/brain/report.html",
        "Brain integration benchmark | PBMC",
    )
    (tmp_path / "harmonization/integration_benchmark/executed.ipynb").touch()
    _write_report(tmp_path / "analysis/combined/trajectory/report.html", "Trajectory | PBMC")
    (tmp_path / "analysis/combined/trajectory/executed.ipynb").touch()
    _write_report(
        tmp_path / "analysis/blood/combined/trajectory/report.html", "Blood trajectory | PBMC"
    )
    _write_report(
        tmp_path / "analysis/brain/combined/trajectory/report.html", "Brain trajectory | PBMC"
    )
    _write_report(
        tmp_path / "analysis/per_type/blood-cd14-monocyte/analysis/report.html",
        "CD14 monocyte | PBMC",
    )
    _write_report(
        tmp_path / "analysis/per_type/blood-cd14-monocyte/differential_expression/report.html",
        "CD14 monocyte DE | PBMC",
    )
    _write_report(
        tmp_path / "analysis/per_type/blood-naive-cd4-t-cell/differential_expression/report.html",
        "Naive CD4 T cell | PBMC",
    )
    _write_report(
        tmp_path / "analysis/per_type/brain-astro/analysis/report.html",
        "Astro | Brain",
    )
    _write_report(
        tmp_path / "analysis/per_type/blood-cd14-monocyte/ageing_clock/report.html",
        "Age-clock comparison | PBMC",
    )
    _write_report(
        tmp_path / "analysis/per_type/blood-cd14-monocyte/ageing_clock/elastic_net/report.html",
        "Elastic net age clock | PBMC",
    )
    _write_report(
        tmp_path / "analysis/per_type/blood-cd14-monocyte/ageing_clock/equal_study_elastic_net/report.html",
        "Study-balanced age clock | PBMC",
    )
    (tmp_path / "analysis/per_type/blood-cd14-monocyte/ageing_clock/age_clock.json").write_text(
        '{"cell_type": "CD14 monocyte", "methods": ['
        '{"method": "elastic_net", "method_name": "Elastic net"}, '
        '{"method": "equal_study_elastic_net", '
        '"method_name": "Study-balanced elastic net"}]}',
        encoding="utf-8",
    )
    (tmp_path / "analysis/per_type/age-only-type/ageing_clock").mkdir(parents=True)
    (tmp_path / "analysis/per_type/age-only-type/ageing_clock/age_clock.json").write_text(
        '{"cell_type": "Age-only type", "methods": []}', encoding="utf-8"
    )
    _write_report(
        tmp_path / "analysis/per_type/age-only-type/ageing_clock/report.html",
        "Age-only comparison | PBMC",
    )
    (tmp_path / "analysis/per_type/cell_type_manifest_blood.json").write_text(
        '{"cell_types": [{"slug": "blood-cd14-monocyte"}]}',
        encoding="utf-8",
    )

    index_path = render_report_index(tmp_path)
    html = index_path.read_text(encoding="utf-8")

    assert index_path == tmp_path / "index.html"
    assert 'href="harmonization/harmonization_qc/merged/blood/report.html"' in html
    assert 'href="harmonization/harmonization_qc/merged/brain/report.html"' in html
    assert 'href="harmonization/harmonization_qc/study_a/report.html"' in html
    assert 'href="harmonization/integration_benchmark/report.html"' in html
    assert 'href="harmonization/integration_benchmark/brain/report.html"' in html
    assert 'href="analysis/combined/trajectory/report.html"' in html
    assert 'href="analysis/blood/combined/trajectory/report.html"' in html
    assert 'href="analysis/brain/combined/trajectory/report.html"' in html
    assert 'href="analysis/per_type/blood-cd14-monocyte/analysis/report.html"' in html
    assert 'href="analysis/per_type/brain-astro/analysis/report.html"' in html
    assert "Brain</h3>" in html
    assert "Brain single-cell integration benchmark" in html
    assert '<a href="#merged-analysis">Merged analysis</a>' in html
    assert '<a href="#single-cell-integration">Single-cell integration</a>' in html
    assert '<a href="#de-and-trajectories">DE and trajectories</a>' in html
    assert '<a href="#cell-types-brain">Brain</a>' in html
    assert 'href="analysis/per_type/blood-cd14-monocyte/differential_expression/report.html"' in html
    assert 'href="analysis/per_type/blood-naive-cd4-t-cell/differential_expression/report.html"' in html
    assert 'href="analysis/per_type/blood-cd14-monocyte/ageing_clock/report.html"' in html
    assert 'href="analysis/per_type/age-only-type/ageing_clock/report.html"' not in html
    assert 'href="analysis/per_type/blood-cd14-monocyte/ageing_clock/elastic_net/report.html"' in html
    assert (
        'href="analysis/per_type/blood-cd14-monocyte/ageing_clock/'
        'equal_study_elastic_net/report.html"' in html
    )
    assert "Per-cell-type analysis" in html
    assert "Generated " in html
    assert 'datetime="' in html
    assert "DE & abundance" in unescape(html)
    assert "Age clock" in html
    assert "Study-balanced elastic net" in unescape(html)
    assert "Age-only type" not in html
    assert "<code>age-only-type</code>" not in html
    assert (
        "<table><thead><tr><th>Cell type</th><th>Single-cell</th>"
        "<th>DE &amp; abundance</th>"
    ) in html
    assert "Integration benchmark report (HTML)" not in html
    assert "Open report" not in html
    assert ".ipynb" not in html
    assert "study_a" in html


def test_report_index_omits_failed_scopes_from_partial_trajectory_run(tmp_path: Path) -> None:
    import json

    _write_report(
        tmp_path / "analysis/combined/trajectory/report.html", "Old global trajectory | PBMC"
    )
    _write_report(
        tmp_path / "analysis/blood/combined/trajectory/report.html", "Old blood trajectory | PBMC"
    )
    _write_report(
        tmp_path / "analysis/brain/combined/trajectory/report.html", "Brain trajectory | PBMC"
    )
    (tmp_path / "analysis/trajectory_report_manifest.json").write_text(json.dumps({
        "status": "partial",
        "reports": [
            {"scope": "blood", "output": "analysis/blood/combined/trajectory", "status": "failed"},
            {"scope": "brain", "output": "analysis/brain/combined/trajectory", "status": "complete"},
            {"scope": "cross_tissue", "output": "analysis/combined/trajectory", "status": "failed"},
        ],
    }), encoding="utf-8")

    html = render_report_index(tmp_path).read_text(encoding="utf-8")

    assert 'href="analysis/brain/combined/trajectory/report.html"' in html
    assert 'href="analysis/blood/combined/trajectory/report.html"' not in html
    assert 'href="analysis/combined/trajectory/report.html"' not in html


def test_index_discovers_brain_de_reports_independently_of_blood_cell_manifest(tmp_path: Path) -> None:
    import json

    (tmp_path / "analysis/per_type/cell_type_manifest_blood.json").parent.mkdir(parents=True)
    (tmp_path / "analysis/per_type/cell_type_manifest_blood.json").write_text(
        json.dumps({"cell_types": [{"slug": "blood-cd14-monocyte", "cell_type": "CD14 monocyte"}]}),
        encoding="utf-8",
    )
    (tmp_path / "analysis/per_type/cell_type_manifest_brain.json").write_text(
        json.dumps({"tissue": "brain", "cell_types": [{"slug": "brain-astro", "cell_type": "Astro"}]}),
        encoding="utf-8",
    )
    brain_manifest = tmp_path / "analysis/brain/combined/differential_expression/differential_expression.json"
    brain_manifest.parent.mkdir(parents=True)
    brain_manifest.write_text(
        json.dumps({"cell_types": [{"slug": "astro", "cell_type": "Astro"}]}),
        encoding="utf-8",
    )
    brain_report = tmp_path / "analysis/per_type/brain-astro/differential_expression/report.html"
    _write_report(brain_report, "Astro DE | Brain")

    html = render_report_index(tmp_path).read_text(encoding="utf-8")

    assert '<h3 id="cell-types-brain">Brain</h3>' in html
    assert 'href="analysis/per_type/brain-astro/differential_expression/report.html"' in html
    assert 'scope="row">Astro</th>' in html
    assert "Astro pseudobulk differential expression" not in html
    assert "brain-astro" in html


def test_index_lists_shared_workflow_shards_in_selected_study(tmp_path):
    import json

    from scripts.render_report_index import render_report_index

    (tmp_path / 'run_manifest.json').write_text(json.dumps({
        'selected_studies': ['study'],
        'study_shards': [{'study': 'study', 'tissue': 'brain', 'shard': 'a', 'artifact_id': 'study__a'},
                         {'study': 'study', 'tissue': 'brain', 'shard': 'b', 'artifact_id': 'study__b'}],
    }))
    for part in ('study__a', 'study__b'):
        report = tmp_path / 'harmonization/harmonization_qc' / part / 'report.html'
        report.parent.mkdir(parents=True)
        report.write_text(f'<title>{part} | QC</title>')
    page = render_report_index(tmp_path).read_text()
    assert page.count('scope="row">study</th>') == 1
    assert "Brain" in page
    assert "Shard a" in page and "Shard b" in page
    assert page.index("Shard a") < page.index("Shard b")
    assert 'harmonization/harmonization_qc/study__a/report.html' in page
    assert 'harmonization/harmonization_qc/study__b/report.html' in page


def test_failed_single_cell_rerun_suppresses_stale_link_only(tmp_path):
    import json

    per_type = tmp_path / "analysis/per_type"
    slug = "blood-test-type"
    for folder in ("analysis", "differential_expression"):
        _write_report(per_type / slug / folder / "report.html", "Test type")
    _write_report(per_type / "brain-astro/analysis/report.html", "Astro")
    manifest = per_type / "cell_type_manifest_blood.json"
    cell = {"slug": slug, "cell_type": "Test type"}
    for stage in ("analysis", "report"):
        manifest.write_text(json.dumps({
            "tissue": "blood", "status": "partial", "cell_types": [],
            "failed_cell_types": [{**cell, "failed_stage": stage}],
        }))
        html = render_report_index(tmp_path).read_text()
        assert "Some cell-type reports were not produced" in html
        assert f"{slug}/analysis/report.html" not in html
        assert f"{slug}/differential_expression/report.html" in html
        assert "brain-astro/analysis/report.html" in html
    manifest.write_text(json.dumps({"tissue": "blood", "cell_types": [cell]}))
    assert f"{slug}/analysis/report.html" in render_report_index(tmp_path).read_text()
