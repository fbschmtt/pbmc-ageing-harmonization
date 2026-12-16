"""Render a small HTML index for the published analysis reports."""
from __future__ import annotations

import argparse
import json
import sys
from html import escape
from html.parser import HTMLParser
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from pbmc_pipeline.report_theme import render_report_header
from pbmc_pipeline.report_toc import populate_html_toc


class _TitleParser(HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.in_title = False
        self.parts: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag.lower() == "title":
            self.in_title = True

    def handle_endtag(self, tag: str) -> None:
        if tag.lower() == "title":
            self.in_title = False

    def handle_data(self, data: str) -> None:
        if self.in_title:
            self.parts.append(data)


def _report_title(path: Path) -> str:
    parser = _TitleParser()
    try:
        with path.open(encoding="utf-8", errors="replace") as report:
            parser.feed(report.read(16_384))
    except OSError:
        pass
    title = "".join(parser.parts).strip()
    if title:
        return title.split("|", maxsplit=1)[0].strip()
    return path.parent.parent.name.replace("-", " ").title()


def _read_json(path: Path) -> dict:
    try:
        document = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    return document if isinstance(document, dict) else {}


def render_report_index(
    outdir: Path,
    *,
    run_manifest_path: Path | None = None,
    studies_config_path: Path | None = None,
) -> Path:
    outdir = outdir.resolve()
    analysis_dir = outdir / "analysis"
    harmonization_dir = outdir / "harmonization"
    qc_root = harmonization_dir / "harmonization_qc"
    merged_qc_reports = sorted((qc_root / "merged").glob("*/report.html"))
    legacy_merged_qc_report = qc_root / "merged" / "report.html"
    if not merged_qc_reports and legacy_merged_qc_report.is_file():
        merged_qc_reports = [legacy_merged_qc_report]
    run_manifest = _read_json(run_manifest_path or outdir / "run_manifest.json")
    selected_studies = run_manifest.get("selected_studies")
    shard_records = {
        str(item["artifact_id"]): item
        for item in run_manifest.get("study_shards", [])
        if isinstance(item, dict) and item.get("artifact_id") and item.get("study")
    }
    studies_config_path = studies_config_path or Path(__file__).resolve().parents[1] / "config/studies.json"
    studies_config = _read_json(studies_config_path)
    pipeline_config = _read_json(Path(__file__).resolve().parents[1] / "config/pipeline.json")
    tissue_keys = sorted(pipeline_config.get("tissues", {}), key=len, reverse=True)

    def tissue_slug(tissue: str, slug: str) -> str:
        prefix = f"{tissue}-"
        return slug if slug.startswith(prefix) else f"{prefix}{slug}"

    def tissue_for_slug(slug: str) -> str:
        return next((tissue for tissue in tissue_keys if slug.startswith(f"{tissue}-")), "other")
    tissue_by_study = {
        str(study): str(record.get("tissue"))
        for study, record in studies_config.get("studies", {}).items()
        if isinstance(record, dict) and record.get("tissue")
    }
    tissue_by_study.update({
        str(item["study"]): str(item["tissue"])
        for item in shard_records.values()
        if item.get("tissue")
    })
    study_qc_reports = []
    for path in qc_root.glob("*/report.html"):
        artifact_id = path.parent.name
        if artifact_id == "merged":
            continue
        record = shard_records.get(artifact_id, {})
        study = str(record.get("study") or artifact_id)
        if selected_studies is not None and study not in selected_studies:
            continue
        study_qc_reports.append((path, study, record))
    study_qc_reports.sort(key=lambda row: (
        tissue_by_study.get(row[1], "other"), row[1], str(row[2].get("shard", "")),
    ))
    benchmark_dir = harmonization_dir / "integration_benchmark"
    benchmark_reports = sorted(
        benchmark_dir.glob("*/report.html"),
        key=lambda path: (path.parent.name, str(path)),
    )
    legacy_benchmark_report = benchmark_dir / "report.html"
    trajectory_dir = analysis_dir / "combined" / "trajectory"
    trajectory_report = trajectory_dir / "report.html"
    trajectory_manifest_path = analysis_dir / "trajectory_report_manifest.json"
    trajectory_manifest = _read_json(trajectory_manifest_path)
    if trajectory_manifest_path.is_file():
        successful_trajectory_reports = {
            str(record.get("output"))
            for record in trajectory_manifest.get("reports", [])
            if isinstance(record, dict) and record.get("status") == "complete" and record.get("output")
        }
        trajectory_report_is_current = (
            trajectory_report.parent.relative_to(outdir).as_posix() in successful_trajectory_reports
        )
        tissue_trajectory_reports = [
            (report.parents[2].name, report)
            for report in sorted(analysis_dir.glob("*/combined/trajectory/report.html"))
            if report.parent.relative_to(outdir).as_posix() in successful_trajectory_reports
        ]
    else:
        trajectory_report_is_current = True
        tissue_trajectory_reports = [
            (report.parents[2].name, report)
            for report in sorted(analysis_dir.glob("*/combined/trajectory/report.html"))
        ]
    per_type_root = analysis_dir / "per_type"
    cross_type_clock_report = per_type_root / "age_clock_cross_type" / "report.html"
    brain_clock_report = per_type_root / "brain_age_clock_cross_type" / "report.html"
    cell_type_manifests = sorted(per_type_root.glob("cell_type_manifest_*.json"))
    cell_type_documents = [
        (path, _read_json(path)) for path in cell_type_manifests if path.is_file()
    ]
    cell_type_manifest_exists = bool(cell_type_documents)
    failed_cell_types = []
    failed_single_cell = set()
    per_type_entries: dict[str, dict[str, str]] = {}

    def add_per_type_entry(slug: str, label: str | None, tissue: str) -> None:
        entry = per_type_entries.setdefault(slug, {"label": "", "tissue": tissue})
        if label and not entry["label"]:
            entry["label"] = label
        if tissue != "other":
            entry["tissue"] = tissue

    if cell_type_manifest_exists:
        for manifest_path, document in cell_type_documents:
            manifest_tissue = str(
                document.get("tissue") or manifest_path.stem.removeprefix("cell_type_manifest_")
            )
            for failed in document.get("failed_cell_types", []):
                if isinstance(failed, dict):
                    failed_cell_types.append(failed)
                    failed_single_cell.add((manifest_tissue, failed.get("slug")))
            for record in document.get("cell_types", []):
                if isinstance(record, dict) and record.get("slug"):
                    add_per_type_entry(
                        str(record["slug"]),
                        str(record["cell_type"]) if record.get("cell_type") else None,
                        manifest_tissue,
                    )

    de_manifests = [
        (analysis_dir / "combined" / "differential_expression" / "differential_expression.json", "blood"),
        (analysis_dir / "brain" / "combined" / "differential_expression" / "differential_expression.json", "brain"),
    ]
    existing_de_manifests = [(path, tissue) for path, tissue in de_manifests if path.is_file()]
    for path, tissue in existing_de_manifests:
        manifest = _read_json(path)
        for record in manifest.get("cell_types", []):
            if not isinstance(record, dict) or not record.get("slug"):
                continue
            slug = str(record["slug"])
            output_slug = tissue_slug(tissue, slug)
            add_per_type_entry(
                output_slug,
                str(record["cell_type"]) if record.get("cell_type") else None,
                tissue,
            )

    if not existing_de_manifests:
        # Standalone report targets may run without a DE manifest. Discover their
        # published report folders independently of the single-cell manifest.
        for report in per_type_root.glob("*/differential_expression/report.html"):
            slug = report.parent.parent.name
            tissue = tissue_for_slug(slug)
            add_per_type_entry(slug, None, tissue)

    for report in per_type_root.glob("*/analysis/report.html"):
        slug = report.parent.parent.name
        tissue = tissue_for_slug(slug)
        if (tissue, slug) not in failed_single_cell:
            add_per_type_entry(slug, None, tissue)
    if not cell_type_manifest_exists:
        for manifest_path in per_type_root.glob("*/ageing_clock/age_clock.json"):
            slug = manifest_path.parent.parent.name
            tissue = tissue_for_slug(slug)
            clock_manifest = _read_json(manifest_path)
            add_per_type_entry(
                slug,
                str(clock_manifest.get("cell_type")) if clock_manifest.get("cell_type") else None,
                tissue,
            )

    slugs = sorted(per_type_entries)

    def link(path: Path, label: str) -> str:
        relative = path.relative_to(outdir).as_posix()
        return f'<a href="{escape(relative, quote=True)}">{escape(label)}</a>'

    harmonization_links = []
    for report in merged_qc_reports:
        tissue = report.parent.name
        label = (
            "Merged harmonization QC report"
            if tissue == "merged"
            else f"{tissue.replace('_', ' ').title()} merged harmonization QC report"
        )
        harmonization_links.append(f"<li>{link(report, label)}</li>")
    study_qc_table = ""
    if study_qc_reports:
        grouped_reports: dict[tuple[str, str], list[tuple[Path, dict]]] = {}
        for report, study, record in study_qc_reports:
            tissue = tissue_by_study.get(study, "other")
            grouped_reports.setdefault((tissue, study), []).append((report, record))
        tissue_groups: dict[str, list[str]] = {}
        for (tissue, study), records in grouped_reports.items():
            report_links = []
            for report, record in records:
                shard = record.get("shard")
                label = f"Shard {shard}" if shard and shard != "single" else "QC report"
                report_links.append(link(report, label))
            separator = ' <span aria-hidden="true">·</span> '
            joined_report_links = separator.join(report_links)
            row = (
                "<tr>"
                f"<th scope=\"row\">{escape(study)}</th>"
                f"<td class=\"shard-reports\">{joined_report_links}</td>"
                "</tr>"
            )
            tissue_groups.setdefault(tissue, []).append(row)
        tissue_order = {"blood": 0, "brain": 1}
        sections = []
        for tissue in sorted(tissue_groups, key=lambda value: (tissue_order.get(value, 2), value)):
            label = {"blood": "Blood", "brain": "Brain"}.get(tissue, tissue.replace("_", " ").title())
            sections.append(
                f'<h4 id="study-qc-{escape(tissue, quote=True)}">{escape(label)}</h4>'
                "<table><thead><tr><th>Study</th><th>QC reports</th>"
                "</tr></thead><tbody>" + "".join(tissue_groups[tissue]) + "</tbody></table>"
            )
        study_qc_table = '<h3 id="per-study-qc">Per-study harmonization QC</h3>' + "".join(sections)
    if harmonization_links or study_qc_table:
        harmonization_content = (
            ("<ul>" + "".join(harmonization_links) + "</ul>" if harmonization_links else "")
            + study_qc_table
        )
    else:
        harmonization_content = "<p>No harmonization QC reports are published yet.</p>"

    integration_links = []
    trajectory_links = []
    clock_links = []
    if legacy_benchmark_report.is_file():
        integration_links.append(link(legacy_benchmark_report, "Single-cell integration benchmark"))
    for benchmark_report in benchmark_reports:
        tissue = benchmark_report.parent.name
        label = f"{tissue.replace('_', ' ').title()} single-cell integration benchmark"
        integration_links.append(link(benchmark_report, label))
    if trajectory_report_is_current and trajectory_report.is_file():
        trajectory_links.append(
            link(trajectory_report, "Global cross-tissue DE & trajectory analysis")
        )
    for tissue, report in tissue_trajectory_reports:
        if report.is_file():
            trajectory_links.append(
                link(report, f"{tissue.title()} within-tissue DE & trajectory analysis")
            )
    if cross_type_clock_report.is_file():
        clock_links.append(
            link(cross_type_clock_report, "Cross-cell-type transcriptomic clocks")
        )
    if brain_clock_report.is_file():
        clock_links.append(
            link(brain_clock_report, "Brain cross-cell-type transcriptomic clocks")
        )
    if integration_links or trajectory_links or clock_links:
        groups = [
            ("single-cell-integration", "Single-cell integration", integration_links),
            ("de-and-trajectories", "DE and trajectories", trajectory_links),
            ("cross-cell-type-clocks", "Cross-cell-type clocks", clock_links),
        ]
        merged_analysis_content = "".join(
            f'<h3 id="{anchor}">{heading}</h3><ul>'
            + "".join(f"<li>{item}</li>" for item in links) + "</ul>"
            for anchor, heading, links in groups if links
        )
    else:
        merged_analysis_content = "<p>No merged-analysis reports are published yet.</p>"

    if slugs:
        tissue_rows: dict[str, list[str]] = {}
        for slug in slugs:
            entry = per_type_entries[slug]
            residual_report = per_type_root / slug / "analysis" / "report.html"
            # DE or clock entries can keep this row visible after a failed rerun.
            has_single_cell = (entry["tissue"], slug) not in failed_single_cell and residual_report.is_file()
            de_report = per_type_root / slug / "differential_expression" / "report.html"
            clock_root = per_type_root / slug / "ageing_clock"
            clock_manifest = _read_json(clock_root / "age_clock.json")
            clock_comparison = clock_root / "report.html"
            clock_method_reports = []
            for method in clock_manifest.get("methods", []):
                if not isinstance(method, dict) or not method.get("method"):
                    continue
                method_report = clock_root / str(method["method"]) / "report.html"
                if method_report.is_file():
                    label = str(method.get("method_name") or method["method"])
                    clock_method_reports.append(link(method_report, label))
            clock_links = []
            if clock_comparison.is_file():
                clock_links.append(link(clock_comparison, "Comparison"))
            clock_links.extend(clock_method_reports)
            report = residual_report if has_single_cell else (de_report if de_report.is_file() else None)
            cell_type = str(
                entry.get("label")
                or clock_manifest.get("cell_type")
                or (_report_title(report) if report is not None else slug.replace("-", " ").title())
            )
            row = (
                "<tr>"
                f"<th scope=\"row\">{escape(cell_type)}</th>"
                f"<td>{link(residual_report, 'Single-cell') if has_single_cell else '—'}</td>"
                f"<td>{link(de_report, 'DE & abundance') if de_report.is_file() else '—'}</td>"
                f"<td>{' · '.join(clock_links) if clock_links else '—'}</td>"
                f"<td><code>{escape(slug)}</code></td>"
                "</tr>"
            )
            tissue_rows.setdefault(entry.get("tissue", "other"), []).append(row)
        tissue_order = {"blood": 0, "brain": 1}
        sections = []
        for tissue in sorted(tissue_rows, key=lambda value: (tissue_order.get(value, 2), value)):
            label = {"blood": "Blood", "brain": "Brain"}.get(
                tissue, tissue.replace("_", " ").title()
            )
            sections.append(
                f'<h3 id="cell-types-{escape(tissue, quote=True)}">{escape(label)}</h3>'
                "<table><thead><tr><th>Cell type</th><th>Single-cell</th>"
                "<th>DE &amp; abundance</th><th>Age clock</th><th>Output folder</th>"
                "</tr></thead><tbody>"
                + "".join(tissue_rows[tissue])
                + "</tbody></table>"
            )
        per_type_content = "".join(sections)
    else:
        per_type_content = "<p>No per-cell-type reports are published yet.</p>"
    if failed_cell_types:
        failed_labels = ", ".join(
            escape(str(record.get("cell_type") or record.get("slug") or "unknown"))
            for record in failed_cell_types
            if isinstance(record, dict)
        )
        per_type_content += (
            "<p><strong>Some cell-type reports were not produced:</strong> "
            f"{failed_labels}. See the tissue-specific cell-type manifest in "
            "<code>analysis/per_type/cell_type_manifest_*.json</code> "
            "for the failed stage of each type and the Nextflow log for error details.</p>"
        )

    header = render_report_header(
        title="Human tissue ageing analysis reports", eyebrow="Ageing harmonization",
        subtitle="Reports published under this output directory.", metrics=[],
    )
    html = """<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>Human tissue ageing analysis reports</title>
  <style>
    :root { color-scheme: light; font: 16px/1.5 system-ui, sans-serif; }
    body { color: #183044; }
    h1, h2 { color: #075b78; }
    section { margin: 2rem 0; }
    table { width: 100%; border-collapse: collapse; }
    th, td { padding: .65rem .8rem; border-bottom: 1px solid #d8e1e8; text-align: left; }
    thead { background: #eef5f8; }
    .shard-reports a { display: inline-block; margin: .15rem .35rem .15rem 0; }
    a { color: #075baf; }
    code { color: #475569; }
  </style>
</head>
<body class="jp-Notebook">
<main>
  __REPORT_HEADER__
  <p>Links are relative to this file and point to reports published under this output directory.</p>
  <section>
    <h2 id="harmonization-and-merge">Harmonization and merge</h2>
    __HARMONIZATION_REPORTS__
  </section>
  <section>
    <h2 id="merged-analysis">Merged analysis</h2>
    __MERGED_ANALYSIS_REPORTS__
  </section>
  <section>
    <h2 id="per-cell-type-analysis">Per-cell-type analysis</h2>
    __CELL_TYPE_REPORTS__
  </section>
</main>
</body>
</html>
""".replace("__REPORT_HEADER__", header).replace(
        "__HARMONIZATION_REPORTS__", harmonization_content
    ).replace(
        "__MERGED_ANALYSIS_REPORTS__", merged_analysis_content
    ).replace(
        "__CELL_TYPE_REPORTS__", per_type_content
    )
    index_path = outdir / "index.html"
    outdir.mkdir(parents=True, exist_ok=True)
    index_path.write_text(html, encoding="utf-8")
    populate_html_toc(index_path)
    return index_path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=Path("output"))
    parser.add_argument("--run-manifest", type=Path)
    parser.add_argument("--studies-config", type=Path)
    args = parser.parse_args()
    print(render_report_index(
        args.outdir.resolve(),
        run_manifest_path=args.run_manifest,
        studies_config_path=args.studies_config,
    ))


if __name__ == "__main__":
    main()
