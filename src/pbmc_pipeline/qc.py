from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

from .logging_utils import configure_logging
from .notebook import render_notebook
from .qc_expression import prepare_xist_sample_expression

LOGGER = logging.getLogger(__name__)


def generate_qc_report(
    *, root: Path, input_path: Path, run_report_path: Path, output_dir: Path,
    study: str, template_path: Path | None = None,
) -> Path:
    """Execute the QC template and return the generated HTML path."""
    for path in (input_path, run_report_path):
        if not path.is_file():
            raise FileNotFoundError(path)
    tissue = json.loads(run_report_path.read_text()).get("tissue")
    tissue_label = str(tissue).replace("_", " ").title() if tissue else "Study"
    output_dir.mkdir(parents=True, exist_ok=True)
    try:
        xist, xist_reason = prepare_xist_sample_expression(input_path)
        xist.to_csv(output_dir / "xist_sample_expression.csv", index=False)
    except Exception:
        LOGGER.exception("Could not prepare XIST sample expression for %s", study)
        xist_reason = "The XIST sample-expression diagnostic could not be prepared."
        (output_dir / "xist_sample_expression.csv").write_text("sample,sex,n_cells,xist_counts,total_counts,xist_log2_cpm\n")
    (output_dir / "xist_sample_expression.json").write_text(json.dumps({"reason": xist_reason}) + "\n")
    return render_notebook(
        template_path=template_path or root / "reports/qc_report.py",
        output_dir=output_dir, project_root=root,
        environment={"QC_INPUT_H5AD": str(input_path.resolve()),
                     "QC_RUN_REPORT": str(run_report_path.resolve()), "QC_STUDY": study,
                     "QC_ASSET_DIR": str(output_dir.resolve())},
        title=f"{study} QC | {tissue_label} ageing",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate an executed HTML QC report")
    parser.add_argument("--project-root", type=Path, default=Path.cwd())
    parser.add_argument("--input", type=Path, required=True, help="Harmonized H5AD")
    parser.add_argument("--run-report", type=Path, required=True, help="Harmonization JSON report")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--study", required=True)
    parser.add_argument("--template", type=Path, help="Override the QC report template")
    parser.add_argument(
        "--log-level", choices=("DEBUG", "INFO", "WARNING", "ERROR"), default="INFO",
        help="Progress-log severity written to standard error (default: INFO)",
    )
    args = parser.parse_args()
    configure_logging(args.log_level)
    root = args.project_root.resolve()
    html = generate_qc_report(
        root=root,
        input_path=args.input,
        run_report_path=args.run_report,
        output_dir=args.output_dir,
        study=args.study,
        template_path=args.template,
    )
    print(html)


if __name__ == "__main__":
    main()
