"""Validate the two-tissue benchmark fan-out using Nextflow process stubs."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    root = args.outdir / "harmonization" / "integration_benchmark"
    for tissue in ("blood", "brain"):
        directory = root / tissue
        report_path = directory / "integration_benchmark.json"
        required = (report_path, directory / "integration_benchmark.h5ad", directory / "report.html",
                    directory / "executed.ipynb")
        if not all(path.is_file() for path in required):
            raise SystemExit(f"Stub benchmark outputs are incomplete for {tissue}: {directory}")
        report = json.loads(report_path.read_text())
        if report.get("status") != "complete" or report.get("tissue") != tissue:
            raise SystemExit(f"Stub benchmark did not complete for {tissue}: {report}")
        methods = report.get("methods", [])
        if len(methods) != 3 or any(method.get("tissue") != tissue for method in methods):
            raise SystemExit(f"Stub benchmark methods are missing or assigned to the wrong tissue: {report}")
    print("Validated blood and brain integration benchmark dispatch through shared Nextflow processes")


if __name__ == "__main__":
    main()
