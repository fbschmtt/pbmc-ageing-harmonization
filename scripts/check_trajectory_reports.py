"""Validate the synthetic tissue and cross-tissue trajectory report outputs."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def check_reports(
    outdir: Path,
    *,
    expected_scopes: tuple[str, ...] | None = None,
    config_path: Path | None = None,
) -> None:
    if expected_scopes is None:
        if config_path is None:
            config_path = Path(__file__).resolve().parents[1] / "config/pipeline.json"
        pipeline = json.loads(config_path.read_text())
        tissues = tuple(pipeline.get("tissues", {}))
        expected_scopes = (*tissues, "cross_tissue") if len(tissues) > 1 else tissues
    analysis_dir = outdir / "analysis"
    manifest_path = analysis_dir / "trajectory_report_manifest.json"
    if not manifest_path.is_file():
        raise ValueError(f"Missing trajectory report manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text())
    if manifest.get("status") != "complete":
        raise ValueError(f"Trajectory reports are not complete: {manifest.get('status')!r}")
    records = manifest.get("reports", [])
    scopes = [record.get("scope") for record in records]
    if sorted(scopes) != sorted(expected_scopes):
        raise ValueError(f"Trajectory report scopes differ: expected={sorted(expected_scopes)}, found={sorted(scopes)}")
    for record in records:
        scope = record["scope"]
        if record.get("status") != "complete":
            raise ValueError(f"Trajectory report failed for {scope}: {record}")
        report_dir = outdir / record["output"]
        report_path = report_dir / record.get("report", "report.html")
        if not report_path.is_file():
            raise ValueError(f"Missing {scope} trajectory report: {report_path}")
        metadata_path = report_dir / "analysis_metadata.json"
        if not metadata_path.is_file():
            raise ValueError(f"Missing {scope} trajectory analysis metadata: {metadata_path}")
        metadata = json.loads(metadata_path.read_text())
        if metadata.get("tissue_scope") != scope:
            raise ValueError(
                f"Trajectory metadata scope differs for {scope}: "
                f"{metadata.get('tissue_scope')!r}"
            )
        support = metadata.get("cell_type_support", [])
        if not support:
            raise ValueError(f"Trajectory report has no cell-type fit support for {scope}")
        if scope == "cross_tissue":
            represented_tissues = {
                str(record.get("cell_type", "")).partition("::")[0]
                for record in support
                if "::" in str(record.get("cell_type", ""))
            }
            required_tissues = set(expected_scopes) - {"cross_tissue"}
            if not required_tissues.issubset(represented_tissues):
                raise ValueError(
                    "Global trajectory report does not include every configured tissue: "
                    f"expected={sorted(required_tissues)}, found={sorted(represented_tissues)}"
                )
            if not metadata.get("n_cross_cell_type_trajectories"):
                raise ValueError("Global trajectory report contains no cross-cell-type trajectories")
    print(f"Trajectory report check passed: {', '.join(sorted(expected_scopes))}.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    check_reports(args.outdir)


if __name__ == "__main__":
    main()
