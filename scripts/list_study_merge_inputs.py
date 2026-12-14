"""Print existing tissue merge paths for a selected study set."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def study_merge_inputs(
    outdir: Path,
    studies: str,
    *,
    artifact: str = "pseudobulk",
    project_root: Path | None = None,
) -> list[Path]:
    root = Path(project_root) if project_root is not None else Path(__file__).resolve().parents[1]
    pipeline = json.loads((root / "config/pipeline.json").read_text())
    registry = json.loads((root / pipeline["studies_config"]).read_text())
    configured = registry["studies"]
    requested_text = studies.strip()
    requested = sorted(configured) if requested_text == "all" else [
        value.strip() for value in studies.split(",") if value.strip()
    ]
    unknown = sorted(set(requested) - set(configured))
    if unknown:
        raise ValueError(f"Unknown studies: {unknown}; configured: {sorted(configured)}")
    if not requested:
        raise ValueError("Study selection is empty")
    tissues = sorted({str(configured[study]["tissue"]) for study in requested})
    suffix = f"{artifact}_merged.h5ad"
    merged_root = outdir / "harmonization" / "merged"
    paths = []
    for tissue in tissues:
        specification = pipeline["tissues"][tissue]
        prefix = specification.get("merge_artifact_prefix", f"{tissue}_")
        path = merged_root / f"{prefix}{suffix}"
        if path.is_file():
            paths.append(path)
    return paths


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=Path("output"))
    parser.add_argument("--studies", default="all")
    parser.add_argument("--artifact", choices=("pseudobulk", "single_cell"), default="pseudobulk")
    args = parser.parse_args()
    for path in study_merge_inputs(args.outdir, args.studies, artifact=args.artifact):
        print(path)


if __name__ == "__main__":
    main()
