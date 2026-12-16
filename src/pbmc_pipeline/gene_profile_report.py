"""Execute and render the focused gene-profile notebook report."""
from __future__ import annotations

import colorsys
import hashlib
import json
import math
from pathlib import Path

import pandas as pd

from .notebook import render_notebook


def trajectory_summary_table(rows: pd.DataFrame) -> pd.DataFrame:
    """Sort per-tissue, per-type omnibus results before display formatting."""
    table = rows[["tissue", "cell_type", "omnibus_padj"]].drop_duplicates(["tissue", "cell_type"]).copy()
    table["omnibus_padj"] = pd.to_numeric(table["omnibus_padj"], errors="coerce")
    return table.sort_values("omnibus_padj", kind="stable", na_position="last")


def trajectory_appearance(rows: pd.DataFrame) -> dict[tuple[str, str], tuple[str, str]]:
    """Match frontend hierarchy colors, resolving identical colors within a plot."""
    local_config = Path(__file__).resolve().parents[2] / "config/frontend.json"
    config_path = local_config if local_config.is_file() else Path("/opt/pbmc-pipeline/config/frontend.json")
    hierarchy = json.loads(config_path.read_text())

    def leaves(node):
        if not node.get("children"):
            return [node]
        return [leaf for child in node["children"] for leaf in leaves(child)]

    def matches(label, rule):
        return (label in rule.get("exact", [])
                or any(label.startswith(prefix) for prefix in rule.get("prefixes", []))
                or any(part in label for part in rule.get("includes", [])))

    used = set()
    result = {}
    identities = rows[["tissue", "cell_type"]].drop_duplicates().sort_values(["tissue", "cell_type"])
    for tissue, label in identities.itertuples(index=False, name=None):
        node = hierarchy.get("pbmc" if tissue == "blood" else tissue, {})
        base = next((leaf.get("color") for leaf in leaves(node)
                     if matches(label, leaf.get("match", {})) and leaf.get("color")), None)
        if base is None:
            hue = int.from_bytes(hashlib.sha256(f"{tissue}:{label}".encode()).digest()[:4], "big") / 2**32
            base = "#" + "".join(f"{round(channel * 255):02x}" for channel in colorsys.hsv_to_rgb(hue, .62, .78))
        value = 0
        encoded = label.encode("utf-16-le")
        for index in range(0, len(encoded), 2):
            value = (value * 31 + int.from_bytes(encoded[index:index + 2], "little")) & 0xFFFFFFFF
        shade = value % 9 - 4
        for offset in range(1000):
            adjustment = shade * .045 if offset == 0 else ((offset + 1) // 2) * .045 * (1 if offset % 2 else -1)
            weight = min(abs(adjustment), .99)
            target = 255 if adjustment > 0 else 0
            color = "#" + "".join(
                f"{math.floor(int(base[i:i + 2], 16) * (1 - weight) + target * weight + .5):02x}"
                for i in (1, 3, 5)
            )
            if color not in used:
                break
        used.add(color)
        result[(tissue, label)] = (color, {"brain": "s", "blood": "o", "pbmc": "o"}.get(tissue, "D"))
    return result


def study_plot_bins(*label_sets: pd.Series) -> pd.DataFrame:
    """Return ordered age bins, including bins with negative starting ages."""
    bins = pd.concat(label_sets, ignore_index=True).dropna().astype(str)
    bins = bins.loc[bins.str.fullmatch(r"-?\d+--?\d+")].drop_duplicates()
    table = pd.DataFrame({"age_bin": bins})
    table["age_bin_start"] = table["age_bin"].str.extract(r"^(-?\d+)-")[0].astype(int)
    return table.sort_values("age_bin_start", kind="stable")


def format_model_results(table, *, digits: int = 4):
    """Round coefficient output and preserve small p-values in scientific notation."""
    formatted = table.copy()
    numeric = formatted.select_dtypes(include=["number"]).columns
    significance_columns = ["p_value", "pvalue", "padj", "omnibus_padj"]
    formatted[numeric.difference(significance_columns)] = formatted[
        numeric.difference(significance_columns)
    ].round(digits)
    for column in significance_columns:
        if column in formatted:
            formatted[column] = pd.to_numeric(
                formatted[column], errors="coerce"
            ).map(lambda value: f"{value:.2e}" if pd.notna(value) else "—")
    return formatted


def generate_gene_profile_report(
    *, profile_dir: Path, template_path: Path, project_root: Path,
) -> Path:
    """Render fitted gene-profile artifacts and build their heading-based TOC."""
    import json

    summary_path = profile_dir / "fit_summary.json"
    if not summary_path.is_file():
        raise FileNotFoundError(summary_path)
    summary = json.loads(summary_path.read_text())
    return render_notebook(
        template_path=template_path, output_dir=profile_dir, project_root=project_root,
        environment={"GENE_PROFILE_DIR": str(profile_dir.resolve())},
        title=f"{summary['gene']} · {summary['cell_type']} | Ageing harmonization",
        log_path=profile_dir / "report_render.log", minimum_heading_level=1,
    )
