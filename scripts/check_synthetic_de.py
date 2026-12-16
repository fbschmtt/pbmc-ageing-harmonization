"""Assert the synthetic DE workflow produced usable model and report outputs."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from pbmc_pipeline.de_diagnostics import copy_diagnostics, validate_diagnostic_sources
from pbmc_pipeline.trajectory_analysis import residual_leiden_label_column

ROOT = Path(__file__).resolve().parents[1]

def _load_fixture(
    outdir: Path,
    *,
    tissue: str = "blood",
) -> tuple[
    list[str], dict[str, list[str]], dict[str, list[str]], int,
    dict[str, list[float]], dict[str, list[str]],
]:
    tissue_root = Path("analysis") if tissue == "blood" else Path("analysis") / tissue
    fixture_path = outdir / tissue_root / "combined" / "synthetic_de" / "pseudobulk_merged.h5ad"
    if not fixture_path.is_file():
        raise SystemExit(f"Missing generated synthetic fixture: {fixture_path}")
    fixture = ad.read_h5ad(fixture_path, backed="r")
    metadata = fixture.uns["synthetic_test_data"]
    expected_genes = {
        covariate: metadata.get(f"expected_{covariate}_associated_genes")
        for covariate in (
            "age", "sex", "bmi", "cmv", "smoking_status", "age_trajectory"
        )
    }
    if any(genes is None or len(genes) == 0 for genes in expected_genes.values()):
        raise SystemExit(f"Fixture does not declare planted covariate markers: {fixture_path}")
    covariate_studies = metadata.get("expected_covariate_studies")
    if not covariate_studies:
        raise SystemExit(f"Fixture does not declare expected covariate study coverage: {fixture_path}")
    cell_types = sorted(fixture.obs["harmonized_celltype"].astype(str).unique())
    adult_samples_per_study = int(metadata["adult_samples_per_study"])
    trajectory_profiles = metadata.get("expected_age_trajectory_profiles")
    if not trajectory_profiles:
        raise SystemExit(f"Fixture does not declare planted trajectory profiles: {fixture_path}")
    per_study_age_genes = metadata.get("expected_per_study_age_associated_genes")
    if not per_study_age_genes:
        raise SystemExit(f"Fixture does not declare planted per-study age markers: {fixture_path}")
    fixture.file.close()
    return (
        cell_types,
        {key: list(value) for key, value in expected_genes.items()},
        {key: list(value) for key, value in covariate_studies.items()},
        adult_samples_per_study,
        {gene: list(profile) for gene, profile in trajectory_profiles.items()},
        {study: list(genes) for study, genes in per_study_age_genes.items()},
    )


def check_results(outdir: Path) -> None:
    (
        cell_types, expected_genes, covariate_studies, adult_samples_per_study,
        trajectory_profiles, per_study_age_genes,
    ) = _load_fixture(outdir)
    de_dir = outdir / "analysis" / "combined" / "differential_expression"
    manifest_path = de_dir / "differential_expression.json"
    if not manifest_path.is_file():
        raise SystemExit(f"Missing DE manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text())
    if manifest.get("status") != "complete":
        raise SystemExit(f"Expected complete synthetic DE run; got {manifest.get('status')!r}")
    expected_per_cell_type = 3 + 1 + 1 + len(covariate_studies) + 1
    expected_completed = expected_per_cell_type * len(cell_types)
    if manifest.get("models_completed") != expected_completed or manifest.get("models_failed") != 0:
        raise SystemExit(
            f"Expected {expected_completed} completed fits and zero failed fits; got "
            f"{manifest.get('models_completed')} completed, {manifest.get('models_failed')} failed"
        )
    if not manifest.get("synthetic_test_data") or manifest.get("test_mode"):
        raise SystemExit("Expected synthetic labeling with production inclusion filters enabled")
    if not manifest.get("sample_inclusion_applied", {}).get("minimum_cells_filter_enabled"):
        raise SystemExit("The synthetic run did not apply the configured minimum-cell filter")

    records = {record["cell_type"]: record for record in manifest.get("cell_types", [])}
    if len(cell_types) != 2 or len(records) != len(cell_types):
        raise SystemExit("Expected exactly two synthetic cell types in the DE manifest")
    for cell_type in cell_types:
        record = records.get(cell_type)
        if record is None:
            raise SystemExit(f"Missing DE manifest record for {cell_type!r}")
        models = record.get("models", [])
        completed = [model for model in models if model.get("status") == "complete"]
        if len(completed) != expected_per_cell_type or any(
            model.get("status") == "failed" for model in models
        ):
            raise SystemExit(
                f"Expected {expected_per_cell_type} completed and zero failed models for {cell_type!r}; "
                f"got {len(completed)} complete, "
                f"{sum(model.get('status') == 'failed' for model in models)} failed"
            )
        if any("log10_total_counts" not in model.get("design", "") for model in completed):
            raise SystemExit(
                f"A completed DE fit for {cell_type!r} omitted the log10_total_counts adjustment"
            )
        merged = next((model for model in models if model.get("model") == "merged"), None)
        if merged is None or not merged.get("results"):
            raise SystemExit(f"Missing merged-model result for {cell_type!r}")
        if "log10_total_counts" not in merged.get("results_by_covariate", {}):
            raise SystemExit(f"Missing combined depth coefficient for {cell_type!r}")
        developmental = next(
            (model for model in models
             if model.get("purpose") == "developmental_adult_effect_comparison"), None,
        )
        if developmental is None or developmental.get("status") != "complete":
            raise SystemExit(f"Missing developmental age fit for {cell_type!r}")
        developmental_results_by_covariate = developmental.get(
            "results_by_covariate", {}
        )
        for covariate in ("adult_age", "juvenile_age"):
            relative_path = developmental_results_by_covariate.get(covariate)
            if not relative_path:
                raise SystemExit(
                    f"Developmental age fit lacks its {covariate!r} contrast"
                )
            developmental_path = de_dir / relative_path
            if not developmental_path.is_file():
                raise SystemExit(
                    f"Missing developmental {covariate} results: {developmental_path}"
                )
            with developmental_path.open(newline="") as handle:
                developmental_results = list(csv.DictReader(handle))
            if (
                not developmental_results
                or "log2FoldChange" not in developmental_results[0]
            ):
                raise SystemExit(
                    f"Developmental {covariate} result lacks age effects: "
                    f"{developmental_path}"
                )
        depth_path = de_dir / merged["results_by_covariate"]["log10_total_counts"]
        if not depth_path.is_file():
            raise SystemExit(f"Missing combined depth results: {depth_path}")
        result_path = de_dir / merged["results"]
        with result_path.open(newline="") as handle:
            results = {row["gene"]: row for row in csv.DictReader(handle)}
        for gene in expected_genes["age"]:
            row = results.get(gene)
            if row is None or not row.get("padj"):
                raise SystemExit(f"Missing planted marker {gene!r} in {result_path}")
            if float(row["padj"]) >= 0.05:
                raise SystemExit(f"Planted marker {gene!r} is not significant in {result_path}")
        for study, genes in per_study_age_genes.items():
            per_study_model = next(
                (model for model in models
                 if model.get("model") == "per_study" and model.get("study") == study),
                None,
            )
            if per_study_model is None or "age" not in per_study_model.get(
                "results_by_covariate", {}
            ):
                raise SystemExit(
                    f"Missing per-study age result for planted marker study {study!r}"
                )
            per_study_path = de_dir / per_study_model["results_by_covariate"]["age"]
            with per_study_path.open(newline="") as handle:
                per_study_results = {row["gene"]: row for row in csv.DictReader(handle)}
            for gene in genes:
                row = per_study_results.get(gene)
                if row is None or not row.get("padj") or float(row["padj"]) >= 0.05:
                    raise SystemExit(
                        f"Planted per-study age marker {gene!r} is not significant in "
                        f"{per_study_path}"
                    )
        sex_path = de_dir / merged["results_by_covariate"]["sex"]
        with sex_path.open(newline="") as handle:
            sex_results = {row["gene"]: row for row in csv.DictReader(handle)}
        for gene in expected_genes["sex"]:
            row = sex_results.get(gene)
            if row is None or not row.get("padj") or float(row["padj"]) >= 0.05:
                raise SystemExit(f"Planted sex marker {gene!r} is not significant in {sex_path}")

        for covariate, studies in covariate_studies.items():
            combined = next(
                (model for model in models
                 if model.get("model") == "combined" and covariate in model.get("covariates", [])),
                None,
            )
            if combined is None or combined.get("status") != "complete":
                raise SystemExit(f"Missing completed combined {covariate} fit for {cell_type!r}")
            if combined.get("studies") != studies:
                raise SystemExit(
                    f"Combined {covariate} fit for {cell_type!r} used "
                    f"{combined.get('studies')}, expected {studies}"
                )
            if covariate == "cmv" and combined.get("design") != (
                "~ study_site + age + sex + log10_total_counts + cmv"
            ):
                raise SystemExit(
                    f"Single-study CMV fit for {cell_type!r} omitted its varying site term: "
                    f"{combined.get('design')}"
                )
            expected_n = adult_samples_per_study
            if set(combined.get("study_sample_counts", {}).values()) != {expected_n}:
                raise SystemExit(
                    f"Combined {covariate} fit for {cell_type!r} did not select the "
                    f"expected {expected_n} complete cases per study"
                )
            covariate_path = de_dir / combined["results_by_covariate"][covariate]
            with covariate_path.open(newline="") as handle:
                covariate_results = {row["gene"]: row for row in csv.DictReader(handle)}
            for gene in expected_genes[covariate]:
                row = covariate_results.get(gene)
                if row is None or not row.get("padj") or float(row["padj"]) >= 0.05:
                    raise SystemExit(
                        f"Planted {covariate} marker {gene!r} is not significant in "
                        f"{covariate_path}"
                    )

            per_study_results = [
                model for model in models
                if model.get("model") == "per_study" and covariate in model.get("covariates", [])
            ]
            completed_studies = sorted(
                model.get("study") for model in per_study_results
                if model.get("status") == "complete"
            )
            if completed_studies != studies:
                raise SystemExit(
                    f"Per-study {covariate} fits for {cell_type!r} used "
                    f"{completed_studies}, expected {studies}"
                )

        trajectory_model = next(
            (model for model in models if model.get("purpose") == "age_trajectory"), None
        )
        if trajectory_model is None or trajectory_model.get("status") != "complete":
            raise SystemExit(f"Missing completed age-trajectory fit for {cell_type!r}")
        trajectory_path = de_dir / trajectory_model["results_by_covariate"]["age_bin"]
        with trajectory_path.open(newline="") as handle:
            trajectory_rows = list(csv.DictReader(handle))
        trajectory_genes = {
            row["gene"] for row in trajectory_rows
            if row.get("omnibus_padj") and float(row["omnibus_padj"]) < 0.05
        }
        for gene in expected_genes["age_trajectory"]:
            if gene not in trajectory_genes:
                raise SystemExit(
                    f"Planted non-linear age marker {gene!r} is not omnibus-significant "
                    f"in {trajectory_path}"
                )
        for gene in expected_genes["age_trajectory"]:
            rows = [row for row in trajectory_rows if row["gene"] == gene]
            if not rows or len({row["age_bin"] for row in rows}) != len(
                trajectory_model.get("retained_bins", [])
            ):
                raise SystemExit(f"Age trajectory for {gene!r} is missing retained bins")
            reference = next(row for row in rows if row["age_bin"] == "20-30")
            if float(reference["trajectory_scaled"]) != 0.0:
                raise SystemExit(f"Age trajectory for {gene!r} is not zero at 20–30")
            profile = np.asarray(trajectory_profiles[gene], dtype=float)
            retained_indices = [
                (int(age_bin.split("-", maxsplit=1)[0])
                 - int(trajectory_model["reference_bin"].split("-", maxsplit=1)[0]))
                // int(trajectory_model["bin_width_years"])
                for age_bin in trajectory_model.get("retained_bins", [])
            ]
            profile = profile[retained_indices]
            expected_shape = np.log2(profile / profile[0])
            differences = np.diff(expected_shape)
            direction_changes = np.count_nonzero(
                np.sign(differences[1:]) != np.sign(differences[:-1])
            )
            if direction_changes < 2:
                raise SystemExit(
                    f"Planted trajectory for {gene!r} must contain multiple direction changes"
                )
            ordered_rows = sorted(rows, key=lambda row: int(row["age_bin"].split("-")[0]))
            observed_shape = np.asarray(
                [float(row["trajectory_scaled"]) for row in ordered_rows], dtype=float
            )
            expected_shape = expected_shape / np.std(expected_shape, ddof=0)
            shape_correlation = float(np.corrcoef(expected_shape, observed_shape)[0, 1])
            if not np.isfinite(shape_correlation) or shape_correlation < 0.75:
                raise SystemExit(
                    f"Fitted shape for {gene!r} does not recover its planted non-linear "
                    f"trajectory (correlation={shape_correlation:.3f})"
                )
        per_study_models = [model for model in models if model.get("model") == "per_study"]
        expected_optional_by_study = {
            study: sorted(
                covariate for covariate, studies in covariate_studies.items() if study in studies
            )
            for study in sorted({
                study for studies in covariate_studies.values() for study in studies
            } | {"synthetic_study_b"})
        }
        for study, optional_covariates in expected_optional_by_study.items():
            matching = [model for model in per_study_models if model.get("study") == study]
            if len(matching) != 1 or matching[0].get("status") != "complete":
                raise SystemExit(
                    f"Expected one completed maximal per-study model for {study!r}, got {matching}"
                )
            expected_covariates = ["age", "sex", "log10_total_counts", *optional_covariates]
            if matching[0].get("covariates") != expected_covariates:
                raise SystemExit(
                    f"Per-study model for {study!r} used {matching[0].get('covariates')}, "
                    f"expected {expected_covariates}"
                )
    print(
        "Synthetic DE check passed: age, sex, BMI, CMV, and smoking markers were detected; "
        "covariate study selection, complete-case counts, and single-study CMV fit matched."
    )


def check_alzheimer_results(outdir: Path) -> None:
    """Require the synthetic brain AD contrast to fit and recover its planted effect."""
    cell_types, _, _, _, _, _ = _load_fixture(outdir, tissue="brain")
    fixture_path = (
        outdir / "analysis" / "brain" / "combined" / "synthetic_de"
        / "pseudobulk_merged.h5ad"
    )
    fixture = ad.read_h5ad(fixture_path, backed="r")
    expected_genes = fixture.uns["synthetic_test_data"].get(
        "expected_alzheimer_associated_genes", []
    )
    fixture.file.close()
    if not expected_genes:
        raise SystemExit("Synthetic brain fixture has no planted Alzheimer marker")

    de_dir = outdir / "analysis" / "brain" / "combined" / "differential_expression"
    manifest_path = de_dir / "differential_expression.json"
    if not manifest_path.is_file():
        raise SystemExit(f"Missing brain DE manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text())
    records = {record["cell_type"]: record for record in manifest.get("cell_types", [])}
    if set(records) != set(cell_types):
        raise SystemExit("Brain DE manifest does not contain all synthetic cell types")
    for cell_type in cell_types:
        model = next(
            (row for row in records[cell_type].get("models", [])
             if row.get("purpose") == "alzheimer_disease_effect"),
            None,
        )
        if model is None or model.get("status") != "complete":
            raise SystemExit(f"Missing completed synthetic AD model for {cell_type!r}: {model}")
        if "age_bin" not in model.get("design", "") or "alzheimer_disease" not in model.get("design", ""):
            raise SystemExit(
                f"Synthetic AD model for {cell_type!r} did not adjust for age bins and status"
            )
        support = model.get("alzheimer_disease_support", {})
        if support.get("n_ad_samples", 0) <= 0 or support.get("n_comparison_samples", 0) <= 0:
            raise SystemExit(f"Synthetic AD model for {cell_type!r} lacks both status groups")
        if support.get("n_samples_excluded_at_age_20_or_below", 0) <= 0:
            raise SystemExit(f"Synthetic AD model for {cell_type!r} did not exclude age 20 samples")
        if support.get("age_bin_support", {}).get("status") != "ready":
            raise SystemExit(f"Synthetic AD model for {cell_type!r} lacks supported age bins")
        published_result = Path(model.get("results_by_covariate", {}).get(
            "alzheimer_disease", ""
        ))
        if published_result.name != "alzheimer_disease.csv":
            raise SystemExit(f"Synthetic AD model for {cell_type!r} has no AD result path")
        slug = records[cell_type].get("slug") or "-".join(cell_type.lower().split())
        result_path = (
            outdir / "analysis" / "per_type" / f"brain-{slug}"
            / "differential_expression" / "combined" / published_result.name
        )
        if not result_path.is_file():
            raise SystemExit(f"Missing synthetic AD results: {result_path}")
        with result_path.open(newline="") as handle:
            results = {row["gene"]: row for row in csv.DictReader(handle)}
        for gene in expected_genes:
            row = results.get(gene)
            if (
                row is None or not row.get("padj") or not row.get("log2FoldChange")
                or float(row["padj"]) >= 0.05 or float(row["log2FoldChange"]) <= 0
            ):
                raise SystemExit(
                    f"Planted AD marker {gene!r} was not recovered in {result_path}"
                )
    print("Synthetic brain AD check passed: AD status, age-bin adjustment, and planted effects were recovered.")


def _check_sample_distance_outputs(trajectory_dir: Path) -> None:
    matrix_path = trajectory_dir / "cross_cell_type_sample_distance_matrix.csv"
    pairs_path = trajectory_dir / "cross_cell_type_nearest_cross_study_pairs.csv"
    metadata_path = trajectory_dir / "analysis_metadata.json"
    for path in (matrix_path, pairs_path, metadata_path):
        if not path.is_file():
            raise SystemExit(f"Missing synthetic sample-distance artifact: {path}")
    metadata = json.loads(metadata_path.read_text())
    support = metadata.get("pearson_residual_clustering", {}).get("cross_cell_type", {})
    if support.get("sample_distance_metric") != "euclidean":
        raise SystemExit(f"{trajectory_dir} did not record Euclidean sample distances")
    if support.get("n_cross_study_sample_pairs", 0) <= 0:
        raise SystemExit(f"{trajectory_dir} did not contain cross-study sample pairs")
    distance_matrix = pd.read_csv(matrix_path, index_col="sample_key")
    if distance_matrix.empty or distance_matrix.index.tolist() != distance_matrix.columns.tolist():
        raise SystemExit(f"{matrix_path} has mismatched sample axes")
    distance_values = distance_matrix.to_numpy(dtype=float)
    if not np.allclose(distance_values, distance_values.T) or not np.allclose(
        np.diag(distance_values), 0.0,
    ):
        raise SystemExit(f"{matrix_path} is not symmetric with a zero diagonal")
    nearest_pairs = pd.read_csv(pairs_path)
    if nearest_pairs.empty or len(nearest_pairs) > 20:
        raise SystemExit(f"{pairs_path} does not contain up to 20 ranked pairs")
    if (nearest_pairs["study_1"] == nearest_pairs["study_2"]).any():
        raise SystemExit(f"{pairs_path} contains a within-study pair")
    if not nearest_pairs["euclidean_distance"].is_monotonic_increasing:
        raise SystemExit(f"{pairs_path} is not sorted by distance")


def check_reports(
    outdir: Path,
    *,
    selected_cell_type: str | None = None,
    tissue: str,
    config_path: Path = ROOT / "config/pipeline.json",
) -> None:
    cell_types, _, _, _, _, _ = _load_fixture(outdir, tissue=tissue)
    if selected_cell_type is not None:
        requested = selected_cell_type.casefold()
        matching = [
            label for label in cell_types
            if label.casefold() == requested
            or "-".join(label.lower().split()) == requested
        ]
        if not matching:
            raise SystemExit(
                f"Cell type {selected_cell_type!r} is not present in the synthetic fixture: {cell_types}"
            )
        cell_types = matching
    pipeline = json.loads(config_path.read_text(encoding="utf-8"))
    age_settings = pipeline["differential_expression"]["age_trajectory"]
    for cell_type in cell_types:
        slug = f"{tissue}-{'-'.join(cell_type.lower().split())}"
        residual_report = outdir / "analysis" / "per_type" / slug / "analysis" / "report.html"
        if not residual_report.is_file():
            raise SystemExit(f"Missing single cell analysis report: {residual_report}")
        residual_html = residual_report.read_text(errors="replace").lower()
        for phrase in ("local embedding and clusters", "cluster composition"):
            if phrase not in residual_html:
                raise SystemExit(
                    f"{residual_report} is missing residual-analysis content {phrase!r}"
                )

        report_path = (
            outdir / "analysis" / "per_type" / slug / "differential_expression" / "report.html"
        )
        if not report_path.is_file():
            raise SystemExit(f"Missing per-type DE report: {report_path}")
        # Diagnostics and rendered reports share a published directory with the
        # original fit files. Publication must preserve all three contracts.
        validate_diagnostic_sources(report_path.parent, report_path.parent)
        copy_diagnostics(
            report_path.parent, report_path.parent,
            json.loads(config_path.read_text(encoding="utf-8")),
        )
        de_html = report_path.read_text(errors="replace").lower()
        required = [
            "differential gene expression",
            "shared age-model diagnostics",
            "covariate effects",
            "age-bin trajectories",
            "per-sample residual clustering",
            "residual wgcna modules",
            "synthetic test data",
            "study-specific adjusted fraction changes across age bins",
        ]
        missing = [item for item in required if item not in de_html]
        if missing:
            raise SystemExit(f"{report_path} is missing expected DE content: {missing}")
        if tissue == "brain":
            fixture_path = (
                outdir / "analysis" / "brain" / "combined" / "synthetic_de"
                / "pseudobulk_merged.h5ad"
            )
            fixture = ad.read_h5ad(fixture_path, backed="r")
            ad_genes = fixture.uns["synthetic_test_data"].get(
                "expected_alzheimer_associated_genes", []
            )
            fixture.file.close()
            required_ad_content = [
                "alzheimer’s disease effects",
                "ad log2 fold change versus combined healthy-adult age coefficient",
                *[gene.lower() for gene in ad_genes],
            ]
            missing_ad_content = [phrase for phrase in required_ad_content if phrase not in de_html]
            if missing_ad_content:
                raise SystemExit(
                    f"{report_path} is missing AD plot or gene-label content: {missing_ad_content}"
                )
        age_path = report_path.parent / "fraction_age_bins.tsv"
        age_metadata_path = report_path.parent / "fraction_age_bins_metadata.json"
        if not age_path.is_file() or not age_metadata_path.is_file():
            raise SystemExit(f"{report_path} is missing fraction age-bin artifacts")
        age_results = pd.read_csv(age_path, sep="\t")
        reference = age_results.loc[age_results["age_bin"] == age_results["reference_bin"]]
        if age_results.empty or reference.empty or not (reference["estimate"] == 0).all():
            raise SystemExit(f"{age_path} lacks reference-aligned synthetic fraction fits")
        wgcna_dir = report_path.parent / "residual_wgcna"
        required_wgcna = [
            "soft_threshold.csv",
            "module_assignments.csv",
            "eigengenes.csv",
            "module_summary.csv",
            "sample_connectivity.csv",
            "module_covariate_associations.csv",
            "hub_genes.csv",
        ]
        missing_wgcna = [str(wgcna_dir / name) for name in required_wgcna if not (wgcna_dir / name).is_file()]
        if missing_wgcna:
            raise SystemExit(f"{report_path} is missing WGCNA artifacts: {missing_wgcna}")
    trajectory_dir = outdir / "analysis" / tissue / "combined" / "trajectory"
    required_outputs = [
        trajectory_dir / "report.html",
        trajectory_dir / "executed.ipynb",
        trajectory_dir / "cross_cell_type_trajectory_clusters.csv",
        trajectory_dir / "cross_cell_type_cluster_means.csv",
        trajectory_dir / "gene_recurrence.csv",
        trajectory_dir / "gene_pattern_concordance.csv",
        trajectory_dir / "expression_atlas_matrix.csv",
        trajectory_dir / "expression_atlas_gene_umap.csv",
        trajectory_dir / "expression_atlas_gene_clusters.csv",
        trajectory_dir / "expression_atlas_study_support.csv",
        trajectory_dir / "expression_atlas_gene_availability.csv",
        trajectory_dir / "expression_atlas_gene_intersection_accounting.csv",
        trajectory_dir / "expression_atlas_technology_contrast.csv",
        trajectory_dir / "expression_atlas_intronic_contrast.csv",
        trajectory_dir / "cross_cell_type_residual_cluster_markers.csv",
        trajectory_dir / "cross_cell_type_residual_cluster_feature_composition.csv",
        trajectory_dir / "cross_cell_type_sample_distance_matrix.csv",
        trajectory_dir / "cross_cell_type_nearest_cross_study_pairs.csv",
    ]
    missing_outputs = [str(path) for path in required_outputs if not path.is_file()]
    if missing_outputs:
        raise SystemExit(f"Missing cross-cell-type trajectory report outputs: {missing_outputs}")
    obsolete_type_clusters = [
        trajectory_dir / name for name in (
            "cell_type_trajectory_clusters.csv", "cell_type_cluster_means.csv",
        ) if (trajectory_dir / name).exists()
    ]
    if obsolete_type_clusters:
        raise SystemExit(
            f"Per-cell-type clusters should be exported beside their reports: "
            f"{obsolete_type_clusters}"
        )
    metadata = json.loads((trajectory_dir / "analysis_metadata.json").read_text())
    _check_sample_distance_outputs(trajectory_dir)
    expression_atlas = metadata.get("expression_atlas", {})
    if expression_atlas.get("status") != "complete":
        raise SystemExit(f"Synthetic report did not produce an expression atlas: {expression_atlas}")
    if not expression_atlas.get("technology_available"):
        raise SystemExit("Synthetic report did not retain its technology labels")
    if len(expression_atlas.get("technology_contrast_cell_types", [])) != 2:
        raise SystemExit(
            "Synthetic report did not calculate one-versus-two study 3′/5′ contrasts "
            "for both cell types"
        )
    if len(expression_atlas.get("intronic_contrast_cell_types", [])) != 2:
        raise SystemExit(
            "Synthetic report did not calculate one-versus-one intronic contrasts "
            "for both cell types"
        )
    if expression_atlas.get("n_gene_expression_umap_genes", 0) < 4:
        raise SystemExit("Synthetic report did not materialize a gene-expression UMAP")
    residual_support = metadata.get("pearson_residual_clustering", {}).get("cross_cell_type", {})
    if residual_support.get("residual_cluster_method") != (
        "Leiden on residual PC graph"
    ):
        raise SystemExit("Synthetic report did not use the configured residual clustering method")
    residual_clusters = pd.read_csv(
        trajectory_dir / "cross_cell_type_residual_clusters.csv"
    )
    expected_target = age_settings["residual_leiden_min_clusters"]
    if residual_support.get("residual_leiden_min_clusters") != expected_target:
        raise SystemExit("Synthetic report did not record the configured Leiden cluster-count target")
    if residual_support.get("residual_leiden_resolutions") != age_settings[
        "residual_leiden_resolutions"
    ]:
        raise SystemExit("Synthetic report did not record configured Leiden resolutions")
    expected_leiden_columns = {
        residual_leiden_label_column(resolution)
        for resolution in age_settings["residual_leiden_resolutions"]
    }
    expected_clusterings = {
        "residual_cluster", "residual_cluster_kmeans", "residual_cluster_hdbscan_pcs",
        "residual_cluster_hdbscan_umap", "residual_leiden_selected_resolution",
        *expected_leiden_columns,
    }
    if not expected_clusterings.issubset(residual_clusters.columns):
        missing_clusterings = sorted(expected_clusterings - set(residual_clusters.columns))
        raise SystemExit(
            f"Synthetic report omitted configured residual clustering columns: {missing_clusterings}"
        )
    marker_path = trajectory_dir / "cross_cell_type_residual_cluster_markers.csv"
    marker_limit = age_settings["residual_marker_max_clusters"]
    if marker_path.is_file() and marker_path.stat().st_size:
        marker_clusters = pd.read_csv(marker_path)["residual_cluster"].nunique()
        if marker_clusters >= marker_limit:
            raise SystemExit(
                "Residual marker contrasts should exclude the reference cluster and include "
                f"at most {marker_limit - 1} other clusters; found {marker_clusters}"
            )
    cross_trajectories = pd.read_csv(
        trajectory_dir / "cross_cell_type_trajectory_clusters.csv"
    )
    finite_umap = cross_trajectories[["umap_1", "umap_2"]].notna().all(axis=1).sum()
    if finite_umap < 4:
        raise SystemExit(
            "Synthetic report fixture did not exercise cross-cell-type trajectory UMAP"
        )
    html = (trajectory_dir / "report.html").read_text(errors="replace").lower()
    if f"<title>{tissue} age-de results | human tissue ageing</title>" not in html:
        raise SystemExit(f"{tissue.title()} age-DE report has an uninformative browser title")
    for phrase in (
        "cross-cell-type age trajectories", "recurrence", "each point is one gene",
        "alternative clusterings", "residual cluster method comparison",
    ):
        if phrase not in html:
            raise SystemExit(
                f"Cross-cell-type trajectory report is missing expected content {phrase!r}"
            )
    if not metadata.get("common_bins") or len(metadata.get("cell_types_in_cross_cell_type_analysis", [])) < 2:
        raise SystemExit("Synthetic report did not combine multiple cell types on shared bins")
    cross_tissue_dir = outdir / "analysis" / "combined" / "trajectory"
    cross_tissue_manifest_path = outdir / "analysis" / "trajectory_report_manifest.json"
    if not cross_tissue_manifest_path.is_file():
        raise SystemExit(f"Missing synthetic trajectory report manifest: {cross_tissue_manifest_path}")
    report_manifest = json.loads(cross_tissue_manifest_path.read_text())
    cross_tissue_run = next(
        (row for row in report_manifest.get("reports", []) if row.get("scope") == "cross_tissue"),
        None,
    )
    if report_manifest.get("status") != "complete" or cross_tissue_run is None or cross_tissue_run.get("status") != "complete":
        raise SystemExit(f"Synthetic cross-tissue trajectory report did not complete: {report_manifest}")
    per_tissue_runs = {
        row.get("scope"): row
        for row in report_manifest.get("reports", [])
        if row.get("scope") != "cross_tissue"
    }
    for report_tissue in pipeline["tissues"]:
        tissue_run = per_tissue_runs.get(report_tissue)
        if tissue_run is None or tissue_run.get("status") != "complete":
            raise SystemExit(f"Synthetic {report_tissue} trajectory report did not complete")
        tissue_trajectory_dir = outdir / "analysis" / report_tissue / "combined" / "trajectory"
        if not (tissue_trajectory_dir / "report.html").is_file():
            raise SystemExit(f"Missing synthetic {report_tissue} trajectory report")
        _check_sample_distance_outputs(tissue_trajectory_dir)
    cross_tissue_report = cross_tissue_dir / "report.html"
    cross_tissue_metadata_path = cross_tissue_dir / "analysis_metadata.json"
    if not cross_tissue_report.is_file() or not cross_tissue_metadata_path.is_file():
        raise SystemExit("Synthetic cross-tissue report is missing its report or analysis metadata")
    cross_tissue_metadata = json.loads(cross_tissue_metadata_path.read_text())
    if cross_tissue_metadata.get("tissue_scope") != "cross_tissue":
        raise SystemExit("Synthetic global trajectory output is not marked cross-tissue")
    if cross_tissue_metadata.get("pearson_residual_clustering", {}).get("status") != "not_run":
        raise SystemExit("Cross-tissue synthetic report should not cluster unmatched residual samples")
    cross_tissue_html = cross_tissue_report.read_text(errors="replace").lower()
    if "cross-tissue age-de results" not in cross_tissue_html:
        raise SystemExit("Synthetic global trajectory report is missing its cross-tissue title")
    print(
        "Synthetic DE report check passed: residual clustering and donor-distance artifacts "
        "are validated for each tissue, and the global cross-tissue report completed."
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("results", "reports"))
    parser.add_argument("--outdir", type=Path, default=Path("output/test"))
    parser.add_argument("--cell-type", help="check only this cell type plus the combined report")
    parser.add_argument("--config", type=Path, default=ROOT / "config/pipeline.json")
    args = parser.parse_args()
    if args.phase == "results":
        check_results(args.outdir)
    else:
        check_reports(
            args.outdir, selected_cell_type=args.cell_type, tissue="blood",
            config_path=args.config,
        )


if __name__ == "__main__":
    main()
