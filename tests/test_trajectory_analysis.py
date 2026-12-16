from __future__ import annotations

import json
import sys
import types
from dataclasses import replace
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from pbmc_pipeline.config import AgeTrajectorySettings, ExpressionAtlasSettings, read_json
from pbmc_pipeline.expression_atlas import analyze_expression_atlas
from pbmc_pipeline.trajectory_analysis import (
    _read_cell_type_trajectory_results,
    analyze_age_trajectories,
    build_cross_cell_type_trajectories,
    build_developmental_adult_effect_comparison,
    cluster_sample_residuals,
    cluster_trajectory_profiles,
    sample_residual_distance_diagnostics,
    select_residual_leiden_resolution,
    summarize_residual_cluster_markers,
    trajectory_merge_diagnostics,
)

ROOT = Path(__file__).resolve().parents[1]
SETTINGS = AgeTrajectorySettings.from_mapping(
    read_json(ROOT / "config/pipeline.json")["differential_expression"]["age_trajectory"]
)


def test_sample_residual_distance_diagnostics_ranks_cross_study_pairs() -> None:
    residuals = pd.DataFrame(
        [[0.0, 0.0], [1.0, 0.0], [1.5, 0.0], [10.0, 0.0]],
        index=["study-a|donor-1", "study-b|donor-2", "study-b|donor-3", "study-a|donor-4"],
    )
    metadata = pd.DataFrame({
        "study": ["study-a", "study-b", "study-b", "study-a"],
        "sample": ["donor-1", "donor-2", "donor-3", "donor-4"],
        "subject": ["subject-1", "subject-2", "subject-3", "subject-4"],
    }, index=residuals.index)

    distances, nearest = sample_residual_distance_diagnostics(
        residuals, metadata, top_n=2,
    )

    assert distances.loc["study-a|donor-1", "study-b|donor-2"] == 1.0
    assert np.allclose(distances.to_numpy(), distances.to_numpy().T)
    assert np.allclose(np.diag(distances), 0.0)
    assert nearest["euclidean_distance"].tolist() == [1.0, 1.5]
    assert nearest.iloc[0][["study_1", "sample_1", "subject_1"]].tolist() == [
        "study-a", "donor-1", "subject-1",
    ]


def test_cross_type_reader_combines_same_named_types_with_tissue_qualified_ids(tmp_path: Path) -> None:
    roots = []
    for tissue, effect in (("blood", 0.2), ("brain", -0.3)):
        result = tmp_path / tissue / "astro" / "differential_expression"
        (result / "combined").mkdir(parents=True)
        (result / "run_metadata.json").write_text(json.dumps({
            "cell_type": "Astro",
            "tissue": tissue,
            "models": [{"purpose": "age_trajectory", "status": "complete"}],
        }))
        pd.DataFrame([{
            "gene": "GENE1",
            "age_bin": "20-30",
            "log2FoldChange": effect,
            "omnibus_padj": 0.01,
        }]).to_csv(result / "combined" / "age_bin.csv", index=False)
        roots.append(tmp_path / tissue)

    results, metadata = _read_cell_type_trajectory_results(roots)

    assert set(results) == {"blood::Astro", "brain::Astro"}
    assert results["blood::Astro"].iloc[0]["log2FoldChange"] == 0.2
    assert results["brain::Astro"].iloc[0]["log2FoldChange"] == -0.3
    assert metadata["brain::Astro"]["display_cell_type"] == "Astro"


def test_cross_type_reader_prefers_tissue_prefixed_results_over_legacy_paths(tmp_path: Path) -> None:
    roots = []
    for folder, effect in (("cd14-monocyte", 99.0), ("blood-cd14-monocyte", 0.2)):
        result = tmp_path / folder / "differential_expression"
        (result / "combined").mkdir(parents=True)
        (result / "run_metadata.json").write_text(json.dumps({
            "cell_type": "CD14 monocyte",
            "tissue": "blood",
            "models": [{"purpose": "age_trajectory", "status": "complete"}],
        }))
        pd.DataFrame([{
            "gene": "GENE1",
            "age_bin": "20-30",
            "log2FoldChange": effect,
            "omnibus_padj": 0.01,
        }]).to_csv(result / "combined" / "age_bin.csv", index=False)
        roots.append(tmp_path / folder)

    results, metadata = _read_cell_type_trajectory_results(roots)

    assert set(results) == {"CD14 monocyte"}
    assert results["CD14 monocyte"].iloc[0]["log2FoldChange"] == 0.2
    assert metadata["CD14 monocyte"]["tissue"] == "blood"
ATLAS_SETTINGS = ExpressionAtlasSettings.from_mapping(
    read_json(ROOT / "config/pipeline.json")["differential_expression"]["expression_atlas"]
)


def test_residual_leiden_resolution_selects_lowest_candidate_meeting_target() -> None:
    labels = {
        0.25: np.repeat(np.arange(2), 10),
        0.5: np.repeat(np.arange(4), 5),
        1.0: np.repeat(np.arange(7), 3),
        1.5: np.repeat(np.arange(10), 2),
    }
    assert select_residual_leiden_resolution(labels, minimum_clusters=6) == 1.0
    assert select_residual_leiden_resolution(labels, minimum_clusters=12) == 1.5


def test_residual_marker_summary_caps_clusters_by_size() -> None:
    cluster_ids = np.concatenate([
        np.full(20 - cluster, cluster) for cluster in range(20)
    ])
    sample_ids = [f"sample-{index}" for index in range(len(cluster_ids))]
    annotations = pd.DataFrame({
        "sample_key": sample_ids,
        "residual_cluster": cluster_ids,
    })
    residuals = pd.DataFrame({
        "gene_a": cluster_ids.astype(float),
        "gene_b": -cluster_ids.astype(float),
    }, index=sample_ids)

    markers, _, reference_cluster = summarize_residual_cluster_markers(
        residuals, annotations, max_clusters=16
    )

    assert reference_cluster == 0
    assert markers["residual_cluster"].nunique() <= 15
    assert set(markers["residual_cluster"]).issubset(set(range(1, 16)))


def test_expression_atlas_uses_common_genes_depth_gate_and_technology_contrast(tmp_path) -> None:
    rows = []
    counts = []
    for study, technology, cell_type, values in [
        ("three_a", "10X3'v2", "Type A", [80, 20, 0]),
        ("three_b", "10X3'v2", "Type A", [60, 40, 0]),
        ("five_a", "10X5'v2", "Type A", [20, 80, 0]),
        ("five_b", "10X5'v2", "Type A", [30, 70, 0]),
        ("three_a", "10X3'v2", "Type B", [20, 80, 0]),
        ("three_b", "10X3'v2", "Type B", [30, 70, 0]),
        ("five_a", "10X5'v2", "Type B", [80, 20, 0]),
        ("five_b", "10X5'v2", "Type B", [60, 40, 0]),
    ]:
        rows.append({
            "study": study, "tissue": "blood", "technology": technology,
            "harmonized_celltype": cell_type,
        })
        counts.append(values)
    pseudobulk = ad.AnnData(
        X=sparse.csr_matrix(np.asarray(counts)),
        obs=pd.DataFrame(rows, index=[f"pseudobulk_{index}" for index in range(len(rows))]),
        var=pd.DataFrame(
            {f"available_in_{study}": [True, True, True] for study in sorted({row["study"] for row in rows})},
            index=["G1", "G2", "G3"],
        ),
    )
    pseudobulk_path = tmp_path / "pseudobulk.h5ad"
    pseudobulk.write_h5ad(pseudobulk_path)
    output_dir = tmp_path / "atlas"

    metadata = analyze_expression_atlas(
        pseudobulk_path,
        output_dir,
        replace(
            ATLAS_SETTINGS,
            minimum_study_cell_type_total_counts=100,
            report_top_n_genes=10,
        ),
        split_by="harmonized_celltype",
        l2_parent_l1={"Type A": "L1 A", "Type B": "L1 B"},
    )

    assert metadata["status"] == "complete"
    assert metadata["n_depth_qualified_groups"] == 8
    assert metadata["l1_parent_by_l2"] == {"Type A": "L1 A", "Type B": "L1 B"}
    matrix = pd.read_csv(output_dir / "expression_atlas_matrix.csv", index_col="gene")
    expected = np.mean(np.log2(np.array([800_000, 600_000, 200_000, 300_000]) + 1))
    assert np.isclose(matrix.loc["G1", "Type A"], expected)
    support = pd.read_csv(output_dir / "expression_atlas_study_support.csv")
    assert support["retained_by_depth_gate"].all()
    availability = pd.read_csv(output_dir / "expression_atlas_gene_availability.csv", index_col="gene")
    assert availability.columns.tolist() == ["five_a", "five_b", "three_a", "three_b"]
    assert availability.astype(bool).all(axis=None)
    intersection_accounting = pd.read_csv(
        output_dir / "expression_atlas_gene_intersection_accounting.csv"
    )
    assert intersection_accounting["discarded_counts"].eq(0).all()


    assert intersection_accounting["top_discarded_gene"].isna().all()
    assert metadata["n_genes_in_outer_union"] == 3
    assert metadata["gene_availability_by_study"]["three_a"] == 3
    assert metadata["gene_intersection_accounting"]["discarded_counts"] == 0
    contrast = pd.read_csv(output_dir / "expression_atlas_technology_contrast.csv")
    assert (contrast.loc[(contrast["gene"] == "G1") & (contrast["cell_type"] == "Type A"), "log2_cpm_difference_5_prime_minus_3_prime"] < 0).all()
    assert (output_dir / "expression_atlas_gene_clusters.csv").is_file()

    skipped_output_dir = tmp_path / "skipped_atlas"
    skipped = analyze_expression_atlas(
        pseudobulk_path,
        skipped_output_dir,
        replace(ATLAS_SETTINGS, minimum_study_cell_type_total_counts=10_000),
        split_by="harmonized_celltype",
    )
    assert skipped["status"] == "skipped"
    assert pd.read_csv(skipped_output_dir / "expression_atlas_gene_clusters.csv").empty
    assert pd.read_csv(skipped_output_dir / "expression_atlas_technology_contrast.csv").empty

    missing_technology = pseudobulk.copy()
    missing_technology.obs = missing_technology.obs.drop(columns=["technology"])
    missing_technology_path = tmp_path / "pseudobulk_without_technology.h5ad"
    missing_technology.write_h5ad(missing_technology_path)
    unknown_technology_output_dir = tmp_path / "unknown_technology_atlas"
    unknown_technology = analyze_expression_atlas(
        missing_technology_path,
        unknown_technology_output_dir,
        replace(ATLAS_SETTINGS, minimum_study_cell_type_total_counts=100),
        split_by="harmonized_celltype",
    )
    assert unknown_technology["status"] == "complete"
    assert unknown_technology["technology_available"] is False
    assert pd.read_csv(
        unknown_technology_output_dir / "expression_atlas_technology_contrast.csv"
    ).empty

def test_expression_atlas_falls_back_to_brain_reference_labels(tmp_path) -> None:
    pseudobulk = ad.AnnData(
        X=sparse.csr_matrix([[10, 20, 30], [20, 10, 30]]),
        obs=pd.DataFrame({
            "study": ["fullard26", "catching26"],
            "tissue": ["brain", "brain"],
            "harmonized_celltype": ["Astro", "Astro"],
        }, index=["fullard26_sample", "catching26_sample"]),
        var=pd.DataFrame({
            "available_in_catching26": [True, True, True],
            "available_in_fullard26": [True, True, True],
        }, index=["G1", "G2", "G3"]),
    )
    pseudobulk_path = tmp_path / "brain-pseudobulk.h5ad"
    pseudobulk.write_h5ad(pseudobulk_path)

    metadata = analyze_expression_atlas(
        pseudobulk_path,
        tmp_path / "brain-atlas",
        replace(
            ATLAS_SETTINGS,
            minimum_study_cell_type_total_counts=1,
            minimum_studies_per_cell_type=2,
        ),
        split_by="harmonized_celltype",
        l2_parent_l1={"Astro": "blood-only parent"},
        display_hierarchy=json.loads((Path(__file__).parents[1] / "config/frontend.json").read_text()),
    )

    assert metadata["status"] == "complete"
    assert metadata["l1_parent_by_l2"] == {}
    assert metadata["display_group_by_cell_type"] == {"Astro": "Brain — glia"}
    support = pd.read_csv(tmp_path / "brain-atlas" / "expression_atlas_study_support.csv")
    assert set(support["cell_type"]) == {"Astro"}


def test_expression_atlas_display_groups_use_tissue_specific_frontend_rules():
    from pbmc_pipeline.expression_atlas import _display_group

    hierarchy = json.loads((Path(__file__).parents[1] / "config/frontend.json").read_text())
    assert _display_group("Astro", "brain", hierarchy) == "Brain — glia"
    assert _display_group("EN_L6_IT_1", "brain", hierarchy) == "Brain — neurons — excitatory"
    assert _display_group("PC", "brain", hierarchy) == "Brain — vascular and support"
    assert _display_group("PC", "blood", hierarchy) == "PBMC — B and plasma cells"
    assert _display_group("unknown", "brain", hierarchy) == "Other"


def test_expression_atlas_combines_blood_and_brain_gene_availability(tmp_path) -> None:
    paths = []
    for tissue, studies, label_column, genes in (
        ("blood", ["blood_a", "blood_b"], "harmonized_celltype", ["G1", "G2"]),
        ("brain", ["brain_a", "brain_b"], "harmonized_celltype", ["G1", "G3"]),
    ):
        pseudobulk = ad.AnnData(
            X=sparse.csr_matrix([[100, 50], [80, 60]]),
            obs=pd.DataFrame({
                "study": studies,
                "tissue": [tissue, tissue],
                label_column: ["Astro", "Astro"],
            }, index=[f"{study}_sample" for study in studies]),
            var=pd.DataFrame(
                {f"available_in_{study}": [True, True] for study in studies},
                index=genes,
            ),
        )
        path = tmp_path / f"{tissue}.h5ad"
        pseudobulk.write_h5ad(path)
        paths.append(path)

    output = tmp_path / "combined-atlas"
    metadata = analyze_expression_atlas(
        paths,
        output,
        replace(
            ATLAS_SETTINGS,
            minimum_study_cell_type_total_counts=1,
            minimum_studies_per_cell_type=2,
        ),
        split_by="harmonized_celltype",
        l2_parent_l1={"Astro": "Glia"},
        display_hierarchy=json.loads((Path(__file__).parents[1] / "config/frontend.json").read_text()),
    )

    assert metadata["status"] == "complete"
    assert metadata["l1_parent_by_l2"] == {"blood::Astro": "Glia"}
    assert metadata["display_group_by_cell_type"] == {
        "blood::Astro": "Blood — Other", "brain::Astro": "Brain — glia",
    }
    support = pd.read_csv(output / "expression_atlas_study_support.csv")
    assert set(support["cell_type"]) == {"blood::Astro", "brain::Astro"}
    availability = pd.read_csv(output / "expression_atlas_gene_availability.csv", index_col="gene")
    assert availability.columns.tolist() == ["blood_a", "blood_b", "brain_a", "brain_b"]
    assert availability.loc["G1"].all()
    assert availability.loc["G2", ["blood_a", "blood_b"]].all()
    assert not availability.loc["G2", ["brain_a", "brain_b"]].any()
    assert availability.loc["G3", ["brain_a", "brain_b"]].all()
    assert not availability.loc["G3", ["blood_a", "blood_b"]].any()


def test_expression_atlas_records_counts_lost_by_shared_gene_intersection(tmp_path) -> None:
    pseudobulk = ad.AnnData(
        X=sparse.csr_matrix(np.array([[10, 4, 0], [20, 0, 8]])),
        obs=pd.DataFrame({
            "study": ["study_a", "study_b"],
            "harmonized_celltype": ["Type A", "Type A"],
        }, index=["study_a_sample", "study_b_sample"]),
        var=pd.DataFrame({
            "available_in_study_a": [True, True, False],
            "available_in_study_b": [True, False, True],
        }, index=["SHARED", "ONLY_A", "ONLY_B"]),
    )
    pseudobulk_path = tmp_path / "pseudobulk.h5ad"
    pseudobulk.write_h5ad(pseudobulk_path)
    output_dir = tmp_path / "atlas"

    metadata = analyze_expression_atlas(
        pseudobulk_path,
        output_dir,
        replace(ATLAS_SETTINGS, minimum_study_cell_type_total_counts=1),
        split_by="harmonized_celltype",
    )

    accounting = pd.read_csv(
        output_dir / "expression_atlas_gene_intersection_accounting.csv"
    ).set_index("study")
    assert metadata["n_shared_genes"] == 1
    assert accounting.loc["study_a", "discarded_counts"] == 4
    assert accounting.loc["study_a", "top_discarded_gene"] == "ONLY_A"
    assert accounting.loc["study_b", "discarded_counts"] == 8
    assert accounting.loc["study_b", "top_discarded_gene"] == "ONLY_B"
    assert metadata["gene_intersection_accounting"]["discarded_counts"] == 12


def test_expression_atlas_handles_counts_on_genes_marked_unavailable(tmp_path) -> None:
    pseudobulk = ad.AnnData(
        X=sparse.csr_matrix(np.array([[10, 4]])),
        obs=pd.DataFrame({
            "study": ["study_a"],
            "harmonized_celltype": ["Type A"],
        }, index=["study_a_sample"]),
        var=pd.DataFrame({
            "available_in_study_a": [True, False],
        }, index=["SHARED", "UNAVAILABLE_WITH_COUNTS"]),
    )
    pseudobulk_path = tmp_path / "pseudobulk.h5ad"
    pseudobulk.write_h5ad(pseudobulk_path)

    analyze_expression_atlas(
        pseudobulk_path,
        tmp_path / "atlas",
        replace(ATLAS_SETTINGS, minimum_study_cell_type_total_counts=1),
        split_by="harmonized_celltype",
    )
    accounting = pd.read_csv(
        tmp_path / "atlas" / "expression_atlas_gene_intersection_accounting.csv"
    ).iloc[0]
    assert accounting["discarded_counts"] == 4
    assert accounting["top_discarded_gene"] == "UNAVAILABLE_WITH_COUNTS"
    assert accounting["top_discarded_gene_counts"] == 4


def test_nonfinite_umap_embedding_skips_umap_clusterers(monkeypatch) -> None:
    class FakeUMAP:
        def __init__(self, **kwargs):
            del kwargs

        def fit_transform(self, values):
            return np.full((len(values), 2), np.nan)

    class FakeAnnData:
        def __init__(self, X):
            self.X = X
            self.obs = pd.DataFrame(index=range(len(X)))

    def fake_leiden(adata, *, key_added, **kwargs):
        del kwargs
        adata.obs[key_added] = pd.Categorical(["0", "0", "1", "1"])

    monkeypatch.setitem(sys.modules, "umap", types.SimpleNamespace(UMAP=FakeUMAP))
    monkeypatch.setitem(sys.modules, "scanpy", types.SimpleNamespace(
        AnnData=FakeAnnData,
        pp=types.SimpleNamespace(neighbors=lambda *args, **kwargs: None),
        tl=types.SimpleNamespace(leiden=fake_leiden),
    ))
    residuals = pd.DataFrame(
        np.arange(20, dtype=float).reshape(4, 5),
        index=[f"sample_{index}" for index in range(4)],
    )
    metadata = pd.DataFrame(index=residuals.index)
    settings = replace(
        SETTINGS, minimum_umap_trajectories=4,
        residual_hdbscan_min_cluster_size=5,
        residual_leiden_resolutions=[0.5],
    )

    annotations, pc_scores, _ = cluster_sample_residuals(residuals, metadata, settings)

    assert annotations["residual_clustering_status"].eq(
        "skipped_nonfinite_umap_embedding"
    ).all()
    assert annotations[["umap_1", "umap_2"]].isna().all().all()
    assert annotations["residual_cluster_kmeans"].isna().all()
    assert np.isfinite(pc_scores.filter(like="PC").to_numpy()).all()
    assert annotations["residual_cluster"].notna().all()


def test_hierarchical_trajectory_clusters_and_umap_use_complete_profiles() -> None:
    profiles = pd.DataFrame(
        [
            [0.0, 1.0, -1.0, 1.0, -1.0],
            [0.0, 1.1, -1.1, 1.0, -1.0],
            [0.0, -1.0, 1.0, -1.0, 1.0],
            [0.0, -1.1, 1.1, -1.0, 1.0],
        ],
        index=pd.Index(["up_a", "up_b", "down_a", "down_b"], name="gene"),
        columns=["20-30", "30-40", "40-50", "50-60", "60-70"],
    )

    annotations, means = cluster_trajectory_profiles(
        profiles, replace(SETTINGS, max_clusters=2)
    )

    assert annotations["trajectory_cluster"].nunique() == 2
    assert annotations.loc["up_a", "trajectory_cluster"] == annotations.loc[
        "up_b", "trajectory_cluster"
    ]
    assert annotations.loc["down_a", "trajectory_cluster"] == annotations.loc[
        "down_b", "trajectory_cluster"
    ]
    assert np.isfinite(annotations[["umap_1", "umap_2"]].to_numpy()).all()
    assert means["n_trajectories"].sum() == len(profiles)


def test_trajectory_merge_diagnostic_reports_final_hierarchical_transitions() -> None:
    profiles = pd.DataFrame(
        [[0.0, value] for value in range(25)],
        index=[f"gene_{value}" for value in range(25)],
        columns=["20-30", "30-40"],
    )

    diagnostics = trajectory_merge_diagnostics(profiles, SETTINGS, maximum_merges=20)

    assert diagnostics.columns.tolist() == [
        "from_clusters", "to_clusters", "merge_height",
    ]
    assert diagnostics["from_clusters"].tolist() == list(range(21, 1, -1))
    assert diagnostics["to_clusters"].tolist() == list(range(20, 0, -1))
    assert np.all(np.diff(diagnostics["merge_height"].to_numpy()) >= 0)

    assert trajectory_merge_diagnostics(profiles.iloc[:1], SETTINGS).empty


def test_cross_cell_type_analysis_uses_shared_bins_and_counts_de_recurrence() -> None:
    bins = [
        "20-30", "30-40", "40-50", "50-60", "60-70", "70-80", "80-90",
    ]
    results = {}
    metadata = {}
    for cell_type, retained in {
        "Type A": bins,
        "Type B": [*bins, "90-100"],
    }.items():
        metadata[cell_type] = {
            "cell_type": cell_type,
            "age_trajectory": {
                "status": "complete",
                "retained_bins": retained,
            },
        }
        rows = []
        for gene, fdr, amplitude in [
            ("G_CLUSTER", 0.0005, 1.0),
            ("G_RECURRENCE", 0.01, -0.8),
            ("G_NOT_DE", 0.2, 0.5),
        ]:
            for index, age_bin in enumerate(retained):
                rows.append({
                    "gene": gene,
                    "age_bin": age_bin,
                    "log2FoldChange": 0.0 if index == 0 else amplitude * (-1) ** index,
                    "omnibus_padj": fdr,
                })
        results[cell_type] = pd.DataFrame(rows)

    metadata["Low-support type"] = {
        "cell_type": "Low-support type",
        "age_trajectory": {"status": "complete", "retained_bins": bins[:6]},
    }
    results["Low-support type"] = results["Type A"].loc[
        results["Type A"]["age_bin"].isin(bins[:6])
    ].copy()

    analysis = build_cross_cell_type_trajectories(results, metadata, settings=SETTINGS)

    assert analysis["common_bins"] == bins
    assert analysis["supported_cell_types"] == ["Type A", "Type B"]
    assert analysis["eligible_cell_types"] == ["Type A", "Type B"]
    assert "Low-support type" in analysis["skipped_cell_types"]
    assert "Low-support type" not in set(analysis["significance"]["cell_type"])
    assert set(analysis["trajectories"]["gene"]) == {"G_CLUSTER"}
    recurrence = analysis["gene_recurrence"].set_index("gene")
    assert recurrence.loc["G_CLUSTER", "n_cell_types_DE_significant"] == 2
    assert recurrence.loc["G_RECURRENCE", "n_cell_types_DE_significant"] == 2
    assert recurrence.loc["G_NOT_DE", "n_cell_types_DE_significant"] == 0


def test_completed_fit_with_fewer_than_seven_bins_is_omitted_from_report_data(
    tmp_path, monkeypatch
) -> None:
    monkeypatch.setattr(
        "pbmc_pipeline.trajectory_analysis._read_cell_type_residuals",
        lambda *args, **kwargs: ({}, {}, {"cluster_methods": [{"noise_fraction": float("nan")}]}),
    )
    de_dir = tmp_path / "differential_expression"
    cell_type_dir = de_dir / "rare-type"
    combined_dir = cell_type_dir / "combined"
    combined_dir.mkdir(parents=True)
    retained_bins = [
        "20-30", "30-40", "40-50", "50-60", "60-70", "70-80",
    ]
    (cell_type_dir / "run_metadata.json").write_text(json.dumps({
        "cell_type": "Rare type",
        "models": [{"purpose": "age_trajectory", "status": "complete"}],
        "age_trajectory": {
            "status": "complete",
            "retained_bins": retained_bins,
        },
    }))
    pd.DataFrame({
        "gene": ["GENE1"] * len(retained_bins),
        "age_bin": retained_bins,
        "log2FoldChange": [0.0, 0.3, 0.9, 0.4, -0.3, -0.7],
        "trajectory_scaled": [0.0, 0.5, 1.2, 0.4, -0.5, -1.0],
        "omnibus_padj": [0.0005] * len(retained_bins),
    }).to_csv(combined_dir / "age_bin.csv", index=False)

    metadata = analyze_age_trajectories(
        de_dir, tmp_path / "trajectory_analysis", SETTINGS
    )

    raw_metadata = (tmp_path / "trajectory_analysis" / "analysis_metadata.json").read_text()
    def reject_constant(value):
        raise ValueError(value)

    parsed = json.loads(raw_metadata, parse_constant=reject_constant)
    assert parsed["pearson_residual_clustering"]["cluster_methods"][0]["noise_fraction"] is None
    assert metadata["pearson_residual_clustering"]["cluster_methods"][0]["noise_fraction"] is None

    assert metadata["cell_types_eligible_by_bin_support"] == []
    assert metadata["cell_types_in_cross_cell_type_analysis"] == []
    assert "Rare type" in metadata["cell_types_excluded_from_cross_cell_type_analysis"]
    assert pd.read_csv(
        tmp_path / "trajectory_analysis" / "gene_recurrence.csv"
    ).empty
    significance_path = (
        tmp_path / "trajectory_analysis" / "gene_cell_type_significance.csv"
    )
    significance = pd.read_csv(significance_path)
    assert significance.empty
    assert significance.columns.tolist() == [
        "gene",
        "cell_type",
        "omnibus_fdr",
        "tested",
        "de_significant",
        "trajectory_cluster_significant",
        "largest_absolute_log2_fold_change",
        "largest_effect_age_bin",
    ]
    assert pd.read_csv(
        tmp_path / "trajectory_analysis" / "cross_cell_type_trajectory_clusters.csv"
    ).empty
    assert not (
        tmp_path / "trajectory_analysis" / "cell_type_trajectory_clusters.csv"
    ).exists()


def test_developmental_adult_effect_comparison_joins_raw_coefficients_and_expression_support(
    tmp_path,
) -> None:
    cell_type_dir = tmp_path / "cd14-monocyte"
    cell_type_dir.mkdir()
    developmental_dir = cell_type_dir / "developmental"
    developmental_dir.mkdir()
    pd.DataFrame({
        "gene": ["G1", "G2"],
        "baseMean": [25.0, 2.0],
        "log2FoldChange": [0.3, -0.2],
        "padj": [0.01, np.nan],
    }).to_csv(developmental_dir / "juvenile_age.csv", index=False)
    pd.DataFrame({
        "gene": ["G1", "G2"],
        "baseMean": [30.0, 3.0],
        "log2FoldChange": [0.4, -0.5],
        "padj": [0.02, 0.7],
    }).to_csv(developmental_dir / "adult_age.csv", index=False)
    (cell_type_dir / "run_metadata.json").write_text(json.dumps({
        "cell_type": "CD14 monocyte",
        "models": [
            {
                "model": "developmental", "status": "complete",
                "purpose": "developmental_adult_effect_comparison",
                "results_by_covariate": {
                    "juvenile_age": "developmental/juvenile_age.csv",
                    "adult_age": "developmental/adult_age.csv",
                },
                "developmental_age_range": {
                    "minimum_age_years_inclusive": 0,
                    "maximum_age_years_exclusive": 20,
                },
            },
        ],
    }))

    effects, support = build_developmental_adult_effect_comparison(tmp_path)

    assert effects["gene"].tolist() == ["G1", "G2"]
    assert effects["juvenile_log2_fold_change_per_year"].tolist() == [0.3, -0.2]
    assert effects["adult_log2_fold_change_per_year"].tolist() == [0.4, -0.5]
    assert effects["juvenile_base_mean"].tolist() == [25.0, 2.0]
    assert support.loc[0, "status"] == "complete"
    assert support.loc[0, "n_genes_with_finite_effects"] == 2
    assert support.loc[0, "n_genes_with_padj_in_both_models"] == 1
