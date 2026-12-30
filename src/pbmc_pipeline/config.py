from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import re
from dataclasses import asdict, dataclass, fields
from pathlib import Path
from typing import Any, ClassVar

from jsonschema import Draft202012Validator


class ConfigurationError(ValueError):
    """Raised when pipeline configuration is incomplete or inconsistent."""


@dataclass(frozen=True)
class ResidualWGCNASettings:
    """Validated settings for PyWGCNA on one cell type's pseudobulk residuals."""

    minimum_samples: int
    maximum_genes: int
    minimum_module_size: int
    soft_threshold_powers: list[int]
    scale_free_fit_threshold: float
    mean_connectivity_threshold: int
    module_eigengene_dissimilarity_threshold: float
    dynamic_tree_deep_split: int
    cmv_fdr_threshold: float

    def __post_init__(self) -> None:
        for name, minimum in (
            ("minimum_samples", 3),
            ("maximum_genes", 2),
            ("minimum_module_size", 2),
            ("mean_connectivity_threshold", 1),
        ):
            value = getattr(self, name)
            if not isinstance(value, int) or isinstance(value, bool) or value < minimum:
                raise ConfigurationError(
                    f"cell_type_analysis.residual_wgcna.{name} must be an integer of at least {minimum}"
                )
        if self.minimum_module_size > self.maximum_genes:
            raise ConfigurationError(
                "cell_type_analysis.residual_wgcna.minimum_module_size cannot exceed maximum_genes"
            )
        if (
            not isinstance(self.soft_threshold_powers, list)
            or not self.soft_threshold_powers
            or any(
                not isinstance(value, int) or isinstance(value, bool) or value < 1
                for value in self.soft_threshold_powers
            )
            or len(set(self.soft_threshold_powers)) != len(self.soft_threshold_powers)
        ):
            raise ConfigurationError(
                "cell_type_analysis.residual_wgcna.soft_threshold_powers must be a non-empty "
                "list of unique positive integers"
            )
        for name in ("scale_free_fit_threshold", "module_eigengene_dissimilarity_threshold", "cmv_fdr_threshold"):
            value = getattr(self, name)
            if not isinstance(value, (int, float)) or isinstance(value, bool) or not 0 < value < 1:
                raise ConfigurationError(
                    f"cell_type_analysis.residual_wgcna.{name} must be between 0 and 1"
                )
        if (
            not isinstance(self.dynamic_tree_deep_split, int)
            or isinstance(self.dynamic_tree_deep_split, bool)
            or not 0 <= self.dynamic_tree_deep_split <= 4
        ):
            raise ConfigurationError(
                "cell_type_analysis.residual_wgcna.dynamic_tree_deep_split must be an integer from 0 to 4"
            )

    @classmethod
    def from_mapping(cls, mapping: dict[str, Any]) -> ResidualWGCNASettings:
        expected = {field.name for field in fields(cls) if field.init}
        missing = sorted(expected - mapping.keys())
        unexpected = sorted(mapping.keys() - expected)
        if missing or unexpected:
            raise ConfigurationError(
                "cell_type_analysis.residual_wgcna must define exactly the settings "
                f"in the configuration model (missing={missing}, unexpected={unexpected})"
            )
        return cls(**mapping)

    def to_mapping(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class ResidualGraphSettings:
    """Validated defaults shared by per-type and cross-type graph exports."""

    top_genes: int
    max_padj: float
    correlation_cutoff: float
    minimum_common_samples: int

    def __post_init__(self) -> None:
        for name, minimum in (("top_genes", 1), ("minimum_common_samples", 3)):
            value = getattr(self, name)
            if not isinstance(value, int) or isinstance(value, bool) or value < minimum:
                raise ConfigurationError(f"differential_expression.residual_graph.{name} must be an integer of at least {minimum}")
        for name in ("max_padj", "correlation_cutoff"):
            value = getattr(self, name)
            if (not isinstance(value, (int, float)) or isinstance(value, bool)
                    or not math.isfinite(value) or not 0 <= value <= 1
                    or (name == "max_padj" and value == 0)):
                raise ConfigurationError(f"differential_expression.residual_graph.{name} must be between 0 and 1 (max_padj must be positive)")

    @classmethod
    def from_mapping(cls, mapping: dict[str, Any]) -> ResidualGraphSettings:
        expected = {field.name for field in fields(cls)}
        missing, unexpected = sorted(expected - mapping.keys()), sorted(mapping.keys() - expected)
        if missing or unexpected:
            raise ConfigurationError(f"differential_expression.residual_graph has missing={missing}, unexpected={unexpected}")
        return cls(**mapping)


def resolve_residual_graph_settings(config_path: Path, **overrides: Any) -> ResidualGraphSettings:
    """Load tracked graph defaults and apply explicitly provided overrides."""
    pipeline = load_analysis_configuration(config_path, sections=("differential_expression",))
    values = dict(pipeline["differential_expression"]["residual_graph"])
    values.update({key: value for key, value in overrides.items() if value is not None})
    return ResidualGraphSettings.from_mapping(values)


@dataclass(frozen=True)
class AgeTrajectorySettings:
    """Validated, typed view of the required age-trajectory pipeline settings."""

    bin_width_years: int
    minimum_samples_per_bin: int
    minimum_bins: int
    reference_bin_start_age: int
    strict_age_cutoff_exclusive: int
    cross_cell_type_residual_minimum_sample_coverage: float
    cluster_fdr_threshold: float
    de_fdr_threshold: float
    max_clusters: int
    linkage_method: str
    distance_metric: str
    umap_neighbors: int
    minimum_umap_trajectories: int
    umap_min_dist: float
    report_top_n_genes: int
    cross_report_top_n_genes: int
    random_state: int
    minimum_shared_bins: int
    residual_pca_components: int
    residual_umap_neighbors: int
    residual_hdbscan_min_cluster_size: int
    residual_hdbscan_min_samples: int
    residual_hdbscan_cluster_selection_method: str
    residual_pc_hdbscan_components: int
    residual_leiden_neighbors: int
    residual_leiden_resolutions: list[float]
    residual_leiden_min_clusters: int
    residual_marker_max_clusters: int

    LINKAGE_METHODS: ClassVar[frozenset[str]] = frozenset({
        "single", "complete", "average", "weighted", "centroid", "median", "ward",
    })
    DISTANCE_METRICS: ClassVar[frozenset[str]] = frozenset({
        "euclidean", "cityblock", "cosine", "correlation",
    })

    def __post_init__(self) -> None:
        positive_ints = (
            "bin_width_years", "minimum_samples_per_bin", "minimum_bins",
            "max_clusters", "umap_neighbors", "minimum_umap_trajectories",
            "report_top_n_genes", "cross_report_top_n_genes", "minimum_shared_bins",
            "residual_pca_components", "residual_umap_neighbors",
            "residual_hdbscan_min_cluster_size", "residual_hdbscan_min_samples",
            "residual_pc_hdbscan_components", "residual_leiden_neighbors",
            "residual_leiden_min_clusters", "residual_marker_max_clusters",
        )
        for name in positive_ints:
            value = getattr(self, name)
            minimum = 2 if name in {
                "minimum_samples_per_bin", "minimum_bins", "max_clusters",
                "umap_neighbors", "residual_umap_neighbors", "minimum_umap_trajectories",
                "minimum_shared_bins", "residual_leiden_neighbors",
                "residual_hdbscan_min_cluster_size",
                "residual_leiden_min_clusters",
            } else 1
            if not isinstance(value, int) or isinstance(value, bool) or value < minimum:
                raise ConfigurationError(
                    f"differential_expression.age_trajectory.{name} "
                    f"must be an integer of at least {minimum}"
                )
        if (
            not isinstance(self.reference_bin_start_age, int)
            or isinstance(self.reference_bin_start_age, bool)
            or self.reference_bin_start_age < 0
        ):
            raise ConfigurationError(
                "differential_expression.age_trajectory.reference_bin_start_age "
                "must be a non-negative integer"
            )
        if (
            not isinstance(self.strict_age_cutoff_exclusive, int)
            or isinstance(self.strict_age_cutoff_exclusive, bool)
            or self.strict_age_cutoff_exclusive <= self.reference_bin_start_age
            or (
                self.strict_age_cutoff_exclusive - self.reference_bin_start_age
            ) % self.bin_width_years != 0
        ):
            raise ConfigurationError(
                "differential_expression.age_trajectory.strict_age_cutoff_exclusive "
                "must be greater than reference_bin_start_age and align with bin_width_years"
            )
        if (
            not isinstance(self.cross_cell_type_residual_minimum_sample_coverage, (int, float))
            or isinstance(self.cross_cell_type_residual_minimum_sample_coverage, bool)
            or not 0 < self.cross_cell_type_residual_minimum_sample_coverage <= 1
        ):
            raise ConfigurationError(
                "differential_expression.age_trajectory."
                "cross_cell_type_residual_minimum_sample_coverage must be in (0, 1]"
            )
        for name in ("cluster_fdr_threshold", "de_fdr_threshold"):
            value = getattr(self, name)
            if not isinstance(value, (int, float)) or isinstance(value, bool) or not 0 < value < 1:
                raise ConfigurationError(
                    f"differential_expression.age_trajectory.{name} must be between 0 and 1"
                )
        if not isinstance(self.linkage_method, str) or self.linkage_method not in self.LINKAGE_METHODS:
            raise ConfigurationError(
                "differential_expression.age_trajectory.linkage_method is not supported"
            )
        if not isinstance(self.distance_metric, str) or self.distance_metric not in self.DISTANCE_METRICS:
            raise ConfigurationError(
                "differential_expression.age_trajectory.distance_metric is not supported"
            )
        if self.linkage_method in {"ward", "centroid", "median"} and self.distance_metric != "euclidean":
            raise ConfigurationError(
                "Ward, centroid, and median linkage require the Euclidean distance metric"
            )
        if (
            not isinstance(self.residual_leiden_resolutions, list)
            or not self.residual_leiden_resolutions
            or any(
                not isinstance(value, (int, float))
                or isinstance(value, bool)
                or value <= 0
                for value in self.residual_leiden_resolutions
            )
            or len(set(self.residual_leiden_resolutions)) != len(self.residual_leiden_resolutions)
        ):
            raise ConfigurationError(
                "differential_expression.age_trajectory.residual_leiden_resolutions "
                "must be a non-empty list of unique positive numbers"
            )
        if (
            not isinstance(self.residual_hdbscan_cluster_selection_method, str)
            or self.residual_hdbscan_cluster_selection_method not in {"eom", "leaf"}
        ):
            raise ConfigurationError(
                "differential_expression.age_trajectory."
                "residual_hdbscan_cluster_selection_method must be 'eom' or 'leaf'"
            )
        if (
            not isinstance(self.umap_min_dist, (int, float))
            or isinstance(self.umap_min_dist, bool)
            or not 0 <= self.umap_min_dist <= 1
        ):
            raise ConfigurationError(
                "differential_expression.age_trajectory.umap_min_dist must be between 0 and 1"
            )
        if not isinstance(self.random_state, int) or isinstance(self.random_state, bool) or self.random_state < 0:
            raise ConfigurationError(
                "differential_expression.age_trajectory.random_state must be a non-negative integer"
            )

    @classmethod
    def from_mapping(cls, mapping: dict[str, Any]) -> AgeTrajectorySettings:
        expected = {field.name for field in fields(cls) if field.init}
        missing = sorted(expected - mapping.keys())
        unexpected = sorted(mapping.keys() - expected)
        if missing or unexpected:
            raise ConfigurationError(
                "differential_expression.age_trajectory must define exactly the settings "
                f"in the configuration model (missing={missing}, unexpected={unexpected})"
            )
        return cls(**mapping)

    def to_mapping(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class ExpressionAtlasSettings:
    """Validated settings for descriptive cross-cell-type expression summaries."""

    minimum_study_cell_type_total_counts: int
    cpm_pseudocount: float
    minimum_studies_per_cell_type: int
    minimum_studies_per_technology: int
    minimum_cpm_for_clustering: float
    max_clusters: int
    report_top_n_genes: int
    umap_neighbors: int
    umap_pca_components: int
    umap_min_dist: float
    random_state: int

    def __post_init__(self) -> None:
        for name, minimum in (
            ("minimum_study_cell_type_total_counts", 1),
            ("minimum_studies_per_cell_type", 2),
            ("minimum_studies_per_technology", 2),
            ("max_clusters", 2),
            ("report_top_n_genes", 1),
            ("umap_neighbors", 2),
            ("umap_pca_components", 1),
        ):
            value = getattr(self, name)
            if not isinstance(value, int) or isinstance(value, bool) or value < minimum:
                raise ConfigurationError(
                    f"differential_expression.expression_atlas.{name} "
                    f"must be an integer of at least {minimum}"
                )
        for name in ("cpm_pseudocount", "minimum_cpm_for_clustering"):
            value = getattr(self, name)
            if not isinstance(value, (int, float)) or isinstance(value, bool) or value <= 0:
                raise ConfigurationError(
                    f"differential_expression.expression_atlas.{name} must be positive"
                )
        if (
            not isinstance(self.umap_min_dist, (int, float))
            or isinstance(self.umap_min_dist, bool)
            or not 0 <= self.umap_min_dist <= 1
        ):
            raise ConfigurationError(
                "differential_expression.expression_atlas.umap_min_dist must be between 0 and 1"
            )
        if not isinstance(self.random_state, int) or isinstance(self.random_state, bool) or self.random_state < 0:
            raise ConfigurationError(
                "differential_expression.expression_atlas.random_state must be a non-negative integer"
            )

    @classmethod
    def from_mapping(cls, mapping: dict[str, Any]) -> ExpressionAtlasSettings:
        expected = {field.name for field in fields(cls) if field.init}
        missing = sorted(expected - mapping.keys())
        unexpected = sorted(mapping.keys() - expected)
        if missing or unexpected:
            raise ConfigurationError(
                "differential_expression.expression_atlas must define exactly the settings "
                f"in the configuration model (missing={missing}, unexpected={unexpected})"
            )
        return cls(**mapping)

    def to_mapping(self) -> dict[str, Any]:
        return asdict(self)


def read_json(path: Path) -> dict[str, Any]:
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def load_configuration(root: Path, pipeline_path: Path) -> tuple[dict, dict, dict]:
    pipeline = read_json(root / pipeline_path)
    studies = read_json(root / pipeline["studies_config"])
    schema = read_json(root / pipeline["obs_schema"])
    input_sources_path = pipeline.get("input_sources")
    if not isinstance(input_sources_path, str) or not input_sources_path:
        raise ConfigurationError("pipeline.input_sources must be a non-empty path")
    input_sources = read_json(root / input_sources_path)
    validate_document(
        studies,
        read_json(root / "config/studies.schema.json"),
        document_name=str(pipeline["studies_config"]),
    )
    validate_document(
        input_sources,
        read_json(root / "config/input_sources.schema.json"),
        document_name=str(input_sources_path),
    )
    validate_configuration(pipeline, studies, schema, input_sources)
    return pipeline, studies, schema


def validate_document(document: dict, schema: dict, *, document_name: str) -> None:
    """Raise one actionable error when a configuration document violates its schema."""
    errors = sorted(Draft202012Validator(schema).iter_errors(document), key=lambda error: list(error.path))
    if not errors:
        return
    error = errors[0]
    location = ".".join(str(part) for part in error.absolute_path) or "<root>"
    raise ConfigurationError(f"{document_name}:{location}: {error.message}")


def _configuration_object(document: dict, key: str, parent: str = "pipeline") -> dict:
    value = document.get(key)
    if not isinstance(value, dict):
        raise ConfigurationError(f"{parent}.{key} must be an object")
    return value


def load_analysis_configuration(
    path: Path, *, sections: tuple[str, ...] = ("cell_type_analysis", "differential_expression"),
) -> dict:
    """Validate a staged pipeline file without opening study registries or input data.

    Callers select the sections they consume. Age clocks share DE sample-inclusion
    rules but do not require DE fitting or trajectory settings. Return the original
    document unchanged so configuration digests and scientific defaults are stable.
    """
    try:
        pipeline = read_json(path)
    except json.JSONDecodeError as error:
        raise ConfigurationError(f"{path}: invalid JSON: {error.msg}") from error
    if not isinstance(pipeline, dict) or pipeline.get("schema_version") != 1:
        raise ConfigurationError("Only configuration schema_version 1 is supported")
    _validate_tissue_settings(pipeline.get("tissues"))
    for section in sections:
        if section == "cell_type_analysis":
            _validate_cell_type_analysis(_configuration_object(pipeline, section))
        elif section == "differential_expression":
            _validate_differential_expression(
                _configuration_object(pipeline, section),
                tissue_names=set(pipeline["tissues"]),
            )
        elif section == "age_clock":
            spec = _configuration_object(pipeline, "differential_expression")
            _validate_sample_inclusion(spec)
        elif section == "integration_benchmark":
            _validate_integration_benchmark(_configuration_object(pipeline, section), pipeline)
        elif section == "processing":
            _validate_analysis_processing(_configuration_object(pipeline, section))
        else:
            raise ValueError(f"Unknown analysis configuration section: {section!r}")
    return pipeline


def _validate_analysis_processing(processing: dict) -> None:
    target_sum = processing.get("target_sum")
    if (
        not isinstance(target_sum, (int, float)) or isinstance(target_sum, bool)
        or not math.isfinite(target_sum) or target_sum <= 0
    ):
        raise ConfigurationError("processing.target_sum must be a finite positive number")
    _configuration_object(processing, "hvg", "processing")
    harmony = _configuration_object(processing, "harmony", "processing")
    epsilon_harmony = harmony.get("epsilon_harmony")
    if (
        not isinstance(epsilon_harmony, (int, float))
        or isinstance(epsilon_harmony, bool)
        or not math.isfinite(epsilon_harmony)
        or epsilon_harmony <= 0
    ):
        raise ConfigurationError("processing.harmony.epsilon_harmony must be a finite positive number")
    max_iter_harmony = harmony.get("max_iter_harmony")
    if (
        not isinstance(max_iter_harmony, int)
        or isinstance(max_iter_harmony, bool)
        or max_iter_harmony < 1
    ):
        raise ConfigurationError("processing.harmony.max_iter_harmony must be a positive integer")
    expression = processing.get("exclude_vdj_regex")
    if not isinstance(expression, str):
        raise ConfigurationError("processing.exclude_vdj_regex must be a regular expression string")
    try:
        re.compile(expression)
    except re.error as error:
        raise ConfigurationError(f"processing.exclude_vdj_regex is invalid: {error}") from error
    seed = processing.get("random_seed")
    if not isinstance(seed, int) or isinstance(seed, bool) or seed < 0:
        raise ConfigurationError("processing.random_seed must be a non-negative integer")
    if "output_compression" not in processing or processing["output_compression"] not in (None, "gzip", "lzf"):
        raise ConfigurationError("processing.output_compression must be null, 'gzip', or 'lzf'")
    for key in ("n_neighbors", "n_pcs"):
        value = _configuration_object(processing, "neighbors", "processing").get(key)
        if not isinstance(value, int) or isinstance(value, bool) or value < 2:
            raise ConfigurationError(f"processing.neighbors.{key} must be an integer of at least 2")


def _validate_tissue_settings(tissues: object) -> None:
    if not isinstance(tissues, dict) or not tissues:
        raise ConfigurationError("tissues must define at least one tissue")
    prefix_owners: dict[str, str] = {}
    for tissue, settings in tissues.items():
        if not isinstance(tissue, str) or not re.fullmatch(r"[a-z][a-z0-9_]*", tissue):
            raise ConfigurationError(f"Invalid tissue key: {tissue!r}")
        if not isinstance(settings, dict):
            raise ConfigurationError(f"tissues.{tissue} must be an object")
        if settings.get("cell_type_column") != "harmonized_celltype":
            raise ConfigurationError(f"tissues.{tissue}.cell_type_column must be harmonized_celltype")
        abundance_parent = settings.get("abundance_parent", {"mode": "cell_type_hierarchy"})
        if not isinstance(abundance_parent, dict) or abundance_parent.get("mode") not in {
            "cell_type_hierarchy", "tissue",
        }:
            raise ConfigurationError(
                f"tissues.{tissue}.abundance_parent.mode must be 'cell_type_hierarchy' or 'tissue'"
            )
        if abundance_parent["mode"] == "tissue" and not str(abundance_parent.get("label", "")).strip():
            raise ConfigurationError(f"tissues.{tissue}.abundance_parent.label must be non-empty")
        if (abundance_parent["mode"] == "cell_type_hierarchy"
                and "mapping" in abundance_parent
                and (not isinstance(abundance_parent["mapping"], str)
                     or not abundance_parent["mapping"].strip())):
            raise ConfigurationError(f"tissues.{tissue}.abundance_parent.mapping must be non-empty")
        groupby = settings.get("pseudobulk_groupby")
        if (not isinstance(groupby, list) or not groupby or len(set(groupby)) != len(groupby)
                or "sample" not in groupby or settings["cell_type_column"] not in groupby):
            raise ConfigurationError(
                f"tissues.{tissue}.pseudobulk_groupby must uniquely include sample and its cell_type_column"
            )
        prefix = settings.get("merge_artifact_prefix", f"{tissue}_")
        if not isinstance(prefix, str):
            raise ConfigurationError(f"tissues.{tissue}.merge_artifact_prefix must be a string")
        # Merged data and provenance share namespaces on case-insensitive mounts.
        owner = prefix_owners.setdefault(prefix.casefold(), tissue)
        if owner != tissue:
            raise ConfigurationError(
                f"merge_artifact_prefix {prefix!r} collides for tissues {owner} and {tissue}"
            )


def tissue_settings(pipeline: dict, tissue: str) -> dict:
    """Return validated configuration for one tissue."""
    try:
        return pipeline["tissues"][tissue]
    except (KeyError, TypeError) as error:
        raise ConfigurationError(f"No tissue configuration for {tissue!r}") from error


def _validate_cell_type_analysis(cell_type_analysis: dict) -> None:
    if not isinstance(cell_type_analysis.get("analysis_version"), int) or cell_type_analysis["analysis_version"] < 1:
        raise ConfigurationError("cell_type_analysis.analysis_version must be a positive integer")
    if not isinstance(cell_type_analysis.get("min_cells"), int) or cell_type_analysis["min_cells"] < 3:
        raise ConfigurationError("cell_type_analysis.min_cells must be an integer of at least 3")
    minimum_cluster_fraction_denominator = cell_type_analysis.get(
        "min_cluster_fraction_denominator_cells"
    )
    if (
        not isinstance(minimum_cluster_fraction_denominator, int)
        or isinstance(minimum_cluster_fraction_denominator, bool)
        or minimum_cluster_fraction_denominator < 1
    ):
        raise ConfigurationError(
            "cell_type_analysis.min_cluster_fraction_denominator_cells "
            "must be a positive integer"
        )
    clustering = _configuration_object(cell_type_analysis, "clustering", "cell_type_analysis")
    if clustering.get("method") != "leiden":
        raise ConfigurationError("cell_type_analysis.clustering.method must be 'leiden'")
    if not isinstance(clustering.get("resolution"), (int, float)) or clustering["resolution"] <= 0:
        raise ConfigurationError("cell_type_analysis.clustering.resolution must be positive")
    integration = _configuration_object(cell_type_analysis, "integration", "cell_type_analysis")
    if integration.get("method") != "harmony":
        raise ConfigurationError("cell_type_analysis.integration.method must be 'harmony'")
    if integration.get("batch_key") != "study":
        raise ConfigurationError("cell_type_analysis.integration.batch_key must be 'study'")
    if integration.get("adjusted_basis") != "X_pca_harmony":
        raise ConfigurationError(
            "cell_type_analysis.integration.adjusted_basis must be 'X_pca_harmony'"
        )
    residual_wgcna = cell_type_analysis.get("residual_wgcna")
    if not isinstance(residual_wgcna, dict):
        raise ConfigurationError("cell_type_analysis.residual_wgcna must be an object")
    ResidualWGCNASettings.from_mapping(residual_wgcna)
    parent_map = cell_type_analysis.get("l2_parent_l1")
    if not isinstance(parent_map, dict) or not parent_map or not all(
        isinstance(l2, str) and l2 and isinstance(l1, str) and l1
        for l2, l1 in parent_map.items()
    ):
        raise ConfigurationError("cell_type_analysis.l2_parent_l1 must map non-empty L2 labels to L1 labels")
    provenance = cell_type_analysis.get("l2_parent_l1_provenance")
    if not isinstance(provenance, str) or not provenance:
        raise ConfigurationError("cell_type_analysis.l2_parent_l1_provenance must be non-empty")


def _validate_differential_expression(
    differential_expression: dict, *, study_ids: set[str] | None = None,
    tissue_names: set[str] | None = None,
) -> None:
    _validate_sample_inclusion(differential_expression, study_ids=study_ids)
    if differential_expression.get("method") != "pydeseq2":
        raise ConfigurationError("differential_expression.method must be 'pydeseq2'")
    expected_de_design = "~ study_site + age + sex + log10_total_counts"
    if differential_expression.get("per_study_design") != expected_de_design:
        raise ConfigurationError(
            "differential_expression.per_study_design must be "
            f"'{expected_de_design}'"
        )
    if differential_expression.get("merged_design") != expected_de_design:
        raise ConfigurationError(
            "differential_expression.merged_design must be "
            f"'{expected_de_design}'"
        )
    if differential_expression.get("age_term") != "age":
        raise ConfigurationError("differential_expression.age_term must be 'age'")
    top_age_gene_count = differential_expression.get("top_age_gene_count")
    if (not isinstance(top_age_gene_count, int) or isinstance(top_age_gene_count, bool)
            or top_age_gene_count < 1):
        raise ConfigurationError("differential_expression.top_age_gene_count must be a positive integer")
    abundance = _configuration_object(differential_expression, "abundance", "differential_expression")
    minimum_fraction_denominator = abundance.get("min_fraction_denominator_cells")
    if (
        not isinstance(minimum_fraction_denominator, int)
        or isinstance(minimum_fraction_denominator, bool)
        or minimum_fraction_denominator < 1
    ):
        raise ConfigurationError(
            "differential_expression.abundance.min_fraction_denominator_cells "
            "must be a positive integer"
        )
    fraction_model = _configuration_object(abundance, "fraction_model", "differential_expression.abundance")
    bootstrap_replicates = fraction_model.get("binomial_bootstrap_replicates")
    if (
        not isinstance(bootstrap_replicates, int)
        or isinstance(bootstrap_replicates, bool)
        or bootstrap_replicates < 1
    ):
        raise ConfigurationError(
            "differential_expression.abundance.fraction_model."
            "binomial_bootstrap_replicates must be a positive integer"
        )
    bootstrap_seed = fraction_model.get("binomial_bootstrap_seed")
    if not isinstance(bootstrap_seed, int) or isinstance(bootstrap_seed, bool):
        raise ConfigurationError(
            "differential_expression.abundance.fraction_model."
            "binomial_bootstrap_seed must be an integer"
        )
    residual_graph = _configuration_object(differential_expression, "residual_graph", "differential_expression")
    ResidualGraphSettings.from_mapping(residual_graph)
    age_trajectory = differential_expression.get("age_trajectory")
    if not isinstance(age_trajectory, dict):
        raise ConfigurationError(
            "differential_expression.age_trajectory must be an object"
        )
    trajectory_settings = AgeTrajectorySettings.from_mapping(age_trajectory)
    study_comparison_minimum = differential_expression.get(
        "study_comparison_minimum_samples_per_bin"
    )
    if (
        not isinstance(study_comparison_minimum, int)
        or isinstance(study_comparison_minimum, bool)
        or study_comparison_minimum < 2
    ):
        raise ConfigurationError(
            "differential_expression."
            "study_comparison_minimum_samples_per_bin must be an integer of at least 2"
        )
    expression_atlas = differential_expression.get("expression_atlas")
    if not isinstance(expression_atlas, dict):
        raise ConfigurationError(
            "differential_expression.expression_atlas must be an object"
        )
    ExpressionAtlasSettings.from_mapping(expression_atlas)
    reference_start = trajectory_settings.reference_bin_start_age
    bin_width = trajectory_settings.bin_width_years
    inclusion = _configuration_object(differential_expression, "sample_inclusion", "differential_expression")
    minimum_age = inclusion.get("minimum_age_years_inclusive")
    if reference_start != minimum_age or reference_start % bin_width:
        raise ConfigurationError(
            "differential_expression.age_trajectory reference bin must start at the "
            "minimum included age and align with bin_width_years"
        )
    optional_covariates = differential_expression.get("optional_covariates_by_tissue")
    if not isinstance(optional_covariates, dict):
        raise ConfigurationError(
            "differential_expression.optional_covariates_by_tissue must be an object"
        )
    expected_tissues = tissue_names if tissue_names is not None else set(optional_covariates)
    if set(optional_covariates) != expected_tissues:
        raise ConfigurationError(
            "differential_expression.optional_covariates_by_tissue must define every configured tissue"
        )
    for tissue, values in optional_covariates.items():
        if (not isinstance(values, list) or not all(isinstance(value, str) for value in values)
                or len(values) != len(set(values))):
            raise ConfigurationError(
                f"differential_expression.optional_covariates_by_tissue.{tissue} must be a unique string list"
            )
    minimum_covariate_coverage = differential_expression.get(
        "optional_covariate_minimum_coverage"
    )
    if (
        not isinstance(minimum_covariate_coverage, (int, float))
        or isinstance(minimum_covariate_coverage, bool)
        or not math.isfinite(minimum_covariate_coverage)
        or not 0 < minimum_covariate_coverage <= 1
    ):
        raise ConfigurationError(
            "differential_expression.optional_covariate_minimum_coverage must be in (0, 1]"
        )
    developmental_comparison = differential_expression.get("developmental_adult_comparison")
    if not isinstance(developmental_comparison, dict):
        raise ConfigurationError(
            "differential_expression.developmental_adult_comparison must be an object"
        )
    developmental_minimum_age = developmental_comparison.get("minimum_age_years_inclusive")
    developmental_maximum_age = developmental_comparison.get("maximum_age_years_exclusive")
    if (
        not isinstance(developmental_minimum_age, (int, float))
        or isinstance(developmental_minimum_age, bool)
        or developmental_minimum_age < 0
        or not isinstance(developmental_maximum_age, (int, float))
        or isinstance(developmental_maximum_age, bool)
        or developmental_maximum_age <= developmental_minimum_age
    ):
        raise ConfigurationError(
            "differential_expression.developmental_adult_comparison must define "
            "non-negative minimum_age_years_inclusive and a larger "
            "maximum_age_years_exclusive"
        )
    alpha = differential_expression.get("alpha")
    if not isinstance(alpha, (int, float)) or not 0 < alpha < 1:
        raise ConfigurationError("differential_expression.alpha must be between 0 and 1")
    if developmental_maximum_age < minimum_age:
        raise ConfigurationError(
            "differential_expression.developmental_adult_comparison maximum age "
            "must reach the adult-analysis minimum age"
        )


def _validate_sample_inclusion(
    differential_expression: dict, *, study_ids: set[str] | None = None,
) -> None:
    inclusion = _configuration_object(differential_expression, "sample_inclusion", "differential_expression")
    minimum_age = inclusion.get("minimum_age_years_inclusive")
    if (
        not isinstance(minimum_age, (int, float))
        or isinstance(minimum_age, bool)
        or not math.isfinite(minimum_age) or minimum_age < 0
    ):
        raise ConfigurationError(
            "differential_expression.sample_inclusion.minimum_age_years_inclusive "
            "must be a non-negative number"
        )
    minimum_cells = inclusion.get("minimum_cells_per_pseudobulk_inclusive")
    if (
        not isinstance(minimum_cells, int)
        or isinstance(minimum_cells, bool)
        or minimum_cells < 1
    ):
        raise ConfigurationError(
            "differential_expression.sample_inclusion.minimum_cells_per_pseudobulk_inclusive "
            "must be a positive integer"
        )
    excluded_subject_prefixes = inclusion.get("exclude_subject_prefixes_by_study", {})
    if not isinstance(excluded_subject_prefixes, dict) or any(
        (study_ids is not None and study_id not in study_ids)
        or not isinstance(study_id, str) or not study_id
        or not isinstance(prefixes, list)
        or not prefixes
        or any(not isinstance(prefix, str) or not prefix for prefix in prefixes)
        for study_id, prefixes in excluded_subject_prefixes.items()
    ):
        raise ConfigurationError(
            "differential_expression.sample_inclusion.exclude_subject_prefixes_by_study "
            "must map configured study IDs to non-empty lists of subject prefixes"
        )
    diagnosis_fields = inclusion.get("exclude_positive_diagnosis_fields_by_study", {})
    if not isinstance(diagnosis_fields, dict) or any(
        (study_ids is not None and study_id not in study_ids)
        or not isinstance(study_id, str) or not study_id
        or not isinstance(columns, list) or not columns
        or any(not isinstance(column, str) or not column for column in columns)
        for study_id, columns in diagnosis_fields.items()
    ):
        raise ConfigurationError(
            "differential_expression.sample_inclusion.exclude_positive_diagnosis_fields_by_study "
            "must map configured study IDs to non-empty field lists"
        )


def _validate_integration_benchmark(benchmark: dict, pipeline: dict) -> None:
    max_benchmark_cells = benchmark.get("max_cells")
    if max_benchmark_cells is not None and (
        not isinstance(max_benchmark_cells, int) or isinstance(max_benchmark_cells, bool)
        or max_benchmark_cells < 1
    ):
        raise ConfigurationError("integration_benchmark.max_cells must be a positive integer")
    tissue_settings = benchmark.get("tissues")
    if not isinstance(tissue_settings, dict) or not tissue_settings:
        raise ConfigurationError("integration_benchmark.tissues must be a non-empty object")
    references = pipeline.get("annotation_references", {})
    for tissue, settings in tissue_settings.items():
        if tissue not in pipeline.get("tissues", {}) or not isinstance(settings, dict):
            raise ConfigurationError(
                f"integration_benchmark.tissues.{tissue} must name a configured tissue and be an object"
            )
        reference_name = settings.get("reference")
        if reference_name not in references:
            raise ConfigurationError(
                f"integration_benchmark.tissues.{tissue}.reference must name a configured annotation reference"
            )
        reference = references[reference_name]
        required_text = ("reference_column", "reference_label", "prediction_label")
        if any(not isinstance(settings.get(key), str) or not settings[key] for key in required_text):
            raise ConfigurationError(
                f"integration_benchmark.tissues.{tissue} requires non-empty reference_column, "
                "reference_label, and prediction_label"
            )
        if reference.get("kind") == "pretrained":
            if settings["prediction_label"] not in reference.get("model_keys", {}):
                raise ConfigurationError(
                    f"integration_benchmark.tissues.{tissue}.prediction_label must name a configured model level"
                )
        elif reference.get("kind") == "train":
            if settings["prediction_label"] != reference.get("label_column"):
                raise ConfigurationError(
                    f"integration_benchmark.tissues.{tissue}.prediction_label must match the trained reference label_column"
                )
        else:
            raise ConfigurationError(
                f"integration_benchmark.tissues.{tissue} uses an unsupported annotation reference"
            )
    methods = benchmark.get("methods")
    if not isinstance(methods, list) or not methods:
        raise ConfigurationError("integration_benchmark.methods must be a non-empty list")
    names = [method.get("name") for method in methods if isinstance(method, dict)]
    if len(names) != len(methods) or len(set(names)) != len(names) or not all(
        isinstance(name, str) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name)
        for name in names
    ):
        raise ConfigurationError(
            "integration_benchmark.methods must have unique filesystem-safe names"
        )
    if not all(isinstance(method, dict) for method in methods):
        raise ConfigurationError("integration_benchmark.methods entries must be objects")
    for method in methods:
        method_type = method.get("method")
        if method_type == "harmony":
            if method.get("batch_key") != "study":
                raise ConfigurationError(
                    "integration_benchmark Harmony methods must use batch_key 'study'"
                )
            if method.get("adjusted_basis") != "X_pca_harmony":
                raise ConfigurationError(
                    "integration_benchmark Harmony methods must use adjusted_basis 'X_pca_harmony'"
                )
        elif method_type == "none":
            if method.get("basis") != "X_pca":
                raise ConfigurationError(
                    "integration_benchmark unintegrated methods must use basis 'X_pca'"
                )
        elif method_type == "scanorama":
            if method.get("batch_key") != "study" or method.get("basis") != "X_pca":
                raise ConfigurationError(
                    "integration_benchmark Scanorama methods must use study batches and basis 'X_pca'"
                )
            if method.get("adjusted_basis") != "X_scanorama":
                raise ConfigurationError(
                    "integration_benchmark Scanorama methods must use adjusted_basis 'X_scanorama'"
                )
        elif method_type == "bbknn":
            if method.get("batch_key") != "study" or method.get("basis") != "X_pca":
                raise ConfigurationError(
                    "integration_benchmark BBKNN methods must use study batches and basis 'X_pca'"
                )
            if not isinstance(method.get("neighbors_within_batch"), int) or method[
                "neighbors_within_batch"
            ] < 1:
                raise ConfigurationError(
                    "integration_benchmark BBKNN neighbors_within_batch must be positive"
                )
        else:
            raise ConfigurationError(
                "integration_benchmark method must be harmony, none, scanorama, or bbknn"
            )


def validate_annotation_references(pipeline: dict) -> None:
    """Validate configured supplied or trainable CellTypist references."""
    references = pipeline.get("annotation_references")
    if not isinstance(references, dict) or not references:
        raise ConfigurationError("annotation_references must be a non-empty object")
    for name, reference in references.items():
        if (not isinstance(name, str) or re.fullmatch(r"[a-z][a-z0-9_]*", name) is None
                or not isinstance(reference, dict)):
            raise ConfigurationError("annotation reference names and entries must be valid")
        prefix = reference.get("label_prefix")
        if not isinstance(prefix, str) or re.fullmatch(r"[a-z][a-z0-9_]*", prefix) is None:
            raise ConfigurationError(f"annotation reference {name}: invalid label_prefix")
        if reference.get("tissue") not in pipeline.get("tissues", {}):
            raise ConfigurationError(f"annotation reference {name}: invalid tissue")
        kind = reference.get("kind")
        if kind == "pretrained":
            keys = reference.get("model_keys")
            if not isinstance(keys, dict) or not keys or any(
                not isinstance(key, str) or key not in pipeline.get("models", {})
                for key in keys.values()
            ):
                raise ConfigurationError(f"annotation reference {name}: invalid model_keys")
            if reference.get("canonical_prediction") not in keys:
                raise ConfigurationError(
                    f"annotation reference {name}: canonical_prediction must name a configured model level"
                )
        elif kind == "train":
            for key in ("reference_study", "label_column"):
                if not isinstance(reference.get(key), str) or not reference[key].strip():
                    raise ConfigurationError(f"annotation reference {name}: invalid {key}")
            inputs = reference.get("inputs")
            if (not isinstance(inputs, list) or not inputs
                    or any(not isinstance(path, str) or not path for path in inputs)
                    or len(set(inputs)) != len(inputs)):
                raise ConfigurationError(f"annotation reference {name}: invalid inputs")
            for key, minimum in (("max_cells", len(inputs)), ("random_seed", 0),
                                 ("top_genes_per_class", 1)):
                value = reference.get(key)
                if not isinstance(value, int) or isinstance(value, bool) or value < minimum:
                    raise ConfigurationError(f"annotation reference {name}: invalid {key}")
            features = reference.get("features")
            if (not isinstance(features, dict)
                    or features.get("duplicate_policy") not in {"sum", "error"}
                    or not isinstance(features.get("source_column"), str)
                    or not features["source_column"]):
                raise ConfigurationError(f"annotation reference {name}: invalid features")
            if reference.get("counts_source") != "X":
                raise ConfigurationError(f"annotation reference {name}: only X counts are supported")
            if reference.get("canonical_prediction") != reference.get("label_column"):
                raise ConfigurationError(
                    f"annotation reference {name}: canonical_prediction must match its trained model label_column"
                )
        else:
            raise ConfigurationError(f"annotation reference {name}: invalid kind")



def validate_configuration(
    pipeline: dict,
    studies: dict,
    schema: dict,
    input_sources: dict | None = None,
) -> None:
    if pipeline.get("schema_version") != 1 or studies.get("schema_version") != 1:
        raise ConfigurationError("Only configuration schema_version 1 is supported")
    if not studies.get("studies"):
        raise ConfigurationError("No studies are configured")
    validate_annotation_references(pipeline)
    test_inputs: list[str] = []
    merge = pipeline.get("merge", {})
    pseudobulk = merge.get("pseudobulk", {})
    if pseudobulk.get("sample_subject_relationship") != "one_to_one":
        raise ConfigurationError(
            "merge.pseudobulk.sample_subject_relationship must be 'one_to_one'"
        )
    _validate_tissue_settings(pipeline.get("tissues"))
    cell_type_analysis = pipeline.get("cell_type_analysis", {})
    for tissue, settings in pipeline["tissues"].items():
        parent = settings.get("abundance_parent", {"mode": "cell_type_hierarchy"})
        if parent["mode"] != "cell_type_hierarchy":
            continue
        mapping_name = parent.get("mapping", "l2_parent_l1")
        mapping = cell_type_analysis.get(mapping_name)
        if not isinstance(mapping, dict) or not mapping or not all(
            isinstance(label, str) and label.strip() and isinstance(group, str) and group.strip()
            for label, group in mapping.items()
        ):
            raise ConfigurationError(
                f"tissues.{tissue}.abundance_parent references invalid "
                f"cell_type_analysis.{mapping_name} mapping"
            )
    configured_tissues = set(pipeline["tissues"])
    study_tissues = {study.get("tissue") for study in studies.get("studies", {}).values()}
    if not study_tissues.issubset(configured_tissues):
        raise ConfigurationError(
            f"Studies use tissues without pipeline configuration: {sorted(study_tissues - configured_tissues)}"
        )
    pseudobulk_metadata = schema.get("pseudobulk_metadata")
    if (
        not isinstance(pseudobulk_metadata, list)
        or not pseudobulk_metadata
        or len(set(pseudobulk_metadata)) != len(pseudobulk_metadata)
        or not set(pseudobulk_metadata).issubset(schema.get("required", {}))
    ):
        raise ConfigurationError(
            "obs_schema.pseudobulk_metadata must be a non-empty, unique list "
            "of harmonized observation contract columns"
        )
    single_cell = merge.get("single_cell", {})
    if single_cell.get("gene_join") not in {"inner"}:
        raise ConfigurationError("merge.single_cell.gene_join currently supports only 'inner'")
    _validate_integration_benchmark(_configuration_object(pipeline, "integration_benchmark"), pipeline)
    if pipeline.get("cell_type_analysis"):
        _validate_analysis_processing(_configuration_object(pipeline, "processing"))
        _validate_cell_type_analysis(_configuration_object(pipeline, "cell_type_analysis"))
    if pipeline.get("differential_expression"):
        _validate_differential_expression(
            _configuration_object(pipeline, "differential_expression"),
            study_ids=set(studies["studies"]),
            tissue_names=set(pipeline["tissues"]),
        )

    for study_id, study in studies["studies"].items():
        if not isinstance(study_id, str) or re.fullmatch(r"[a-z][a-z0-9_]*", study_id) is None:
            raise ConfigurationError(f"Invalid study ID: {study_id!r}")
        missing_keys = {"input", "test_input", "publication_doi", "counts_source", "preparation", "annotation"} - study.keys()
        if missing_keys:
            raise ConfigurationError(f"{study_id}: missing keys {sorted(missing_keys)}")
        if not isinstance(study["input"], str) or not study["input"]:
            raise ConfigurationError(f"{study_id}: input must be a non-empty path")
        if not isinstance(study["test_input"], str) or not study["test_input"]:
            raise ConfigurationError(f"{study_id}: test_input must be a non-empty filename")
        publication_doi = study["publication_doi"]
        if (
            not isinstance(publication_doi, str)
            or not re.fullmatch(r"10\.[^/]+/.+", publication_doi)
        ):
            raise ConfigurationError(f"{study_id}: publication_doi must be a DOI string")
        shards = study.get("shards")
        if shards is None:
            test_inputs.append(study["test_input"])
        else:
            if not isinstance(shards, list) or not shards or not all(isinstance(s, dict) for s in shards):
                raise ConfigurationError(f"{study_id}: shards must be a non-empty list")
            ids = [s.get("id") for s in shards]
            inputs = [s.get("input") for s in shards]
            fixtures = [s.get("test_input") for s in shards]
            if (any(not isinstance(s, str) or re.fullmatch(r"[a-z][a-z0-9_]*", s) is None for s in ids)
                    or len(set(ids)) != len(ids)):
                raise ConfigurationError(f"{study_id}: shard IDs must be unique identifiers")
            if (any(not isinstance(s, str) or not s for s in inputs + fixtures)
                    or len(set(inputs)) != len(inputs) or len(set(fixtures)) != len(fixtures)):
                raise ConfigurationError(f"{study_id}: shard inputs and fixtures must be unique paths")
            if inputs[0] != study["input"] or fixtures[0] != study["test_input"]:
                raise ConfigurationError(f"{study_id}: first shard must match input and test_input")
            if study.get("conversion"):
                raise ConfigurationError(f"{study_id}: conversion of sharded studies is not supported")
            test_inputs.extend(fixtures)
        counts_source = study["counts_source"]
        if not isinstance(counts_source, str) or not counts_source:
            raise ConfigurationError(f"{study_id}: counts_source must be a non-empty string")
        if counts_source not in {"X", "raw"} and not counts_source.startswith("layer:"):
            raise ConfigurationError(f"{study_id}: unsupported counts_source {counts_source!r}")
        if counts_source == "layer:":
            raise ConfigurationError(f"{study_id}: layer counts_source must name a layer")

        features = study.get("features", {})
        if not isinstance(features, dict):
            raise ConfigurationError(f"{study_id}: features must be an object")
        source_column = features.get("source_column")
        if source_column is not None and (not isinstance(source_column, str) or not source_column):
            raise ConfigurationError(f"{study_id}: features.source_column must be a non-empty string")
        duplicate_policy = features.get("duplicate_policy", "error")
        if duplicate_policy not in {"error", "sum"}:
            raise ConfigurationError(
                f"{study_id}: features.duplicate_policy must be 'error' or 'sum'"
            )
        split = features.get("split")
        if split is not None and (
            not isinstance(split, dict)
            or not isinstance(split.get("separator"), str)
            or not isinstance(split.get("index"), int)
        ):
            raise ConfigurationError(
                f"{study_id}: features.split requires string separator and integer index"
            )

        if not isinstance(study["preparation"].get("adapter"), str):
            raise ConfigurationError(f"{study_id}: preparation.adapter must be a string")
        adapter = study["preparation"]["adapter"]
        if importlib.util.find_spec(f"pbmc_pipeline.studies.{adapter}") is None:
            raise ConfigurationError(f"{study_id}: preparation adapter module does not exist: {adapter}")
        if not isinstance(study["preparation"].get("dependencies", []), list):
            raise ConfigurationError(f"{study_id}: preparation.dependencies must be a list")
        if not all(isinstance(path, str) and path for path in study["preparation"].get("dependencies", [])):
            raise ConfigurationError(f"{study_id}: preparation.dependencies must contain paths")
        if not isinstance(study["preparation"].get("allow_cell_subset", False), bool):
            raise ConfigurationError(f"{study_id}: preparation.allow_cell_subset must be a boolean")

        annotation = study["annotation"]
        if not isinstance(annotation, dict) or annotation.get("method") != "celltypist":
            raise ConfigurationError(f"{study_id}: annotation.method must be celltypist")
        levels = annotation.get("levels")
        reference_name = annotation.get("reference", "blood")
        reference = pipeline["annotation_references"].get(reference_name)
        if reference is None:
            raise ConfigurationError(f"{study_id}: unknown annotation reference {reference_name!r}")
        if reference["tissue"] != study.get("tissue"):
            raise ConfigurationError(f"{study_id}: annotation reference tissue does not match study")
        if reference["kind"] == "pretrained":
            if (not isinstance(levels, list) or not levels
                    or not set(levels).issubset({"l1", "l2", "l3"})):
                raise ConfigurationError(
                    f"{study_id}: pretrained CellTypist annotations require levels l1, l2, or l3"
                )
            if not set(levels).issubset(reference["model_keys"]):
                raise ConfigurationError(f"{study_id}: annotation reference lacks configured levels")
            if reference["canonical_prediction"] not in levels:
                raise ConfigurationError(
                    f"{study_id}: annotation levels must include its reference's canonical_prediction"
                )
        elif levels is not None:
            raise ConfigurationError(
                f"{study_id}: trained-reference annotations use the configured model label without levels"
            )
        conversion = study.get("conversion")
        if conversion is not None:
            if not isinstance(conversion, dict):
                raise ConfigurationError(f"{study_id}: conversion must be an object")
            required_conversion = {"source", "test_source", "output", "format", "assay"}
            missing_conversion = required_conversion - conversion.keys()
            if missing_conversion:
                raise ConfigurationError(
                    f"{study_id}: conversion missing keys {sorted(missing_conversion)}"
                )
            if not all(isinstance(conversion[key], str) and conversion[key] for key in required_conversion):
                raise ConfigurationError(f"{study_id}: conversion values must be non-empty strings")

    for name, reference in pipeline["annotation_references"].items():
        if reference["kind"] != "train":
            continue
        study = studies["studies"].get(reference["reference_study"])
        if study is None:
            raise ConfigurationError(f"annotation reference {name}: reference study is not registered")
        inputs = [shard["input"] for shard in study.get("shards", [])] or [study["input"]]
        if inputs != reference["inputs"]:
            raise ConfigurationError(f"annotation reference {name}: inputs differ from reference study shards")

    if len(test_inputs) != len(set(test_inputs)):
        raise ConfigurationError("Study test_input filenames must be unique")
    artifact_ids = [
        f"{study_id}__{shard['id']}" if study.get("shards") else study_id
        for study_id, study in studies["studies"].items()
        for shard in (study.get("shards") or [{}])
    ]
    if len(artifact_ids) != len(set(artifact_ids)):
        raise ConfigurationError("Study and shard output identifiers must be unique")

    if input_sources is not None:
        _validate_input_sources(studies, input_sources)


def _validate_input_sources(studies: dict, input_sources: dict) -> None:
    if input_sources.get("schema_version") != 1:
        raise ConfigurationError("Only input_sources schema_version 1 is supported")
    artifacts = input_sources.get("artifacts")
    if not isinstance(artifacts, list):
        raise ConfigurationError("input_sources.artifacts must be a list")

    study_ids = set(studies["studies"])
    artifact_ids: set[str] = set()
    paths_by_study: dict[str, set[str]] = {study_id: set() for study_id in study_ids}
    for artifact in artifacts:
        if not isinstance(artifact, dict):
            raise ConfigurationError("input_sources artifacts must be objects")
        artifact_id = artifact.get("id")
        artifact_studies = artifact.get("studies")
        artifact_path = artifact.get("path")
        if not isinstance(artifact_id, str) or not artifact_id:
            raise ConfigurationError("input_sources artifact ids must be non-empty strings")
        if artifact_id in artifact_ids:
            raise ConfigurationError(f"Duplicate input_sources artifact id: {artifact_id}")
        artifact_ids.add(artifact_id)
        if not isinstance(artifact_studies, list) or not artifact_studies:
            raise ConfigurationError(f"{artifact_id}: studies must be a non-empty list")
        unknown = set(artifact_studies) - study_ids
        if unknown:
            raise ConfigurationError(f"{artifact_id}: unknown studies {sorted(unknown)}")
        if not isinstance(artifact_path, str) or not artifact_path:
            raise ConfigurationError(f"{artifact_id}: path must be a non-empty string")
        for study_id in artifact_studies:
            paths_by_study[study_id].add(artifact_path)

    for study_id, study in studies["studies"].items():
        if not paths_by_study[study_id]:
            raise ConfigurationError(f"{study_id}: no input_sources artifact is declared")
        expression_path = study.get("conversion", {}).get("source", study["input"])
        if expression_path not in paths_by_study[study_id]:
            raise ConfigurationError(
                f"{study_id}: expression input is absent from input_sources: {expression_path}"
            )
        missing_shards = {shard["input"] for shard in study.get("shards", [])} - paths_by_study[study_id]
        if missing_shards:
            raise ConfigurationError(f"{study_id}: shard inputs absent from input_sources: {sorted(missing_shards)}")
        missing_dependencies = set(study["preparation"].get("dependencies", [])) - paths_by_study[study_id]
        if missing_dependencies:
            raise ConfigurationError(
                f"{study_id}: preparation dependencies absent from input_sources: "
                f"{sorted(missing_dependencies)}"
            )


def config_digest(*documents: dict) -> str:
    payload = json.dumps(documents, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()
