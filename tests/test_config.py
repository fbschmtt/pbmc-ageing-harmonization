import copy
import json
from pathlib import Path

import pytest

from pbmc_pipeline.config import (
    AgeTrajectorySettings,
    ConfigurationError,
    ResidualWGCNASettings,
    load_configuration,
    read_json,
    validate_configuration,
    validate_document,
)

ROOT = Path(__file__).resolve().parents[1]


def test_configuration_is_complete():
    pipeline, studies, schema = load_configuration(ROOT, Path("config/pipeline.json"))
    assert set(studies["studies"]) == {
        "aida25", "aifi", "cima", "fachrul26", "nehar_belaid26", "onek1k", "perez22",
        "terekhova23", "terekhova26", "wang25", "fullard26", "catching26",
        "mathys23", "rohani26"
    }
    assert pipeline["schema_version"] == schema["schema_version"] == 1


def test_age_trajectory_report_and_clustering_choices_are_explicit_and_validated():
    pipeline, studies, schema = load_configuration(ROOT, Path("config/pipeline.json"))
    age_trajectory = pipeline["differential_expression"]["age_trajectory"]
    settings = AgeTrajectorySettings.from_mapping(age_trajectory)
    assert settings.to_mapping() == age_trajectory
    assert age_trajectory["minimum_bins"] == 7
    assert age_trajectory["cluster_fdr_threshold"] == 0.001
    assert age_trajectory["de_fdr_threshold"] == 0.05
    assert age_trajectory["max_clusters"] == 7
    assert age_trajectory["linkage_method"] == "ward"
    assert age_trajectory["distance_metric"] == "euclidean"
    assert age_trajectory["minimum_umap_trajectories"] == 4
    assert age_trajectory["residual_umap_neighbors"] == 50
    assert age_trajectory["report_top_n_genes"] == 30
    assert age_trajectory["cross_report_top_n_genes"] == 100
    assert pipeline["differential_expression"][
        "study_comparison_minimum_samples_per_bin"
    ] == 5
    assert pipeline["differential_expression"]["optional_covariate_minimum_coverage"] == 0.95
    assert pipeline["differential_expression"]["expression_atlas"]["minimum_study_cell_type_total_counts"] == 1_000_000
    wgcna = pipeline["cell_type_analysis"]["residual_wgcna"]
    assert ResidualWGCNASettings.from_mapping(wgcna).to_mapping() == wgcna
    assert wgcna["maximum_genes"] == 2000
    assert wgcna["minimum_module_size"] == 20

    input_sources = read_json(ROOT / pipeline["input_sources"])
    invalid = copy.deepcopy(pipeline)
    invalid["differential_expression"]["age_trajectory"]["umap_min_dist"] = 1.1
    with pytest.raises(ConfigurationError, match="umap_min_dist"):
        validate_configuration(invalid, studies, schema, input_sources)

    invalid_study_comparison = copy.deepcopy(pipeline)
    invalid_study_comparison["differential_expression"][
        "study_comparison_minimum_samples_per_bin"
    ] = 1
    with pytest.raises(ConfigurationError, match="study_comparison_minimum_samples_per_bin"):
        validate_configuration(invalid_study_comparison, studies, schema, input_sources)

    invalid_covariate_coverage = copy.deepcopy(pipeline)
    invalid_covariate_coverage["differential_expression"][
        "optional_covariate_minimum_coverage"
    ] = 1.1
    with pytest.raises(ConfigurationError, match="optional_covariate_minimum_coverage"):
        validate_configuration(invalid_covariate_coverage, studies, schema, input_sources)

    incomplete = age_trajectory.copy()
    incomplete.pop("umap_min_dist")
    with pytest.raises(ConfigurationError, match="missing=.*umap_min_dist"):
        AgeTrajectorySettings.from_mapping(incomplete)


def test_all_json_files_are_valid():
    for path in (ROOT / "config").glob("*.json"):
        with path.open(encoding="utf-8") as handle:
            assert isinstance(json.load(handle), dict)


def test_test_inputs_are_unique():
    pipeline, document, _ = load_configuration(ROOT, Path("config/pipeline.json"))
    names = [study["test_input"] for study in document["studies"].values()]
    assert len(names) == len(set(names))
    assert pipeline["test_input_root"] != "input_data"
    assert document["studies"]["wang25"]["conversion"]["test_source"].startswith(
        f'{pipeline["test_input_root"]}/'
    )


def test_new_cellxgene_studies_use_gene_symbol_columns():
    _, document, _ = load_configuration(ROOT, Path("config/pipeline.json"))
    for study_id in ("fachrul26", "perez22"):
        assert document["studies"][study_id]["features"] == {
            "source_column": "feature_name", "duplicate_policy": "sum"
        }


def test_perez_healthy_only_selection_is_explicitly_permitted_and_recorded():
    _, document, _ = load_configuration(ROOT, Path("config/pipeline.json"))
    perez = document["studies"]["perez22"]

    assert perez["preparation"]["allow_cell_subset"] is True
    assert "healthy cells only" in perez["provenance"]["selection"]


def test_configuration_rejects_invalid_feature_policy():
    pipeline, studies, schema = load_configuration(ROOT, Path("config/pipeline.json"))
    input_sources = read_json(ROOT / pipeline["input_sources"])
    broken = copy.deepcopy(studies)
    broken["studies"]["fachrul26"]["features"]["duplicate_policy"] = "keep"

    with pytest.raises(ConfigurationError, match="duplicate_policy"):
        validate_configuration(pipeline, broken, schema, input_sources)


def test_configuration_rejects_unmanifested_expression_input():
    pipeline, studies, schema = load_configuration(ROOT, Path("config/pipeline.json"))
    input_sources = read_json(ROOT / pipeline["input_sources"])
    broken = copy.deepcopy(input_sources)
    broken["artifacts"] = [
        artifact for artifact in broken["artifacts"] if "fachrul26" not in artifact["studies"]
    ]

    with pytest.raises(ConfigurationError, match="fachrul26"):
        validate_configuration(pipeline, studies, schema, broken)


def test_study_registry_schema_rejects_an_undeclared_field():
    _, studies, _ = load_configuration(ROOT, Path("config/pipeline.json"))
    broken = copy.deepcopy(studies)
    broken["studies"]["aifi"]["unexpected"] = True

    with pytest.raises(ConfigurationError, match="Additional properties"):
        validate_document(
            broken,
            read_json(ROOT / "config/studies.schema.json"),
            document_name="config/studies.json",
        )


def test_staged_analysis_config_needs_no_registries_and_preserves_digest(tmp_path):
    from pbmc_pipeline.config import config_digest, load_analysis_configuration

    pipeline = read_json(ROOT / "config/pipeline.json")
    pipeline["studies_config"] = "not-staged/studies.json"
    pipeline["obs_schema"] = "not-staged/schema.json"
    staged = tmp_path / "pipeline.json"
    staged.write_text(json.dumps(pipeline))
    loaded = load_analysis_configuration(staged)
    assert loaded == pipeline
    assert config_digest(loaded) == config_digest(pipeline)
    assert list(tmp_path.iterdir()) == [staged]


@pytest.mark.parametrize(("section", "key", "value", "message"), [
    ("cell_type_analysis", "min_cells", 1, "min_cells"),
    ("cell_type_analysis", "clustering", [], "clustering must be an object"),
    ("cell_type_analysis", "residual_wgcna", {}, "missing="),
    ("differential_expression", "alpha", 2, "alpha"),
    ("differential_expression", "abundance", None, "abundance must be an object"),
    ("differential_expression", "sample_inclusion", [], "sample_inclusion must be an object"),
    ("differential_expression", "age_trajectory", {}, "missing="),
])
def test_core_and_downstream_configuration_share_analysis_rules(tmp_path, section, key, value, message):
    from pbmc_pipeline.config import load_analysis_configuration

    pipeline, studies, schema = load_configuration(ROOT, Path("config/pipeline.json"))
    pipeline[section][key] = value
    staged = tmp_path / "pipeline.json"
    staged.write_text(json.dumps(pipeline))
    with pytest.raises(ConfigurationError, match=message):
        validate_configuration(pipeline, studies, schema)
    with pytest.raises(ConfigurationError, match=message):
        load_analysis_configuration(staged)


@pytest.mark.parametrize("document", [[], {}, {"schema_version": 2}])
def test_analysis_loader_rejects_missing_or_unsupported_schema(tmp_path, document):
    from pbmc_pipeline.config import load_analysis_configuration

    staged = tmp_path / "pipeline.json"
    staged.write_text(json.dumps(document))
    with pytest.raises(ConfigurationError, match="schema_version"):
        load_analysis_configuration(staged)


def test_analysis_loader_reports_malformed_json(tmp_path):
    from pbmc_pipeline.config import load_analysis_configuration

    staged = tmp_path / "pipeline.json"
    staged.write_text('{"schema_version":')
    with pytest.raises(ConfigurationError, match="pipeline.json: invalid JSON"):
        load_analysis_configuration(staged)


@pytest.mark.parametrize("value", [0, True, "ten"])
def test_clock_and_de_share_sample_inclusion_validation(tmp_path, value):
    from pbmc_pipeline.config import load_analysis_configuration

    pipeline = read_json(ROOT / "config/pipeline.json")
    pipeline["differential_expression"]["sample_inclusion"]["minimum_cells_per_pseudobulk_inclusive"] = value
    staged = tmp_path / "pipeline.json"
    staged.write_text(json.dumps(pipeline))
    for sections in (("age_clock",), ("differential_expression",)):
        with pytest.raises(ConfigurationError, match="minimum_cells_per_pseudobulk"):
            load_analysis_configuration(staged, sections=sections)


def test_clock_validation_only_requires_consumed_settings(tmp_path):
    from pbmc_pipeline.config import load_analysis_configuration

    pipeline = read_json(ROOT / "config/pipeline.json")
    spec = pipeline["differential_expression"]
    staged_document = {"schema_version": 1, "differential_expression": {
        "sample_inclusion": spec["sample_inclusion"],
    }, "tissues": pipeline["tissues"]}
    staged = tmp_path / "pipeline.json"
    staged.write_text(json.dumps(staged_document))
    assert load_analysis_configuration(staged, sections=("age_clock",)) == staged_document


@pytest.mark.parametrize("command", ["cell_type", "differential_expression", "age_clock", "de_diagnostics"])
def test_invalid_analysis_configuration_fails_before_reading_data(tmp_path, monkeypatch, command):
    from pbmc_pipeline import age_clock, cell_type, de_diagnostics, differential_expression

    pipeline = read_json(ROOT / "config/pipeline.json")
    pipeline["cell_type_analysis"]["min_cells"] = 1
    pipeline["differential_expression"]["sample_inclusion"]["minimum_cells_per_pseudobulk_inclusive"] = 0
    config = tmp_path / "pipeline.json"
    config.write_text(json.dumps(pipeline))
    missing = tmp_path / "missing.h5ad"
    output = tmp_path / "output"
    with pytest.raises(ConfigurationError):
        if command == "age_clock":
            age_clock.fit_age_clocks(missing, config, ["held-out"], cell_type_filter="cd14-monocyte")
        elif command == "de_diagnostics":
            de_diagnostics.prepare_de_diagnostics(missing, output, config)
        else:
            arguments = [command]
            if command == "cell_type":
                arguments += ["analyse"]
            arguments += ["--input", str(missing), "--config", str(config), "--output-dir", str(output),
                          "--tissue", "blood"]
            monkeypatch.setattr("sys.argv", arguments)
            {"cell_type": cell_type.main, "differential_expression": differential_expression.main}[command]()
    assert not output.exists()


@pytest.mark.parametrize(("key", "value"), [
    ("target_sum", 0), ("target_sum", float("inf")), ("hvg", []),
    ("exclude_vdj_regex", "["), ("random_seed", True),
    ("neighbors", {"n_neighbors": 50, "n_pcs": 0}), ("output_compression", "typo"),
])
def test_cell_type_processing_rules_apply_to_core_and_staged_configs(tmp_path, key, value):
    from pbmc_pipeline.config import load_analysis_configuration

    pipeline, studies, schema = load_configuration(ROOT, Path("config/pipeline.json"))
    pipeline["processing"][key] = value
    staged = tmp_path / "pipeline.json"
    staged.write_text(json.dumps(pipeline))
    with pytest.raises(ConfigurationError, match=key):
        validate_configuration(pipeline, studies, schema)
    with pytest.raises(ConfigurationError, match=key):
        load_analysis_configuration(staged, sections=("cell_type_analysis", "processing"))


@pytest.mark.parametrize(("field", "invalid"), [
    ("top_genes", 0), ("top_genes", True), ("max_padj", 0),
    ("max_padj", float("nan")), ("correlation_cutoff", 1.1),
    ("minimum_common_samples", 2),
])
def test_residual_graph_settings_reject_invalid_values(field, invalid):
    from pbmc_pipeline.config import ResidualGraphSettings

    settings = read_json(ROOT / "config/pipeline.json")["differential_expression"]["residual_graph"]
    settings[field] = invalid
    with pytest.raises(ConfigurationError, match=field):
        ResidualGraphSettings.from_mapping(settings)


def test_graph_settings_config_and_explicit_override(tmp_path):
    from pbmc_pipeline.config import resolve_residual_graph_settings

    pipeline = read_json(ROOT / "config/pipeline.json")
    pipeline["differential_expression"]["residual_graph"].update(
        top_genes=73, correlation_cutoff=0.6, minimum_common_samples=12
    )
    path = tmp_path / "pipeline.json"
    path.write_text(json.dumps(pipeline))
    settings = resolve_residual_graph_settings(path, correlation_cutoff=0.4)
    assert (settings.top_genes, settings.correlation_cutoff, settings.minimum_common_samples) == (73, 0.4, 12)
    with pytest.raises(ConfigurationError, match="correlation_cutoff"):
        resolve_residual_graph_settings(path, correlation_cutoff=-0.1)
    del pipeline["differential_expression"]["residual_graph"]["top_genes"]
    path.write_text(json.dumps(pipeline))
    with pytest.raises(ConfigurationError, match="top_genes"):
        resolve_residual_graph_settings(path)


def test_graph_make_routes_auto_and_explicit_overrides():
    import subprocess

    base = ['make', '-n', 'run-cross-type-residual-graph', 'CROSS_GRAPH_TYPES=blood-test']
    auto = subprocess.run(base, cwd=ROOT, check=True, text=True, capture_output=True).stdout
    assert '--cutoff' not in auto and '--minimum-samples' not in auto and '--top-genes' not in auto
    override = subprocess.run([*base, 'RESIDUAL_GRAPH_CUTOFF=0.6', 'CROSS_GRAPH_MIN_SAMPLES=20'],
                              cwd=ROOT, check=True, text=True, capture_output=True).stdout
    assert '--cutoff "0.6"' in override and '--minimum-samples "20"' in override
    assert '--top-genes' not in override


def test_graph_override_preflight_rejects_invalid_values_before_execution():
    import os
    import subprocess
    import sys

    command = [sys.executable, '-m', 'pbmc_pipeline.graph_preflight', '--config',
               str(ROOT / 'config/pipeline.json')]
    environment = dict(os.environ, PYTHONPATH=str(ROOT / 'src'))
    good = subprocess.run([*command, '--graph-cutoff', '0.5'], cwd=ROOT, env=environment,
                          text=True, capture_output=True, check=False)
    bad = subprocess.run([*command, '--graph-cutoff', '1.5'], cwd=ROOT, env=environment,
                         text=True, capture_output=True, check=False)
    assert good.returncode == 0
    assert bad.returncode != 0 and 'correlation_cutoff' in bad.stderr


def test_graph_override_make_preflight_precedes_workflow():
    import subprocess

    result = subprocess.run(
        ['make', '-n', 'run-all', 'RESIDUAL_GRAPH_CUTOFF=0.4',
         'OUTDIR=output/experiments/graph-make-dry-run'],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    assert result.stdout.index('pbmc_pipeline.graph_preflight') < result.stdout.index('scripts.run_workflow')
    assert '--graph-cutoff "0.4"' in result.stdout


@pytest.mark.parametrize('value', [0, -1, True, 1.5, '5', None])
def test_top_age_gene_count_is_validated(value, tmp_path):
    from pbmc_pipeline.config import load_analysis_configuration

    pipeline = read_json(ROOT / 'config/pipeline.json')
    pipeline['differential_expression']['top_age_gene_count'] = value
    path = tmp_path / 'pipeline.json'
    path.write_text(json.dumps(pipeline))
    with pytest.raises(ConfigurationError, match='top_age_gene_count'):
        load_analysis_configuration(path, sections=('differential_expression',))


def test_top_age_profile_make_uses_config_unless_overridden():
    import subprocess

    base = ['make', '-n', 'profile-top-age-genes', 'OUTDIR=output/test']
    default = subprocess.run(base, cwd=ROOT, check=True, text=True, capture_output=True).stdout
    override = subprocess.run([*base, 'TOP_AGE_GENE_COUNT=12'], cwd=ROOT, check=True,
                              text=True, capture_output=True).stdout
    assert '--top_age_gene_count' not in default
    assert '--top_age_gene_count "12"' in override


def test_batch_graph_make_target_and_cross_type_default_location():
    import subprocess

    batch = subprocess.run(['make', '-n', 'run-residual-graphs', 'OUTDIR=output/contract',
                            'RESIDUAL_GRAPH_TOP_GENES=42'], cwd=ROOT, check=True,
                           text=True, capture_output=True).stdout
    assert 'pbmc_pipeline.residual_graph_batch' in batch
    assert '--analysis-root "/work/output/contract/analysis"' in batch
    assert '--top-genes "42"' in batch
    assert 'ageing-trajectory-reports' not in batch
    cross = subprocess.run(['make', '-n', 'run-cross-type-residual-graph',
                            'OUTDIR=output/contract', 'CROSS_GRAPH_TYPES=blood-test'],
                           cwd=ROOT, check=True, text=True, capture_output=True).stdout
    assert '--output-dir "/work/output/contract/analysis/residual_graphs/cross_type"' in cross
