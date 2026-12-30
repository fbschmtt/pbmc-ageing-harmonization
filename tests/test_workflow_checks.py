import hashlib
import json
from datetime import datetime, timezone

import pytest

from scripts.check_cell_type_reports import check_reports
from scripts.check_de_publication import check_publication
from scripts.check_publication_ownership import check_ownership
from scripts.check_synthetic_de import _check_sample_distance_outputs


@pytest.fixture
def cell_type_output(tmp_path):
    root = tmp_path / "analysis/per_type"
    directory = root / "blood-test-type/analysis"
    directory.mkdir(parents=True)
    for name in ("analysis.h5ad", "report.html", "executed.ipynb"):
        (directory / name).write_text("test output")
    (directory / "report.json").write_text(json.dumps({"cell_type": "Test type", "status": "complete"}))
    image = "site-assets/test-image.png"
    (directory / "site-assets").mkdir()
    (directory / image).write_bytes(b"test image bytes")
    (directory / "site-assets.json").write_text(json.dumps({
        "schemaVersion": 1, "cellType": "Test type", "image": image,
        "assets": {image: {"sha256": hashlib.sha256(b"test image bytes").hexdigest()}},
    }))
    manifest = {"status": "complete", "created_utc": datetime.now(timezone.utc).isoformat(),
                "failed_cell_types": [], "cell_types": [{"slug": "blood-test-type", "cell_type": "Test type",
                "status": "complete", "report_html_sha256": hashlib.sha256(b"test output").hexdigest()}]}
    (root / "cell_type_manifest_blood.json").write_text(json.dumps(manifest))
    return tmp_path, root / "cell_type_manifest_blood.json", directory


def test_cell_type_check_rejects_ignored_failures_and_stale_success(cell_type_output):
    outdir, manifest_path, _directory = cell_type_output
    check_reports(outdir, tissue="blood", cell_types="test-type")
    with pytest.raises(ValueError, match="selection differs"):
        check_reports(outdir, tissue="blood", cell_types="missing-type")
    with pytest.raises(ValueError, match="stale"):
        check_reports(outdir, tissue="blood", started_after=datetime.now(timezone.utc).timestamp() + 1)
    manifest = json.loads(manifest_path.read_text())
    manifest.update(status="partial", failed_cell_types=[{"slug": "another-type", "failed_stage": "report"}])
    manifest_path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="failed stages"):
        check_reports(outdir, tissue="blood")


def test_cell_type_check_requires_site_assets_and_rejects_changed_reports(cell_type_output):
    outdir, _, directory = cell_type_output
    (directory / "report.html").write_text("stale HTML from another run")
    with pytest.raises(ValueError, match="differs from its manifest"):
        check_reports(outdir, tissue="blood")
    (directory / "site-assets.json").unlink()
    with pytest.raises(ValueError, match="Missing cell-type deliverable"):
        check_reports(outdir, tissue="blood")


def test_complete_cell_type_requires_the_named_umap_image(cell_type_output):
    outdir, _, directory = cell_type_output
    assets_path = directory / "site-assets.json"
    assets = json.loads(assets_path.read_text())
    assets["image"] = None
    assets_path.write_text(json.dumps(assets))
    with pytest.raises(ValueError, match="Missing named UMAP"):
        check_reports(outdir, tissue="blood")


def test_de_publication_requires_all_three_stages_to_coexist(tmp_path):
    directory = tmp_path / "analysis/per_type/blood-test-type/differential_expression"
    (directory / "residual_wgcna").mkdir(parents=True)
    for name in ("diagnostics.json", "fraction_model_coefficients.tsv", "residual_wgcna/metadata.json",
                 "report.html", "executed.ipynb", "report_render.log"):
        (directory / name).write_text("test output")
    (directory / "run_metadata.json").write_text(json.dumps({"cell_type": "Test type"}))
    (directory / "merged.csv").write_text("gene,log2FoldChange\nTEST_GENE,0.25\n")
    check_publication(tmp_path)
    (directory / "merged.csv").unlink()
    with pytest.raises(ValueError, match="lost required artifacts"):
        check_publication(tmp_path)


def test_synthetic_trajectory_check_validates_distance_matrix_and_cross_study_pairs(tmp_path):
    import pandas as pd

    trajectory_dir = tmp_path / "analysis/blood/combined/trajectory"
    trajectory_dir.mkdir(parents=True)
    (trajectory_dir / "analysis_metadata.json").write_text(json.dumps({
        "pearson_residual_clustering": {
            "cross_cell_type": {
                "sample_distance_metric": "euclidean",
                "n_cross_study_sample_pairs": 1,
            },
        },
    }))
    pd.DataFrame(
        [[0.0, 2.5], [2.5, 0.0]], index=["a|1", "b|1"], columns=["a|1", "b|1"],
    ).to_csv(trajectory_dir / "cross_cell_type_sample_distance_matrix.csv", index_label="sample_key")
    pd.DataFrame([{
        "sample_key_1": "a|1", "study_1": "a", "sample_1": "1", "subject_1": "donor-a",
        "sample_key_2": "b|1", "study_2": "b", "sample_2": "1", "subject_2": "donor-b",
        "euclidean_distance": 2.5,
    }]).to_csv(
        trajectory_dir / "cross_cell_type_nearest_cross_study_pairs.csv", index=False,
    )

    _check_sample_distance_outputs(trajectory_dir)

    matrix_path = trajectory_dir / "cross_cell_type_sample_distance_matrix.csv"
    matrix = pd.read_csv(matrix_path, index_col="sample_key")
    matrix.iloc[0, 1] = 9.0
    matrix.to_csv(matrix_path, index_label="sample_key")
    with pytest.raises(SystemExit, match="symmetric"):
        _check_sample_distance_outputs(trajectory_dir)


@pytest.mark.parametrize('other', ['type/analysis', 'type/analysis/report.html'])
def test_publication_check_rejects_competing_sources_in_either_order(tmp_path, other):
    log = tmp_path / 'nextflow.log'
    first = f'PublishDir - publishing file: /work/a -[COPY]-> {tmp_path}/type/analysis/report.html\n'
    second = f'PublishDir - publishing file: /work/b -[COPY]-> {tmp_path}/{other}\n'
    for text in (first + second, second + first):
        log.write_text(text)
        with pytest.raises(ValueError, match='publications'):
            check_ownership(log, tmp_path)


def test_publication_check_accepts_retries_and_independent_files(tmp_path):
    log = tmp_path / 'nextflow.log'
    event = f'PublishDir - publishing file: /work/a -[COPY]-> {tmp_path}/type/analysis/report.html\n'
    log.write_text(event * 2 + f'PublishDir - publishing file: /work/b -[COPY]-> {tmp_path}/type/analysis/model\n')
    assert len(check_ownership(log, tmp_path)) == 2
    log.write_text('')
    with pytest.raises(ValueError, match='No Nextflow copy events'):
        check_ownership(log, tmp_path)


def test_residual_graph_check_requires_current_per_type_publication(tmp_path):
    from scripts.check_workflow_suite import check_residual_graphs

    analysis = tmp_path / 'analysis'
    (analysis / 'per_type/manifests').mkdir(parents=True)
    (analysis / 'residual_graphs').mkdir()
    records = []
    for tissue in ('blood', 'brain'):
        graph_id = f'{tissue}-test'
        (analysis / 'per_type/manifests' / f'{tissue}.json').write_text(
            json.dumps({'cell_types': [{'id': graph_id}]}),
        )
        old = analysis / 'residual_graphs' / graph_id
        old.mkdir()
        (old / 'residual_graph.gexf').write_text('stale')
        (old / 'manifest.json').write_text(json.dumps({'trajectory_clusters_provided': True}))
        records.append({'tissue': tissue, 'id': graph_id, 'status': 'complete',
                        'output': f'residual_graphs/{graph_id}'})
    manifest_path = analysis / 'residual_graphs/manifest.json'
    manifest_path.write_text(json.dumps({'status': 'complete', 'graphs': records}))
    with pytest.raises(ValueError, match='publication path'):
        check_residual_graphs(tmp_path)
    for record in records:
        record['output'] = f'per_type/{record["id"]}/residual_graph'
        current = analysis / record['output']
        current.mkdir(parents=True)
        (current / 'residual_graph.gexf').write_text('current')
        (current / 'manifest.json').write_text(json.dumps({'trajectory_clusters_provided': True}))
    manifest_path.write_text(json.dumps({'status': 'complete', 'graphs': records}))
    check_residual_graphs(tmp_path)
