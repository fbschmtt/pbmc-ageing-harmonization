from __future__ import annotations

import gzip
import io
import logging
import tarfile

import anndata as ad
from scipy import sparse
from scipy.io import mmwrite

from pbmc_pipeline.source import _read_10x_tar


def _add_tar_member(archive: tarfile.TarFile, name: str, content: bytes) -> None:
    info = tarfile.TarInfo(name)
    info.size = len(content)
    archive.addfile(info, io.BytesIO(content))


def _gzip_tsv(*rows: tuple[str, ...]) -> bytes:
    content = "".join("\t".join(row) + "\n" for row in rows).encode()
    return gzip.compress(content)


def _gzip_matrix_market(values: tuple[int, ...]) -> bytes:
    matrix = sparse.coo_matrix(
        (values, (range(len(values)), [0] * len(values))),
        shape=(len(values), 1),
    )
    buffer = io.BytesIO()
    mmwrite(buffer, matrix)
    return gzip.compress(buffer.getvalue())


def test_read_10x_tar_intersects_gene_ids_and_reports_count_loss(tmp_path, caplog):
    caplog.set_level(logging.INFO, logger="pbmc_pipeline.source")
    archive_path = tmp_path / "GSE233321_RAW.tar"
    libraries = (
        (
            "GSE233321_GEX_JB0001",
            (("ENSG1", "C2ORF15"), ("ENSG2", "symbol_ENSG2")),
            (5, 3),
        ),
        (
            "GSE233321_GEX_JB0002",
            (("ENSG2", "symbol_ENSG2"), ("ENSG3", "C2orf15")),
            (2, 6),
        ),
    )
    with tarfile.open(archive_path, "w") as archive:
        for prefix, genes, counts in libraries:
            _add_tar_member(archive, f"{prefix}_barcodes.tsv.gz", _gzip_tsv(("AAAC-1",)))
            _add_tar_member(
                archive,
                f"{prefix}_features.tsv.gz",
                _gzip_tsv(*((gene, symbol, "Gene Expression") for gene, symbol in genes)),
            )
            _add_tar_member(
                archive,
                f"{prefix}_matrix.mtx.gz",
                _gzip_matrix_market(counts),
            )

    result = _read_10x_tar(archive_path)

    assert isinstance(result, ad.AnnData)
    assert result.obs_names.tolist() == ["JB0001__AAAC-1", "JB0002__AAAC-1"]
    assert result.var_names.tolist() == ["ENSG2"]
    assert result.var["gene_id"].tolist() == ["ENSG2"]
    assert result.X.toarray().ravel().tolist() == [3, 2]
    output = caplog.text
    assert "feature inventory libraries=2 unique_gene_id_counts={2: 2}" in output
    assert "union_gene_ids=3 intersection_gene_ids=1 union_gene_ids_dropped=2" in output
    assert "raw_counts_before=16 raw_counts_dropped=11 counts_fraction_dropped=0.687500" in output
    assert "library=GSE233321_GEX_JB0001" not in output
    assert "C2ORF15" not in output


def test_read_10x_tar_preserves_literal_na_and_leading_zero_ids(tmp_path):
    archive_path = tmp_path / "opaque_ids.tar"
    with tarfile.open(archive_path, "w") as archive:
        prefix = "GSE233321_GEX_JB0001"
        _add_tar_member(archive, f"{prefix}_barcodes.tsv.gz", _gzip_tsv(("NA",)))
        _add_tar_member(
            archive, f"{prefix}_features.tsv.gz",
            _gzip_tsv(("001", "GENE001", "Gene Expression"),
                      ("NA", "GENENA", "Gene Expression")),
        )
        _add_tar_member(archive, f"{prefix}_matrix.mtx.gz", _gzip_matrix_market((1, 2)))

    result = _read_10x_tar(archive_path)

    assert result.obs_names.tolist() == ["JB0001__NA"]
    assert result.var["gene_id"].tolist() == ["001", "NA"]
    assert result.var["gene_symbol"].tolist() == ["GENE001", "GENENA"]


def test_read_standalone_10x_triplet_joins_metadata_and_reads_counts(tmp_path):
    import pandas as pd
    from scipy.io import mmwrite

    from pbmc_pipeline.source import read_study_input, read_study_obs

    study_dir = tmp_path / "input"
    study_dir.mkdir()
    barcodes = study_dir / "barcodes.tsv"
    features = study_dir / "features.tsv"
    matrix = study_dir / "matrix.mtx"
    metadata = study_dir / "meta.tsv"
    barcodes.write_text("cellA\ncellB\n")
    features.write_text("g1\tGene1\ng2\tGene2\n")
    mmwrite(matrix, sparse.coo_matrix([[1, 0], [2, 3]]))
    pd.DataFrame({"cell": ["cellB", "cellA"], "label": ["B", "A"],
                  "nCount": [20, 10]}).to_csv(
        metadata, sep="\t", index=False
    )
    study = {"input_format": "10x_mtx", "input_files": {
        "barcodes": "input/barcodes.tsv", "features": "input/features.tsv",
        "matrix": "input/matrix.mtx", "metadata": "input/meta.tsv",
        "metadata_barcode_column": "cell",
    }}
    obs = read_study_obs(tmp_path, matrix, study)
    data = read_study_input(tmp_path, matrix, study)
    assert obs.index.tolist() == ["cellA", "cellB"]
    assert obs["label"].tolist() == ["A", "B"]
    assert obs["nCount"].tolist() == [10, 20]
    assert data.obs.equals(obs)
    assert data.var["feature_name"].tolist() == ["Gene1", "Gene2"]
    assert data.X.toarray().tolist() == [[1, 2], [0, 3]]


def test_standalone_10x_uses_configured_ensembl_gtf_for_id_only_features(tmp_path):
    import pandas as pd

    from pbmc_pipeline.source import read_study_input

    study_dir = tmp_path / "input"
    study_dir.mkdir()
    (study_dir / "barcodes.tsv").write_text("cellA\n")
    (study_dir / "features.tsv").write_text("ENSG00000000001\tENSG00000000001\nENSG00000000002\tENSG00000000002\n")
    mmwrite(study_dir / "matrix.mtx", sparse.coo_matrix([[1], [2]]))
    pd.DataFrame({"cell": ["cellA"]}).to_csv(study_dir / "meta.tsv", sep="\t", index=False)
    gtf = study_dir / "genes.gtf.gz"
    records = [
        '1\tEnsembl\tgene\t1\t10\t.\t+\t.\tgene_id "ENSG00000000001"; gene_name "GENE1";',
        '1\tEnsembl\ttranscript\t1\t10\t.\t+\t.\tgene_id "ENSG00000000001"; gene_name "GENE1";',
    ]
    with gzip.open(gtf, "wt", encoding="utf-8") as handle:
        handle.write("\n".join(records) + "\n")
    study = {"input_format": "10x_mtx", "input_files": {
        "barcodes": "input/barcodes.tsv", "features": "input/features.tsv",
        "matrix": "input/matrix.mtx", "metadata": "input/meta.tsv",
        "metadata_barcode_column": "cell",
        "feature_annotation": {"format": "ensembl_gtf", "path": "input/genes.gtf.gz"},
    }}

    result = read_study_input(tmp_path, study_dir / "matrix.mtx", study)

    assert result.var["gene_id"].tolist() == ["ENSG00000000001", "ENSG00000000002"]
    assert result.var["feature_name"].tolist() == ["GENE1", "ENSG00000000002"]
