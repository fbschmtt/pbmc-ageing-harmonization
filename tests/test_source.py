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
