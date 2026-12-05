from __future__ import annotations

import gzip
import io
import logging
import tarfile

import anndata as ad
import pandas as pd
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


def _gzip_matrix_market(rows: int, columns: int) -> bytes:
    matrix = sparse.coo_matrix(([1], ([0], [0])), shape=(rows, columns))
    buffer = io.BytesIO()
    mmwrite(buffer, matrix)
    return gzip.compress(buffer.getvalue())


def test_read_10x_tar_outer_join_writes_gene_annotations_and_reports_mismatches(tmp_path, caplog):
    caplog.set_level(logging.INFO, logger="pbmc_pipeline.source")
    archive_path = tmp_path / "GSE233321_RAW.tar"
    with tarfile.open(archive_path, "w") as archive:
        for prefix, genes in (
            (
                "GSE233321_GEX_JB0001",
                (("ENSG1", "C2ORF15"), ("ENSG2", "symbol_ENSG2")),
            ),
            (
                "GSE233321_GEX_JB0002",
                (("ENSG2", "symbol_ENSG2"), ("ENSG3", "C2orf15")),
            ),
        ):
            _add_tar_member(archive, f"{prefix}_barcodes.tsv.gz", _gzip_tsv(("AAAC-1",)))
            _add_tar_member(
                archive,
                f"{prefix}_features.tsv.gz",
                _gzip_tsv(*((gene, symbol, "Gene Expression") for gene, symbol in genes)),
            )
            _add_tar_member(
                archive,
                f"{prefix}_matrix.mtx.gz",
                _gzip_matrix_market(rows=len(genes), columns=1),
            )

    result = _read_10x_tar(archive_path)

    assert isinstance(result, ad.AnnData)
    assert result.obs_names.tolist() == ["JB0001__AAAC-1", "JB0002__AAAC-1"]
    assert result.var_names.tolist() == ["ENSG1", "ENSG2", "ENSG3"]
    assert result.var["gene_id"].iloc[:2].tolist() == ["ENSG1", "ENSG2"]
    assert pd.isna(result.var.loc["ENSG3", "gene_id"])
    output = caplog.text
    assert "feature_rows={2: 2}" in output
    assert "unique_gene_ids={2: 2}" in output
    assert "gene-ID universe differs from reference" in output
    assert "missing_vs_reference=1 extra_vs_reference=1" in output
    assert "('ENSG1', 'C2ORF15')" in output
    assert "('ENSG3', 'C2orf15')" in output
