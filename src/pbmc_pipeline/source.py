"""Read configured expression inputs, including 10x matrices held in tar archives."""
from __future__ import annotations

import gzip
import logging
import re
import tarfile
import tempfile
import warnings
from collections import Counter
from pathlib import Path

import anndata as ad
import pandas as pd
from scipy.io import mmread

LOGGER = logging.getLogger(__name__)


def read_study_input(root: Path, path: Path, study: dict) -> ad.AnnData:
    """Return an AnnData object without extracting an archive to disk."""
    if path.suffix != ".tar":
        return ad.read_h5ad(path)
    return _read_10x_tar(path)


def read_study_obs(root: Path, path: Path, study: dict) -> pd.DataFrame:
    """Read cell metadata without materializing an H5AD expression matrix."""
    del root, study
    if path.suffix == ".tar":
        return _read_10x_tar_obs(path)
    import h5py

    with h5py.File(path, "r") as source:
        return ad.io.read_elem(source["obs"])


def read_study_counts_as_x(root: Path, path: Path, study: dict) -> ad.AnnData:
    """Read an H5AD with only its configured count representation as X.

    A temporary H5AD uses HDF5 external links for the original metadata and
    selected count matrix. AnnData then loads one expression matrix instead of
    loading X, raw, and every layer before selecting counts.
    """
    counts_source = study["counts_source"]
    if path.suffix == ".tar":
        return read_study_input(root, path, study)

    import h5py

    source_path = path.resolve()
    with h5py.File(source_path, "r") as source:
        if counts_source == "X":
            matrix_path, var_path, varm_path = "/X", "/var", "/varm"
            keep_source_annotations = True
        elif counts_source == "raw":
            if "raw" not in source or "X" not in source["raw"]:
                raise ValueError("Configured raw counts are absent")
            matrix_path, var_path = "/raw/X", "/raw/var"
            varm_path = "/raw/varm" if "varm" in source["raw"] else None
            keep_source_annotations = False
        elif counts_source.startswith("layer:"):
            layer = counts_source.removeprefix("layer:")
            if not layer or "layers" not in source or layer not in source["layers"]:
                raise ValueError(f"Configured count layer is absent: {layer!r}")
            matrix_path, var_path, varm_path = f"/layers/{layer}", "/var", "/varm"
            keep_source_annotations = True
        else:
            raise ValueError(f"Unsupported counts_source: {counts_source}")

    with tempfile.TemporaryDirectory(prefix="pbmc-count-view-") as temporary_dir:
        view_path = Path(temporary_dir) / "counts-as-x.h5ad"
        with h5py.File(source_path, "r") as source, h5py.File(view_path, "w") as view:
            for key, value in source.attrs.items():
                view.attrs[key] = value
            view["X"] = h5py.ExternalLink(str(source_path), matrix_path)
            view["var"] = h5py.ExternalLink(str(source_path), var_path)
            if varm_path is not None and varm_path.lstrip("/") in source:
                view["varm"] = h5py.ExternalLink(str(source_path), varm_path)
            for key in source:
                if key in {"X", "layers", "raw", "var", "varm"}:
                    continue
                if not keep_source_annotations and key != "obs":
                    continue
                view[key] = h5py.ExternalLink(str(source_path), f"/{key}")
        return ad.read_h5ad(view_path)


def _read_10x_tar_obs(path: Path) -> pd.DataFrame:
    """Read barcodes and source metadata from a 10x archive without its matrix."""
    frames = []
    with tarfile.open(path) as archive:
        for prefix, _feature_member in _archive_prefixes(archive):
            subject_id = _subject_id(prefix)
            barcodes = _read_tsv_gz(archive, f"{prefix}_barcodes.tsv.gz").iloc[:, 0].astype(str)
            cell_ids = pd.Index([f"{subject_id}__{barcode}" for barcode in barcodes], name="cell_id")
            frames.append(pd.DataFrame(
                {"subject_id": subject_id, "barcode": barcodes.to_numpy()}, index=cell_ids
            ))
    if not frames:
        raise ValueError(f"No complete 10x Matrix Market triplets found in {path}")
    return pd.concat(frames, axis=0)


def _read_10x_tar(path: Path) -> ad.AnnData:
    """Read a 10x archive, holding at most one sample matrix in RAM at a time.

    Nehar-Belaid ships many subject triplets in one tar. Materializing all of
    them and then concatenating duplicated the entire expression payload in
    memory. Write each triplet to temporary H5AD and concatenate those files
    on disk; the final AnnData is then loaded as the one logical study input.
    """
    with tarfile.open(path) as archive, tempfile.TemporaryDirectory(prefix="pbmc-10x-tar-") as temporary:
        prefixes = _archive_prefixes(archive)
        if not prefixes:
            raise ValueError(f"No complete 10x Matrix Market triplets found in {path}")
        part_paths = []
        feature_rows_by_count = Counter()
        unique_ids_by_count = Counter()
        reference_prefix = None
        reference_gene_ids = None
        gene_id_mismatches = []
        c2orf15_by_library = {}
        for index, (prefix, feature_member) in enumerate(prefixes):
            subject_id = _subject_id(prefix)
            barcodes = _read_tsv_gz(archive, f"{prefix}_barcodes.tsv.gz").iloc[:, 0].astype(str)
            features = _read_tsv_gz(archive, feature_member)
            gene_ids = features.iloc[:, 0].astype(str)
            gene_symbols = features.iloc[:, 1].astype(str)
            gene_id_set = set(gene_ids)
            feature_rows = len(gene_ids)
            unique_gene_ids = len(gene_id_set)
            feature_rows_by_count[feature_rows] += 1
            unique_ids_by_count[unique_gene_ids] += 1
            LOGGER.info(
                "10x tar feature inventory library=%s feature_rows=%d "
                "unique_gene_ids=%d duplicate_gene_ids=%d",
                Path(prefix).name,
                feature_rows,
                unique_gene_ids,
                feature_rows - unique_gene_ids,
            )
            c2orf15_rows = gene_symbols.str.casefold().eq("c2orf15")
            c2orf15_pairs = sorted(set(zip(
                gene_ids[c2orf15_rows], gene_symbols[c2orf15_rows], strict=True
            )))
            c2orf15_by_library[Path(prefix).name] = c2orf15_pairs
            if c2orf15_pairs:
                LOGGER.info(
                    "10x tar C2ORF15 feature library=%s gene_id_symbol_pairs=%s",
                    Path(prefix).name,
                    c2orf15_pairs,
                )
            if reference_gene_ids is None:
                reference_prefix = prefix
                reference_gene_ids = gene_id_set
            else:
                missing_from_library = len(reference_gene_ids - gene_id_set)
                extra_in_library = len(gene_id_set - reference_gene_ids)
                if missing_from_library or extra_in_library:
                    gene_id_mismatches.append(
                        (prefix, missing_from_library, extra_in_library)
                    )
            matrix_member = archive.extractfile(f"{prefix}_matrix.mtx.gz")
            if matrix_member is None:
                raise ValueError(f"Archive member is not a file: {prefix}_matrix.mtx.gz")
            with matrix_member, gzip.GzipFile(fileobj=matrix_member) as compressed:
                matrix = mmread(compressed).tocsr().transpose().tocsr()
            var = pd.DataFrame(
                {
                    "gene_id": gene_ids.to_numpy(),
                    "gene_symbol": gene_symbols.to_numpy(),
                    "feature_type": (
                        features.iloc[:, 2].astype(str).to_numpy()
                        if features.shape[1] > 2
                        else ["Gene Expression"] * len(features)
                    ),
                },
                index=pd.Index(features.iloc[:, 0].astype(str).to_numpy()),
            )
            # Outer joins introduce missing values into these string columns.
            # Categoricals preserve those missing values without producing
            # mixed object arrays that h5py cannot serialize as strings.
            var = var.astype({column: "category" for column in var.columns})
            cell_ids = pd.Index([f"{subject_id}__{barcode}" for barcode in barcodes], name="cell_id")
            obs = pd.DataFrame({"subject_id": subject_id, "barcode": barcodes.to_numpy()}, index=cell_ids)
            part = ad.AnnData(X=matrix, obs=obs, var=var)
            part_path = Path(temporary) / f"part_{index:05d}.h5ad"
            part.write_h5ad(part_path, compression=None)
            part_paths.append(part_path)
            del part, matrix, obs, var, features, barcodes
        LOGGER.info(
            "10x tar gene-count distributions feature_rows=%s unique_gene_ids=%s",
            dict(sorted(feature_rows_by_count.items())),
            dict(sorted(unique_ids_by_count.items())),
        )
        if gene_id_mismatches:
            for prefix, missing_count, extra_count in gene_id_mismatches:
                LOGGER.warning(
                    "10x tar gene-ID universe differs from reference=%s library=%s "
                    "missing_vs_reference=%d extra_vs_reference=%d",
                    Path(reference_prefix).name,
                    Path(prefix).name,
                    missing_count,
                    extra_count,
                )
        else:
            LOGGER.info(
                "10x tar gene-ID universes match reference=%s libraries=%d",
                Path(reference_prefix).name,
                len(prefixes),
            )
        c2orf15_pairs = sorted({
            pair for pairs in c2orf15_by_library.values() for pair in pairs
        })
        if c2orf15_pairs:
            LOGGER.info(
                "10x tar C2ORF15 audit libraries_with_symbol=%d/%d "
                "unique_gene_id_symbol_pairs=%s",
                sum(bool(pairs) for pairs in c2orf15_by_library.values()),
                len(c2orf15_by_library),
                c2orf15_pairs,
            )
        else:
            LOGGER.info(
                "10x tar C2ORF15 audit no matching feature symbols found libraries=%d",
                len(c2orf15_by_library),
            )
        combined_path = Path(temporary) / "combined.h5ad"
        ad.experimental.concat_on_disk(
            part_paths, combined_path, join="outer", merge="first", index_unique=None,
            max_loaded_elems=10_000_000,
        )
        result = ad.read_h5ad(combined_path)
    # Keep the feature index distinct from ``var["gene_id"]``. Outer joins
    # can leave that annotation missing for genes absent from the first part.
    result.var_names.name = None
    return result


def _archive_prefixes(archive: tarfile.TarFile) -> list[tuple[str, str]]:
    """Find complete GEX triplets and warn about non-GEX/incomplete candidates."""
    barcode_suffix = "_barcodes.tsv.gz"
    matrix_suffix = "_matrix.mtx.gz"
    feature_suffixes = ("_features.tsv.gz", "_genes.tsv.gz")
    names = {member.name for member in archive.getmembers() if member.isfile()}
    prefixes = sorted(name.removesuffix(barcode_suffix) for name in names if name.endswith(barcode_suffix))
    complete = []
    skipped = []
    for prefix in prefixes:
        feature_member = next((f"{prefix}{suffix}" for suffix in feature_suffixes if f"{prefix}{suffix}" in names), None)
        if f"{prefix}{matrix_suffix}" not in names or feature_member is None:
            skipped.append(prefix)
        else:
            complete.append((prefix, feature_member))
    if skipped:
        warnings.warn(
            f"Skipping {len(skipped)} incomplete or non-GEX 10x candidates: {', '.join(skipped)}",
            UserWarning,
            stacklevel=2,
        )
    return complete


def _subject_id(prefix: str) -> str:
    match = re.search(r"_(JB\d+)$", Path(prefix).name)
    if match is None:
        raise ValueError(f"Cannot derive Nehar-Belaid subject ID from archive member prefix: {prefix}")
    return match.group(1)


def _read_tsv_gz(archive: tarfile.TarFile, member: str) -> pd.DataFrame:
    source = archive.extractfile(member)
    if source is None:
        raise ValueError(f"Archive member is not a file: {member}")
    with source, gzip.GzipFile(fileobj=source) as compressed:
        return pd.read_csv(compressed, sep="\t", header=None)
