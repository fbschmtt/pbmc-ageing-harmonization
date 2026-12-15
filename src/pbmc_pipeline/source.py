"""Read configured expression inputs, including 10x matrices held in tar archives."""
from __future__ import annotations

import gzip
import logging
import re
import tarfile
import tempfile
import warnings
from pathlib import Path

import anndata as ad
import pandas as pd
from scipy.io import mmread

from .gene_annotations import read_ensembl_gtf

LOGGER = logging.getLogger(__name__)


def read_study_input(root: Path, path: Path, study: dict) -> ad.AnnData:
    """Return an AnnData object without extracting an archive to disk."""
    if study.get("input_format") == "10x_mtx" and path.suffix != ".h5ad":
        return _read_10x_mtx(root, study)
    if path.suffix != ".tar":
        return ad.read_h5ad(path)
    return _read_10x_tar(path)


def read_study_obs(root: Path, path: Path, study: dict) -> pd.DataFrame:
    """Read cell metadata without materializing an H5AD expression matrix."""
    if study.get("input_format") == "10x_mtx" and path.suffix != ".h5ad":
        return _read_10x_mtx_obs(root, study)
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
    if study.get("input_format") == "10x_mtx" and path.suffix != ".h5ad":
        return _read_10x_mtx(root, study)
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

        # Determine the shared feature universe before loading any expression
        # matrix. Feature tables are small, so a second pass over them avoids
        # retaining all per-library gene lists alongside the large matrices.
        unique_ids_by_count = {}
        reference_prefix = None
        reference_gene_ids = None
        common_gene_ids = None
        union_gene_ids = set()
        for prefix, feature_member in prefixes:
            features = _read_tsv_gz(archive, feature_member)
            gene_ids = features.iloc[:, 0].astype(str)
            gene_id_set = set(gene_ids)
            unique_gene_ids = len(gene_id_set)
            unique_ids_by_count[unique_gene_ids] = unique_ids_by_count.get(unique_gene_ids, 0) + 1
            if reference_gene_ids is None:
                reference_prefix = prefix
                reference_gene_ids = gene_id_set
                common_gene_ids = set(gene_id_set)
            else:
                common_gene_ids.intersection_update(gene_id_set)
            union_gene_ids.update(gene_id_set)
            del features, gene_ids, gene_id_set

        LOGGER.info(
            "10x tar feature inventory libraries=%d unique_gene_id_counts=%s",
            len(prefixes),
            dict(sorted(unique_ids_by_count.items())),
        )

        if not common_gene_ids:
            raise ValueError(f"10x matrices in {path} have no shared gene IDs")

        part_paths = []
        total_counts = 0
        dropped_counts = 0
        for index, (prefix, feature_member) in enumerate(prefixes):
            subject_id = _subject_id(prefix)
            barcodes = _read_tsv_gz(archive, f"{prefix}_barcodes.tsv.gz").iloc[:, 0].astype(str)
            features = _read_tsv_gz(archive, feature_member)
            gene_ids = features.iloc[:, 0].astype(str)
            gene_symbols = features.iloc[:, 1].astype(str)
            matrix_member = archive.extractfile(f"{prefix}_matrix.mtx.gz")
            if matrix_member is None:
                raise ValueError(f"Archive member is not a file: {prefix}_matrix.mtx.gz")
            with matrix_member, gzip.GzipFile(fileobj=matrix_member) as compressed:
                matrix = mmread(compressed).tocsr().transpose().tocsr()
            keep_gene_mask = gene_ids.isin(common_gene_ids).to_numpy()
            counts_before = int(matrix.sum())
            counts_dropped_library = int(matrix[:, ~keep_gene_mask].sum())
            total_counts += counts_before
            dropped_counts += counts_dropped_library
            matrix = matrix[:, keep_gene_mask].tocsr()
            features = features.loc[keep_gene_mask].reset_index(drop=True)
            gene_ids = gene_ids.loc[keep_gene_mask].reset_index(drop=True)
            gene_symbols = gene_symbols.loc[keep_gene_mask].reset_index(drop=True)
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
            # Categoricals keep repeated feature annotations compact on disk.
            var = var.astype({column: "category" for column in var.columns})
            cell_ids = pd.Index([f"{subject_id}__{barcode}" for barcode in barcodes], name="cell_id")
            obs = pd.DataFrame({"subject_id": subject_id, "barcode": barcodes.to_numpy()}, index=cell_ids)
            part = ad.AnnData(X=matrix, obs=obs, var=var)
            part_path = Path(temporary) / f"part_{index:05d}.h5ad"
            part.write_h5ad(part_path, compression=None)
            part_paths.append(part_path)
            del part, matrix, obs, var, features, barcodes
        LOGGER.info(
            "10x tar intersection summary libraries=%d reference=%s "
            "reference_gene_ids=%d union_gene_ids=%d intersection_gene_ids=%d "
            "union_gene_ids_dropped=%d raw_counts_before=%d raw_counts_dropped=%d "
            "counts_fraction_dropped=%.6f",
            len(prefixes),
            Path(reference_prefix).name,
            len(reference_gene_ids),
            len(union_gene_ids),
            len(common_gene_ids),
            len(union_gene_ids - common_gene_ids),
            total_counts,
            dropped_counts,
            dropped_counts / total_counts if total_counts else 0.0,
        )
        combined_path = Path(temporary) / "combined.h5ad"
        ad.experimental.concat_on_disk(
            part_paths, combined_path, join="inner", merge="first", index_unique=None,
            max_loaded_elems=10_000_000,
        )
        result = ad.read_h5ad(combined_path)
    # Keep the feature index distinct from ``var["gene_id"]``.
    result.var_names.name = None
    return result


def _read_10x_mtx_obs(root: Path, study: dict) -> pd.DataFrame:
    """Read a configured standalone 10x triplet and align its cell metadata."""
    config = study["input_files"]
    barcodes = pd.read_csv(root / config["barcodes"], sep="\t", header=None,
                           dtype="string", keep_default_na=False).iloc[:, 0]
    barcode_column = config.get("metadata_barcode_column", "cell_id")
    metadata = pd.read_csv(
        root / config["metadata"], sep="\t", keep_default_na=False,
        converters={barcode_column: str},
    )
    if barcode_column not in metadata:
        raise ValueError(f"10x metadata is missing barcode column {barcode_column!r}")
    if metadata[barcode_column].duplicated().any():
        raise ValueError(f"10x metadata has duplicate cell IDs in {barcode_column!r}")
    metadata = metadata.set_index(barcode_column, drop=True)
    missing = barcodes[~barcodes.isin(metadata.index)]
    if not missing.empty:
        raise ValueError(f"10x metadata is missing {len(missing)} matrix barcodes")
    obs = metadata.loc[barcodes.tolist()].copy()
    obs.index = pd.Index(barcodes.astype(str), name="cell_id")
    return obs


def _read_10x_mtx(root: Path, study: dict) -> ad.AnnData:
    """Load one standalone 10x Matrix Market triplet using its source metadata."""
    config = study["input_files"]
    obs = _read_10x_mtx_obs(root, study)
    features = pd.read_csv(root / config["features"], sep="\t", header=None,
                           dtype="string", keep_default_na=False)
    matrix_path = root / config["matrix"]
    opener = gzip.open if matrix_path.suffix == ".gz" else open
    with opener(matrix_path, "rb") as handle:
        matrix = mmread(handle).tocsr().transpose().tocsr()
    if matrix.shape != (len(obs), len(features)):
        raise ValueError(
            f"10x matrix dimensions {matrix.shape} do not match "
            f"{len(obs)} barcodes and {len(features)} features"
        )
    feature_ids = features.iloc[:, 0].astype(str)
    symbols = features.iloc[:, 1].astype(str) if features.shape[1] > 1 else feature_ids
    annotation = config.get("feature_annotation")
    if annotation:
        if annotation.get("format") != "ensembl_gtf":
            raise ValueError(f"Unsupported feature annotation format: {annotation.get('format')!r}")
        symbol_map = read_ensembl_gtf(root / annotation["path"])
        mapped = feature_ids.map(symbol_map).astype("string")
        # Use the triplet's own symbol when it has one; otherwise map stable
        # IDs and preserve unmatched identifiers as source IDs.
        use_reference = symbols.eq(feature_ids)
        symbols = symbols.mask(use_reference, mapped.fillna(feature_ids))
    var = pd.DataFrame({"gene_id": feature_ids.to_numpy(), "feature_name": symbols.to_numpy()},
                       index=pd.Index(feature_ids.to_numpy(), name="gene_id"))
    return ad.AnnData(X=matrix, obs=obs, var=var)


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


def iter_10x_tar_features(path: Path):
    """Yield feature tables from complete 10x expression triplets in a tar."""
    with tarfile.open(path) as archive:
        for _prefix, feature_member in _archive_prefixes(archive):
            yield _read_tsv_gz(archive, feature_member)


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
        return pd.read_csv(compressed, sep="\t", header=None, dtype="string",
                           keep_default_na=False)
