"""Convert 10x Visium directory or DLPFC .h5ad into Omni-S schema (v0.2) .h5ad.

Strictly follows ``contracts/data/spatial_data_schema.md`` (v0.2) and
``docs/adr/0001-preprocessing-boundary.md`` (preserves raw counts in ``adata.X``).
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Mapping
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


DOMAIN_CANDIDATE_COLUMNS = ("ground_truth_domain", "layer_guess", "ground_truth", "Region")


class ConversionError(ValueError):
    """Raised when input DLPFC/Visium data cannot be converted to Omni-S schema."""


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Convert 10x Visium directory or DLPFC .h5ad to Omni-S v0.2 .h5ad."
    )
    parser.add_argument(
        "--input",
        required=True,
        type=Path,
        help="Input 10x Visium directory or .h5ad file.",
    )
    parser.add_argument(
        "--output",
        required=True,
        type=Path,
        help="Output Omni-S .h5ad file path.",
    )
    parser.add_argument(
        "--sample-id",
        required=True,
        type=str,
        help="Unique sample identifier stored in adata.obs['sample_id'].",
    )
    parser.add_argument(
        "--slice-id",
        required=False,
        default=1,
        type=int,
        help="1-based integer slice identifier stored in adata.obs['slice_id'] (default: 1).",
    )
    parser.add_argument(
        "--count-file",
        required=False,
        default=None,
        type=str,
        help="Optional 10x Visium .h5 count filename inside Visium directory.",
    )
    parser.add_argument(
        "--coord-unit",
        required=False,
        default="pixel",
        type=str,
        help="Coordinate unit for adata.uns['omni_s']['coord_unit'] (default: pixel).",
    )
    parser.add_argument(
        "--pixel-to-um",
        required=False,
        default=1.0,
        type=float,
        help="Pixel-to-micrometer conversion factor (default: 1.0).",
    )
    return parser.parse_args(argv)


def _attach_visium_spatial(adata: ad.AnnData, visium_dir: Path) -> ad.AnnData:
    """Attach Visium spot coordinates from spatial/tissue_positions*.csv if missing."""
    spatial_dir = visium_dir / "spatial"
    pos_candidates = [
        spatial_dir / "tissue_positions_list.csv",
        spatial_dir / "tissue_positions.csv",
    ]
    pos_file = next((p for p in pos_candidates if p.is_file()), None)
    if pos_file is None:
        raise ConversionError(
            f"Visium spatial positions file not found in {spatial_dir}."
        )

    if pos_file.name == "tissue_positions.csv":
        positions = pd.read_csv(pos_file)
    else:
        positions = pd.read_csv(
            pos_file,
            header=None,
            names=[
                "barcode",
                "in_tissue",
                "array_row",
                "array_col",
                "pxl_col_in_fullres",
                "pxl_row_in_fullres",
            ],
        )

    if "barcode" not in positions.columns:
        positions = positions.rename(columns={positions.columns[0]: "barcode"})
    positions = positions.set_index("barcode")

    adata.obs = adata.obs.join(positions, how="left")
    coord_cols = ["pxl_row_in_fullres", "pxl_col_in_fullres"]
    if not all(col in adata.obs.columns for col in coord_cols):
        raise ConversionError(f"Coordinate columns {coord_cols} missing in {pos_file}.")

    adata.obsm["spatial"] = adata.obs[coord_cols].to_numpy(dtype=np.float32)
    adata.obs.drop(columns=coord_cols, inplace=True)
    return adata


def _load_visium_dir(visium_dir: Path, count_file: str | None = None) -> ad.AnnData:
    """Load a 10x Visium directory via scanpy.read_visium or MTX fallback."""
    if count_file is not None:
        h5_candidates = [visium_dir / count_file]
    else:
        h5_candidates = [
            visium_dir / "filtered_feature_bc_matrix.h5",
            *sorted(visium_dir.glob("*filtered_feature_bc_matrix.h5")),
            *sorted(visium_dir.glob("*.h5")),
        ]
    h5_file = next((p for p in h5_candidates if p.is_file()), None)

    if h5_file is not None:
        has_images = (
            (visium_dir / "spatial" / "tissue_hires_image.png").is_file()
            and (visium_dir / "spatial" / "tissue_lowres_image.png").is_file()
        )
        if has_images:
            return sc.read_visium(visium_dir, count_file=h5_file.name)
        adata = sc.read_10x_h5(h5_file)
        return _attach_visium_spatial(adata, visium_dir)

    mtx_candidates = [
        visium_dir / "filtered_feature_bc_matrix",
        visium_dir / "raw_feature_bc_matrix",
    ]
    mtx_dir = next((p for p in mtx_candidates if p.is_dir()), None)
    if mtx_dir is not None:
        adata = sc.read_10x_mtx(mtx_dir)
        return _attach_visium_spatial(adata, visium_dir)

    raise ConversionError(
        f"No supported 10x Visium count matrix (.h5 or feature_bc_matrix dir) found in {visium_dir}."
    )


def _load_input(input_path: Path, count_file: str | None = None) -> ad.AnnData:
    if not input_path.exists():
        raise ConversionError(f"Input path does not exist: {input_path}")

    try:
        if input_path.is_dir():
            return _load_visium_dir(input_path, count_file=count_file)
        if input_path.is_file():
            return ad.read_h5ad(input_path)
    except ConversionError:
        raise
    except Exception as exc:
        raise ConversionError(f"Failed to read input {input_path}: {exc}") from exc

    raise ConversionError(f"Unsupported input path type: {input_path}")


def _normalize_storage_dtypes(adata: ad.AnnData) -> None:
    """Ensure schema-compliant dtypes without altering raw count values."""
    if adata.X is None:
        raise ConversionError("Input AnnData has adata.X = None.")

    if sparse.issparse(adata.X):
        data = adata.X.data
        if not np.issubdtype(data.dtype, np.number) or np.issubdtype(data.dtype, np.bool_):
            raise ConversionError(f"adata.X must be numeric, got {data.dtype}.")
        if not np.all(np.isfinite(data)) or np.any(data < 0):
            raise ConversionError("adata.X must contain finite non-negative values.")
        if data.dtype not in (np.float32, np.int32):
            adata.X = adata.X.astype(np.float32)
    else:
        arr = np.asarray(adata.X)
        if not np.issubdtype(arr.dtype, np.number) or np.issubdtype(arr.dtype, np.bool_):
            raise ConversionError(f"adata.X must be numeric, got {arr.dtype}.")
        if not np.all(np.isfinite(arr)) or np.any(arr < 0):
            raise ConversionError("adata.X must contain finite non-negative values.")
        if arr.dtype not in (np.float32, np.int32):
            adata.X = arr.astype(np.float32)

    if "spatial" not in adata.obsm:
        raise ConversionError("Input AnnData is missing adata.obsm['spatial'].")

    spatial = np.asarray(adata.obsm["spatial"])
    if spatial.ndim != 2 or spatial.shape != (adata.n_obs, 2):
        raise ConversionError(
            f"adata.obsm['spatial'] must have shape ({adata.n_obs}, 2), got {spatial.shape}."
        )
    if not np.issubdtype(spatial.dtype, np.number) or np.issubdtype(spatial.dtype, np.bool_):
        raise ConversionError(f"adata.obsm['spatial'] must be numeric, got {spatial.dtype}.")
    if not np.all(np.isfinite(spatial)):
        raise ConversionError("adata.obsm['spatial'] contains NaN or Inf values.")
    adata.obsm["spatial"] = spatial.astype(np.float32, copy=False)


def convert_dlpfc_to_omni_s(
    input_path: Path,
    output_path: Path,
    sample_id: str,
    slice_id: int = 1,
    coord_unit: str = "pixel",
    pixel_to_um: float = 1.0,
    count_file: str | None = None,
) -> ad.AnnData:
    """Convert a Visium directory or DLPFC .h5ad into Omni-S v0.2 format."""
    if not sample_id or not sample_id.strip():
        raise ConversionError("--sample-id must be a non-empty string.")
    if slice_id < 1:
        raise ConversionError(f"--slice-id must be >= 1, got {slice_id}.")
    if not coord_unit or not coord_unit.strip():
        raise ConversionError("--coord-unit must be a non-empty string.")

    adata = _load_input(input_path, count_file=count_file)
    if adata.n_obs <= 0 or adata.n_vars <= 0:
        raise ConversionError(
            f"Input AnnData must be non-empty, got shape ({adata.n_obs}, {adata.n_vars})."
        )

    adata.obs_names_make_unique()
    adata.var_names_make_unique()
    _normalize_storage_dtypes(adata)

    adata.obs["sample_id"] = pd.Series(
        [sample_id.strip()] * adata.n_obs,
        index=adata.obs_names,
        dtype="object",
    )
    adata.obs["slice_id"] = pd.Series(
        [int(slice_id)] * adata.n_obs,
        index=adata.obs_names,
        dtype=np.int64,
    )

    if "ground_truth_domain" not in adata.obs.columns:
        for candidate in DOMAIN_CANDIDATE_COLUMNS:
            if candidate in adata.obs.columns:
                adata.obs["ground_truth_domain"] = adata.obs[candidate]
                break

    existing_meta = adata.uns.get("omni_s")
    omni_s_meta = dict(existing_meta) if isinstance(existing_meta, Mapping) else {}
    omni_s_meta.update(
        {
            "schema_version": "0.2",
            "granularity": "spot",
            "coord_unit": coord_unit.strip(),
            "pixel_to_um": float(pixel_to_um),
            "is_true_3d": False,
        }
    )
    adata.uns["omni_s"] = omni_s_meta

    output_path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(output_path, compression="gzip")
    return adata


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        adata = convert_dlpfc_to_omni_s(
            input_path=args.input,
            output_path=args.output,
            sample_id=args.sample_id,
            slice_id=args.slice_id,
            coord_unit=args.coord_unit,
            pixel_to_um=args.pixel_to_um,
            count_file=args.count_file,
        )
    except ConversionError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    except Exception as exc:
        print(f"ERROR: Unexpected conversion failure: {exc}", file=sys.stderr)
        return 1

    print(
        f"Converted {args.input} -> {args.output} "
        f"(shape: {adata.n_obs} x {adata.n_vars}, sample_id={args.sample_id}, slice_id={args.slice_id})."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
