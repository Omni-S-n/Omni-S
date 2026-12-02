"""Validate AnnData against Omni-S schema (v0.2) and optionally align SC reference genes.

Strictly follows ``docs/adr/0001-preprocessing-boundary.md``:
never normalizes ``adata.X`` and never performs HVG filtering.
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Mapping
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


MIN_ALIGNED_GENES = 10
REQUIRED_OMNI_S_KEYS = ("granularity", "coord_unit", "is_true_3d")


class ValidationError(ValueError):
    """Raised when input data fails Omni-S schema or alignment checks."""


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Validate Omni-S AnnData (.h5ad) and optionally align SC reference CSV."
    )
    parser.add_argument(
        "--input",
        required=True,
        type=Path,
        help="Input spatial transcriptomics .h5ad file.",
    )
    parser.add_argument(
        "--output",
        required=True,
        type=Path,
        help="Output validated (and optionally aligned) .h5ad file.",
    )
    parser.add_argument(
        "--sc-ref",
        required=False,
        default=None,
        type=Path,
        help="Optional single-cell reference CSV (index=cell_type, columns=genes).",
    )
    parser.add_argument(
        "--sc-ref-out",
        required=False,
        default=None,
        type=Path,
        help="Output aligned SC reference CSV (defaults to <output_dir>/aligned_sc_reference.csv).",
    )
    return parser.parse_args(argv)


def _check_numeric_array(arr: np.ndarray, label: str, require_non_negative: bool) -> None:
    if not np.issubdtype(arr.dtype, np.number) or np.issubdtype(arr.dtype, np.bool_):
        raise ValidationError(f"{label} must have a numeric dtype, got {arr.dtype}.")
    if not np.all(np.isfinite(arr)):
        raise ValidationError(f"{label} contains NaN or Inf values.")
    if require_non_negative and np.any(arr < 0):
        raise ValidationError(f"{label} contains negative values (raw non-negative counts required).")


def _validate_expression_matrix(adata: ad.AnnData) -> None:
    if adata.X is None:
        raise ValidationError("adata.X is None; raw count matrix is required.")

    expected_shape = (adata.n_obs, adata.n_vars)
    if tuple(adata.X.shape) != expected_shape:
        raise ValidationError(
            f"adata.X shape {adata.X.shape} does not match expected {expected_shape}."
        )

    if sparse.issparse(adata.X):
        _check_numeric_array(adata.X.data, "adata.X (sparse data)", require_non_negative=True)
    else:
        _check_numeric_array(np.asarray(adata.X), "adata.X", require_non_negative=True)


def _validate_spatial(adata: ad.AnnData) -> None:
    if "spatial" not in adata.obsm:
        raise ValidationError("adata.obsm['spatial'] is missing.")

    spatial = np.asarray(adata.obsm["spatial"])
    if spatial.ndim != 2 or spatial.shape != (adata.n_obs, 2):
        raise ValidationError(
            f"adata.obsm['spatial'] must have shape ({adata.n_obs}, 2), got {spatial.shape}."
        )
    _check_numeric_array(spatial, "adata.obsm['spatial']", require_non_negative=False)


def _validate_obs_metadata(adata: ad.AnnData) -> None:
    if "slice_id" not in adata.obs.columns:
        raise ValidationError("adata.obs['slice_id'] is missing.")

    slice_col = adata.obs["slice_id"]
    if slice_col.isna().any():
        raise ValidationError("adata.obs['slice_id'] contains missing (NaN) values.")
    if not pd.api.types.is_integer_dtype(slice_col.dtype) or pd.api.types.is_bool_dtype(
        slice_col.dtype
    ):
        raise ValidationError(
            f"adata.obs['slice_id'] must be an integer dtype >= 1, got {slice_col.dtype}."
        )
    if (slice_col < 1).any():
        bad_min = int(slice_col.min())
        raise ValidationError(
            f"adata.obs['slice_id'] values must all be integers >= 1, found minimum {bad_min}."
        )

    if "sample_id" not in adata.obs.columns:
        raise ValidationError("adata.obs['sample_id'] is missing.")

    sample_col = adata.obs["sample_id"]
    if sample_col.isna().any():
        raise ValidationError("adata.obs['sample_id'] contains missing (NaN) values.")
    if (sample_col.astype(str).str.strip() == "").any():
        raise ValidationError("adata.obs['sample_id'] contains empty string values.")


def _validate_omni_s_uns(adata: ad.AnnData) -> None:
    if "omni_s" not in adata.uns:
        raise ValidationError("adata.uns['omni_s'] is missing.")

    meta = adata.uns["omni_s"]
    if not isinstance(meta, Mapping):
        raise ValidationError(
            f"adata.uns['omni_s'] must be a mapping/dict, got {type(meta).__name__}."
        )

    missing_keys = [key for key in REQUIRED_OMNI_S_KEYS if key not in meta]
    if missing_keys:
        raise ValidationError(
            f"adata.uns['omni_s'] is missing required keys: {', '.join(missing_keys)}."
        )

    for str_key in ("granularity", "coord_unit"):
        val = meta[str_key]
        if not isinstance(val, str) or not val.strip():
            raise ValidationError(
                f"adata.uns['omni_s']['{str_key}'] must be a non-empty string, got {val!r}."
            )

    is_true_3d = meta["is_true_3d"]
    if not isinstance(is_true_3d, (bool, np.bool_)):
        raise ValidationError(
            f"adata.uns['omni_s']['is_true_3d'] must be a boolean, got {type(is_true_3d).__name__}."
        )


def validate_anndata(adata: ad.AnnData) -> None:
    """Validate an AnnData object against the Omni-S v0.2 schema."""
    if adata.n_obs <= 0 or adata.n_vars <= 0:
        raise ValidationError(
            f"AnnData must be non-empty, got shape ({adata.n_obs}, {adata.n_vars})."
        )
    if not adata.obs_names.is_unique:
        raise ValidationError("adata.obs_names must be unique.")
    if not adata.var_names.is_unique:
        raise ValidationError("adata.var_names must be unique.")

    _validate_expression_matrix(adata)
    _validate_spatial(adata)
    _validate_obs_metadata(adata)
    _validate_omni_s_uns(adata)


def load_and_validate_sc_ref(sc_ref_path: Path) -> pd.DataFrame:
    """Read and validate single-cell reference CSV (cell_type x genes)."""
    if not sc_ref_path.exists() or not sc_ref_path.is_file():
        raise ValidationError(f"SC reference file not found: {sc_ref_path}")

    try:
        sc_ref = pd.read_csv(sc_ref_path, index_col=0, encoding="utf-8")
    except Exception as exc:
        raise ValidationError(f"Failed to read SC reference CSV {sc_ref_path}: {exc}") from exc

    if sc_ref.shape[0] <= 0 or sc_ref.shape[1] <= 0:
        raise ValidationError(
            f"SC reference table must be non-empty, got shape {sc_ref.shape}."
        )
    if sc_ref.index.isna().any() or not sc_ref.index.is_unique:
        raise ValidationError("SC reference index (cell_type) must be non-null and unique.")
    if sc_ref.columns.isna().any() or not sc_ref.columns.is_unique:
        raise ValidationError("SC reference gene columns must be non-null and unique.")

    for col_name, dtype in sc_ref.dtypes.items():
        if not pd.api.types.is_numeric_dtype(dtype) or pd.api.types.is_bool_dtype(dtype):
            raise ValidationError(
                f"SC reference column '{col_name}' must be numeric, got {dtype}."
            )

    vals = sc_ref.to_numpy()
    _check_numeric_array(vals, "SC reference matrix", require_non_negative=True)
    return sc_ref


def align_genes(
    adata: ad.AnnData,
    sc_ref: pd.DataFrame,
    min_genes: int = MIN_ALIGNED_GENES,
) -> tuple[ad.AnnData, pd.DataFrame]:
    """Intersect and align genes between AnnData and SC reference in adata.var_names order."""
    ref_gene_set = set(sc_ref.columns.astype(str))
    common_genes = [str(gene) for gene in adata.var_names if str(gene) in ref_gene_set]

    if len(common_genes) < min_genes:
        raise ValidationError(
            f"Gene intersection has only {len(common_genes)} genes (< {min_genes} required)."
        )

    aligned_adata = adata[:, common_genes].copy()
    aligned_ref = sc_ref.loc[:, common_genes].copy()
    if not aligned_ref.index.name:
        aligned_ref.index.name = "cell_type"
    return aligned_adata, aligned_ref


def run_validate_and_align(
    input_path: Path,
    output_path: Path,
    sc_ref_path: Path | None = None,
    sc_ref_out_path: Path | None = None,
) -> tuple[ad.AnnData, Path | None]:
    """Validate input .h5ad, optionally align SC reference, and write outputs."""
    if not input_path.exists() or not input_path.is_file():
        raise ValidationError(f"Input .h5ad file not found: {input_path}")

    try:
        adata = ad.read_h5ad(input_path)
    except Exception as exc:
        raise ValidationError(f"Failed to read input .h5ad file {input_path}: {exc}") from exc

    validate_anndata(adata)

    resolved_ref_out: Path | None = None
    if sc_ref_path is not None:
        sc_ref = load_and_validate_sc_ref(sc_ref_path)
        adata, aligned_ref = align_genes(adata, sc_ref)

        resolved_ref_out = (
            sc_ref_out_path
            if sc_ref_out_path is not None
            else output_path.parent / "aligned_sc_reference.csv"
        )
        resolved_ref_out.parent.mkdir(parents=True, exist_ok=True)
        aligned_ref.to_csv(resolved_ref_out, encoding="utf-8")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(output_path, compression="gzip")
    return adata, resolved_ref_out


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        adata, resolved_ref_out = run_validate_and_align(
            input_path=args.input,
            output_path=args.output,
            sc_ref_path=args.sc_ref,
            sc_ref_out_path=args.sc_ref_out,
        )
    except ValidationError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    except Exception as exc:
        print(f"ERROR: Unexpected failure during validation/alignment: {exc}", file=sys.stderr)
        return 1

    print(
        f"Validated AnnData written to {args.output} "
        f"(shape: {adata.n_obs} x {adata.n_vars})."
    )
    if resolved_ref_out is not None:
        print(f"Aligned SC reference written to {resolved_ref_out}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
