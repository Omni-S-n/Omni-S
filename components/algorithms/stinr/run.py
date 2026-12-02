"""Omni-S Algorithm Wrapper for STINR."""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml
from sklearn.mixture import GaussianMixture

# Ensure local src/ is importable regardless of current working directory.
_ALGO_DIR = Path(__file__).resolve().parent
_SRC_DIR = _ALGO_DIR / "src"
if str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from original_algorithm import STINRModel  # noqa: E402

DEFAULT_ALGORITHM = "stinr"
DEFAULT_VERSION = "0.1.0"
DEFAULT_PARAMS: dict[str, Any] = {
    "seed": 42,
    "epochs": 300,
    "lr": 0.001,
    "inr_width": 200,
    "inr_depth": 4,
    "enc_width": 128,
    "latent_dim": 32,
    "n_domains": 4,
    "scale_factor": 10000.0,
    "device": "auto",
    "slice_emb_dim": 16,
    "omega_0": 1.0,
    "deconv_weight": 5.0,
    "reg_weight": 2.0,
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Omni-S STINR Algorithm Wrapper")
    parser.add_argument("--input", required=True, type=Path, help="Path to standardized input .h5ad")
    parser.add_argument("--output", required=True, type=Path, help="Output directory")
    parser.add_argument("--config", required=False, type=Path, default=None, help="Path to config.yaml")
    parser.add_argument(
        "--sc-ref",
        required=False,
        type=Path,
        default=None,
        help="Optional path to aligned single-cell reference CSV (cell_type x genes)",
    )
    return parser.parse_args()


def load_and_validate_config(config_path: Path | None) -> tuple[str, str, dict[str, Any]]:
    """Load YAML config (or defaults) and validate all STINR hyperparameters."""
    raw_cfg: dict[str, Any] = {}
    target_path = config_path if config_path is not None else (_ALGO_DIR / "config.yaml")

    if target_path.exists():
        with target_path.open("r", encoding="utf-8") as fh:
            loaded = yaml.safe_load(fh)
        if loaded is not None:
            if not isinstance(loaded, dict):
                raise ValueError(f"Config file must define a YAML mapping, got {type(loaded).__name__}")
            raw_cfg = loaded

    algorithm = str(raw_cfg.get("algorithm", DEFAULT_ALGORITHM))
    version = str(raw_cfg.get("version", DEFAULT_VERSION))

    user_params = raw_cfg.get("params", raw_cfg)
    if not isinstance(user_params, dict):
        raise ValueError("Config 'params' section must be a YAML mapping.")

    params = dict(DEFAULT_PARAMS)
    for key, value in user_params.items():
        if key not in ("algorithm", "version"):
            params[key] = value

    # Validate required constraints (including optional hidden_dim alias if supplied)
    if "hidden_dim" in params and params["hidden_dim"] is not None:
        if int(params["hidden_dim"]) <= 0:
            raise ValueError(f"Invalid config parameter: hidden_dim must be > 0, got {params['hidden_dim']}")
        if "inr_width" not in user_params:
            params["inr_width"] = int(params["hidden_dim"])

    epochs = int(params["epochs"])
    n_domains = int(params["n_domains"])
    inr_width = int(params["inr_width"])
    inr_depth = int(params["inr_depth"])
    enc_width = int(params["enc_width"])
    latent_dim = int(params["latent_dim"])
    lr = float(params["lr"])
    scale_factor = float(params["scale_factor"])
    deconv_weight = float(params["deconv_weight"])
    reg_weight = float(params["reg_weight"])

    if epochs <= 0:
        raise ValueError(f"Invalid config parameter: epochs must be > 0, got {epochs}")
    if n_domains < 2:
        raise ValueError(f"Invalid config parameter: n_domains must be >= 2, got {n_domains}")
    if inr_width <= 0:
        raise ValueError(f"Invalid config parameter: inr_width must be > 0, got {inr_width}")
    if inr_depth < 2:
        raise ValueError(f"Invalid config parameter: inr_depth must be >= 2, got {inr_depth}")
    if enc_width <= 0:
        raise ValueError(f"Invalid config parameter: enc_width must be > 0, got {enc_width}")
    if latent_dim <= 0:
        raise ValueError(f"Invalid config parameter: latent_dim must be > 0, got {latent_dim}")
    if lr <= 0:
        raise ValueError(f"Invalid config parameter: lr must be > 0, got {lr}")
    if scale_factor <= 0:
        raise ValueError(f"Invalid config parameter: scale_factor must be > 0, got {scale_factor}")
    if deconv_weight < 0:
        raise ValueError(f"Invalid config parameter: deconv_weight must be >= 0, got {deconv_weight}")
    if reg_weight < 0:
        raise ValueError(f"Invalid config parameter: reg_weight must be >= 0, got {reg_weight}")

    params.update(
        {
            "seed": int(params["seed"]),
            "epochs": epochs,
            "lr": lr,
            "inr_width": inr_width,
            "inr_depth": inr_depth,
            "enc_width": enc_width,
            "latent_dim": latent_dim,
            "n_domains": n_domains,
            "scale_factor": scale_factor,
            "device": str(params["device"]),
            "slice_emb_dim": int(params["slice_emb_dim"]),
            "omega_0": float(params["omega_0"]),
            "deconv_weight": deconv_weight,
            "reg_weight": reg_weight,
        }
    )
    return algorithm, version, params


def _to_dense_float32(matrix: Any) -> np.ndarray:
    if sp.issparse(matrix):
        return matrix.toarray().astype(np.float32, copy=False)
    return np.asarray(matrix, dtype=np.float32)


def _normalize_to_minus1_1(values: np.ndarray) -> np.ndarray:
    arr = np.asarray(values, dtype=np.float32)
    v_min = float(arr.min())
    v_max = float(arr.max())
    if v_max > v_min:
        return (2.0 * (arr - v_min) / (v_max - v_min) - 1.0).astype(np.float32)
    return np.zeros_like(arr, dtype=np.float32)


def preprocess_inputs(
    adata: ad.AnnData,
    scale_factor: float,
    n_domains: int,
    sc_ref_path: Path | None,
) -> tuple[
    ad.AnnData,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    int,
    np.ndarray | None,
    list[str] | None,
]:
    """Validate AnnData schema fields and perform STINR-specific normalization (ADR-0001)."""
    if adata.n_obs == 0 or adata.n_vars == 0:
        raise ValueError(f"Input AnnData must be non-empty, got shape {adata.shape}.")
    if adata.n_obs < n_domains:
        raise ValueError(
            f"Number of spots ({adata.n_obs}) must be >= n_domains ({n_domains}) for GMM clustering."
        )
    if "slice_id" not in adata.obs:
        raise ValueError("Missing required column 'slice_id' in adata.obs.")
    if adata.obs["slice_id"].isna().any():
        raise ValueError("Column 'slice_id' in adata.obs contains missing values.")
    if "spatial" not in adata.obsm:
        raise ValueError("Missing required coordinates 'spatial' in adata.obsm.")

    spatial = np.asarray(adata.obsm["spatial"], dtype=np.float32)
    if spatial.ndim != 2 or spatial.shape[0] != adata.n_obs or spatial.shape[1] < 2:
        raise ValueError(
            f"adata.obsm['spatial'] must have shape ({adata.n_obs}, 2+), got {spatial.shape}."
        )
    if not np.all(np.isfinite(spatial[:, :2])):
        raise ValueError("adata.obsm['spatial'] contains NaN or Inf values.")

    basis: np.ndarray | None = None
    cell_types: list[str] | None = None
    work_adata = adata

    if sc_ref_path is not None:
        ref_df = pd.read_csv(sc_ref_path, index_col=0)
        if ref_df.empty:
            raise ValueError(f"Single-cell reference CSV is empty: {sc_ref_path}")
        common_genes = [g for g in work_adata.var_names if g in ref_df.columns]
        if not common_genes:
            raise ValueError(
                "No overlapping genes found between input AnnData var_names and sc_ref columns."
            )
        if len(common_genes) < work_adata.n_vars:
            work_adata = work_adata[:, common_genes].copy()
        else:
            work_adata = work_adata.copy()

        ref_aligned = ref_df[common_genes].to_numpy(dtype=np.float32)
        if not np.all(np.isfinite(ref_aligned)):
            raise ValueError("Single-cell reference matrix contains NaN or Inf values.")
        if np.any(ref_aligned < 0):
            raise ValueError("Single-cell reference matrix contains negative values.")
        basis = ref_aligned
        cell_types = [str(c) for c in ref_df.index]
    else:
        work_adata = work_adata.copy()

    raw_counts = _to_dense_float32(work_adata.X)
    if not np.all(np.isfinite(raw_counts)):
        raise ValueError("Input count matrix adata.X contains NaN or Inf values.")
    if np.any(raw_counts < 0):
        raise ValueError("Input count matrix adata.X must contain non-negative counts (ADR-0001).")

    # Equation (1) log-normalization: log(M * Y / sum(Y) + 1) with safe zero guard
    lib_size = raw_counts.sum(axis=1, keepdims=True)
    safe_lib = np.where(lib_size > 0.0, lib_size, 1.0)
    scaled = np.where(lib_size > 0.0, scale_factor * raw_counts / safe_lib, 0.0)
    x_norm = np.log1p(scaled).astype(np.float32)

    # Map slice_id to contiguous 0-based indices for embeddings/gamma
    slice_raw = work_adata.obs["slice_id"].to_numpy()
    unique_slices = np.unique(slice_raw)
    slice_to_idx = {val: idx for idx, val in enumerate(unique_slices)}
    slice_indices = np.array([slice_to_idx[val] for val in slice_raw], dtype=np.int64)
    n_slices = int(len(unique_slices))

    # Normalize (x, y, slice_id) to [-1, 1]
    x_coord = _normalize_to_minus1_1(spatial[:, 0])
    y_coord = _normalize_to_minus1_1(spatial[:, 1])
    z_coord = _normalize_to_minus1_1(slice_indices.astype(np.float32))
    coord_3d = np.stack([x_coord, y_coord, z_coord], axis=1).astype(np.float32)

    return work_adata, raw_counts, x_norm, coord_3d, slice_indices, n_slices, basis, cell_types


def write_outputs(
    output_dir: Path,
    adata: ad.AnnData,
    raw_counts: np.ndarray,
    x_norm: np.ndarray,
    x_rec: np.ndarray,
    latent_z: np.ndarray,
    spatial_domains: np.ndarray,
    cell_proportions: np.ndarray | None,
    cell_types: list[str] | None,
    summary: dict[str, Any],
) -> None:
    """Write all STINR deliverables to output_dir."""
    output_dir.mkdir(parents=True, exist_ok=True)

    # 1. reconstructed_expression.h5ad
    out_adata = ad.AnnData(
        X=x_rec.astype(np.float32, copy=False),
        obs=adata.obs.copy(),
        var=adata.var.copy(),
    )
    out_adata.layers["raw_counts"] = raw_counts.astype(np.float32, copy=False)
    out_adata.layers["log_norm"] = x_norm.astype(np.float32, copy=False)

    out_adata.obsm["spatial"] = np.asarray(adata.obsm["spatial"], dtype=np.float32)
    if "ground_truth_proportions" in adata.obsm:
        out_adata.obsm["ground_truth_proportions"] = adata.obsm["ground_truth_proportions"]
    out_adata.obsm["latent_Z"] = latent_z.astype(np.float32, copy=False)
    if cell_proportions is not None:
        out_adata.obsm["cell_proportions"] = cell_proportions.astype(np.float32, copy=False)

    if "omni_s" in adata.uns:
        out_adata.uns["omni_s"] = adata.uns["omni_s"]
    if cell_types is not None:
        out_adata.uns["stinr_cell_types"] = cell_types

    out_adata.obs["spatial_domain"] = pd.Categorical([str(d) for d in spatial_domains])
    out_adata.write_h5ad(output_dir / "reconstructed_expression.h5ad")

    # 2. spatial_domains.csv
    spatial_xy = np.asarray(adata.obsm["spatial"], dtype=np.float32)
    domains_df = pd.DataFrame(
        {
            "spot_id": adata.obs_names.astype(str),
            "slice_id": adata.obs["slice_id"].to_numpy(),
            "x": spatial_xy[:, 0],
            "y": spatial_xy[:, 1],
            "spatial_domain": spatial_domains.astype(int),
        }
    )
    domains_df.to_csv(output_dir / "spatial_domains.csv", index=False)

    # 3. latent_representation.npy
    np.save(output_dir / "latent_representation.npy", latent_z.astype(np.float32, copy=False))

    # 4. cell_proportions.csv (only when sc_ref is provided)
    if cell_proportions is not None and cell_types is not None:
        props_df = pd.DataFrame(cell_proportions, columns=cell_types)
        props_df.insert(0, "spot_id", adata.obs_names.astype(str))
        props_df.to_csv(output_dir / "cell_proportions.csv", index=False)

    # 5. run_summary.json
    with (output_dir / "run_summary.json").open("w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, ensure_ascii=False)


def main() -> int:
    args = parse_args()

    if not args.input.exists():
        print(f"FileNotFoundError: Input file does not exist: {args.input}", file=sys.stderr)
        return 1
    if args.config is not None and not args.config.exists():
        print(f"FileNotFoundError: Config file does not exist: {args.config}", file=sys.stderr)
        return 1
    if args.sc_ref is not None and not args.sc_ref.exists():
        print(
            f"FileNotFoundError: Single-cell reference file does not exist: {args.sc_ref}",
            file=sys.stderr,
        )
        return 1

    algorithm, version, params = load_and_validate_config(args.config)
    adata = ad.read_h5ad(args.input)

    (
        work_adata,
        raw_counts,
        x_norm,
        coord_3d,
        slice_indices,
        n_slices,
        basis,
        cell_types,
    ) = preprocess_inputs(
        adata=adata,
        scale_factor=params["scale_factor"],
        n_domains=params["n_domains"],
        sc_ref_path=args.sc_ref,
    )

    start_time = time.perf_counter()
    model = STINRModel(
        coord_3d=coord_3d,
        x_norm=x_norm,
        raw_counts=raw_counts,
        slice_indices=slice_indices,
        n_slices=n_slices,
        basis=basis,
        inr_width=params["inr_width"],
        inr_depth=params["inr_depth"],
        enc_width=params["enc_width"],
        latent_dim=params["latent_dim"],
        slice_emb_dim=params["slice_emb_dim"],
        omega_0=params["omega_0"],
        deconv_weight=params["deconv_weight"],
        reg_weight=params["reg_weight"],
        lr=params["lr"],
        epochs=params["epochs"],
        seed=params["seed"],
        device=params["device"],
    )
    train_res = model.fit_predict()

    gm = GaussianMixture(n_components=params["n_domains"], random_state=params["seed"])
    spatial_domains = gm.fit_predict(train_res.latent_z)
    elapsed_sec = round(time.perf_counter() - start_time, 4)

    summary = {
        "algorithm": algorithm,
        "version": version,
        "device": train_res.device,
        "epochs": params["epochs"],
        "elapsed_sec": elapsed_sec,
        "final_loss": round(train_res.final_loss, 6),
        "n_spots": int(work_adata.n_obs),
        "n_genes": int(work_adata.n_vars),
        "n_slices": int(n_slices),
        "n_domains": int(params["n_domains"]),
        "has_deconvolution": bool(basis is not None),
    }

    write_outputs(
        output_dir=args.output,
        adata=work_adata,
        raw_counts=raw_counts,
        x_norm=x_norm,
        x_rec=train_res.x_rec,
        latent_z=train_res.latent_z,
        spatial_domains=spatial_domains,
        cell_proportions=train_res.cell_proportions,
        cell_types=cell_types,
        summary=summary,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
