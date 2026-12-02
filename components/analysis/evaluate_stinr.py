"""Evaluation script for STINR Demo1 spatial transcriptomics reconstruction outputs.

Computes dataset metadata, expression reconstruction metrics (MSE, RMSE, Pearson r),
spatial domain detection metrics (ARI, NMI), and cell-type deconvolution metrics
(MAE, Pearson r) while enforcing Omni-S terminology and schema conventions.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import pearsonr
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score


def _to_dense(matrix: Any) -> np.ndarray:
    """Convert a sparse or dense matrix to a float64 NumPy ndarray."""
    if sp.issparse(matrix):
        return matrix.toarray().astype(np.float64, copy=False)
    return np.asarray(matrix, dtype=np.float64)


def _safe_pearsonr(y_true: np.ndarray, y_pred: np.ndarray) -> float | None:
    """Compute Pearson correlation safely, returning None for degenerate inputs."""
    true_flat = np.asarray(y_true, dtype=np.float64).ravel()
    pred_flat = np.asarray(y_pred, dtype=np.float64).ravel()

    valid = np.isfinite(true_flat) & np.isfinite(pred_flat)
    if np.sum(valid) < 2:
        return None

    true_valid = true_flat[valid]
    pred_valid = pred_flat[valid]
    if np.std(true_valid) == 0.0 or np.std(pred_valid) == 0.0:
        return None

    corr, _ = pearsonr(true_valid, pred_valid)
    return float(corr) if np.isfinite(corr) else None


def _compute_reconstruction_metrics(adata: ad.AnnData) -> dict[str, float | None]:
    """Compare adata.layers['log_norm'] (observed) against adata.X (reconstructed)."""
    if "log_norm" not in adata.layers:
        return {
            "recon_mse": None,
            "recon_rmse": None,
            "recon_pearson_r": None,
        }

    observed = _to_dense(adata.layers["log_norm"])
    reconstructed = _to_dense(adata.X)
    if observed.shape != reconstructed.shape:
        raise ValueError(
            f"Shape mismatch between layers['log_norm'] {observed.shape} and adata.X {reconstructed.shape}."
        )

    diff = reconstructed - observed
    mse = float(np.mean(diff ** 2))
    rmse = float(np.sqrt(mse))
    r_val = _safe_pearsonr(observed, reconstructed)
    return {
        "recon_mse": mse,
        "recon_rmse": rmse,
        "recon_pearson_r": r_val,
    }


def _compute_spatial_domain_metrics(adata: ad.AnnData) -> dict[str, float | None]:
    """Compute ARI and NMI when ground_truth_domain and spatial_domain are available."""
    if "ground_truth_domain" not in adata.obs or "spatial_domain" not in adata.obs:
        return {}

    gt = adata.obs["ground_truth_domain"]
    pred = adata.obs["spatial_domain"]
    valid = gt.notna() & pred.notna()
    if int(valid.sum()) == 0:
        return {
            "spatial_domain_ari": None,
            "spatial_domain_nmi": None,
        }

    gt_vals = gt[valid].astype(str).to_numpy()
    pred_vals = pred[valid].astype(str).to_numpy()
    return {
        "spatial_domain_ari": float(adjusted_rand_score(gt_vals, pred_vals)),
        "spatial_domain_nmi": float(normalized_mutual_info_score(gt_vals, pred_vals)),
    }


def _align_proportions(
    gt_raw: Any,
    pred_raw: Any,
    obs_names: pd.Index,
) -> tuple[np.ndarray, np.ndarray]:
    """Align ground-truth and predicted spot-level cell-type proportion matrices."""
    if isinstance(gt_raw, pd.DataFrame) and isinstance(pred_raw, pd.DataFrame):
        pred_aligned = pred_raw.reindex(obs_names)
        gt_aligned = gt_raw.reindex(obs_names)
        common_cols = gt_aligned.columns.intersection(pred_aligned.columns)
        if len(common_cols) > 0:
            gt_aligned = gt_aligned[common_cols]
            pred_aligned = pred_aligned[common_cols]
        gt_arr = gt_aligned.to_numpy(dtype=np.float64)
        pred_arr = pred_aligned.to_numpy(dtype=np.float64)
    else:
        if isinstance(pred_raw, pd.DataFrame):
            pred_arr = pred_raw.reindex(obs_names).to_numpy(dtype=np.float64)
        else:
            pred_arr = np.asarray(pred_raw, dtype=np.float64)

        if isinstance(gt_raw, pd.DataFrame):
            gt_arr = gt_raw.reindex(obs_names).to_numpy(dtype=np.float64)
        else:
            gt_arr = np.asarray(gt_raw, dtype=np.float64)

    if gt_arr.shape != pred_arr.shape:
        raise ValueError(
            f"Deconvolution proportion shape mismatch: ground_truth {gt_arr.shape} vs predicted {pred_arr.shape}."
        )
    return gt_arr, pred_arr


def _compute_deconvolution_metrics(
    adata: ad.AnnData,
    proportions_path: Path | None,
) -> dict[str, float | None]:
    """Compute MAE and Pearson r for spot-level cell-type deconvolution if GT & predictions exist."""
    if "ground_truth_proportions" not in adata.obsm:
        return {}

    if proportions_path is not None:
        if not proportions_path.exists():
            raise FileNotFoundError(f"Proportions CSV not found: {proportions_path}")
        pred_raw: Any = pd.read_csv(proportions_path, index_col=0)
    elif "cell_proportions" in adata.obsm:
        pred_raw = adata.obsm["cell_proportions"]
    else:
        return {}

    gt_arr, pred_arr = _align_proportions(
        adata.obsm["ground_truth_proportions"],
        pred_raw,
        adata.obs_names,
    )
    valid = np.isfinite(gt_arr) & np.isfinite(pred_arr)
    if not np.any(valid):
        return {
            "deconv_mae": None,
            "deconv_pearson_r": None,
        }

    mae = float(np.mean(np.abs(pred_arr[valid] - gt_arr[valid])))
    r_val = _safe_pearsonr(gt_arr[valid], pred_arr[valid])
    return {
        "deconv_mae": mae,
        "deconv_pearson_r": r_val,
    }


def evaluate_stinr(
    input_path: Path,
    proportions_path: Path | None = None,
) -> dict[str, Any]:
    """Load STINR output AnnData and compute all applicable evaluation metrics."""
    if not input_path.exists():
        raise FileNotFoundError(f"Input AnnData file not found: {input_path}")

    adata = ad.read_h5ad(input_path)
    omni_s = adata.uns.get("omni_s", {})
    if not isinstance(omni_s, dict):
        omni_s = {}

    n_slices = int(adata.obs["slice_id"].nunique()) if "slice_id" in adata.obs else 1
    granularity = str(omni_s.get("granularity", "spot"))
    is_true_3d = bool(omni_s.get("is_true_3d", False))

    metrics: dict[str, Any] = {
        "n_spots": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "n_slices": n_slices,
        "granularity": granularity,
        "is_true_3d": is_true_3d,
    }
    metrics.update(_compute_reconstruction_metrics(adata))
    metrics.update(_compute_spatial_domain_metrics(adata))
    metrics.update(_compute_deconvolution_metrics(adata, proportions_path))
    return metrics


def _format_metric(value: float | None, precision: int = 4) -> str:
    """Format numeric metric for console summary."""
    if value is None:
        return "N/A"
    return f"{value:.{precision}f}"


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Evaluate STINR reconstructed expression, spatial domains, and spot-level deconvolution."
    )
    parser.add_argument(
        "--input",
        required=True,
        type=Path,
        help="Path to STINR output AnnData (.h5ad).",
    )
    parser.add_argument(
        "--output",
        required=True,
        type=Path,
        help="Path to output metrics JSON file.",
    )
    parser.add_argument(
        "--proportions",
        required=False,
        default=None,
        type=Path,
        help="Optional path to predicted spot-level cell_proportions.csv.",
    )
    return parser.parse_args()


def main() -> None:
    """CLI entrypoint."""
    args = parse_args()
    metrics = evaluate_stinr(args.input, args.proportions)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8") as fh:
        json.dump(metrics, fh, indent=2, ensure_ascii=False)

    coord_mode = "True 3D" if metrics["is_true_3d"] else "2D Multi-slice / Slice View"
    print("=== STINR Evaluation Summary ===")
    print(
        f"Dataset      : {metrics['n_spots']} {metrics['granularity']}s, "
        f"{metrics['n_genes']} genes, {metrics['n_slices']} slice(s) ({coord_mode})"
    )
    print(
        f"Recon        : MSE={_format_metric(metrics.get('recon_mse'))}, "
        f"RMSE={_format_metric(metrics.get('recon_rmse'))}, "
        f"Pearson_r={_format_metric(metrics.get('recon_pearson_r'))}"
    )
    if "spatial_domain_ari" in metrics or "spatial_domain_nmi" in metrics:
        print(
            f"SpatialDomain: ARI={_format_metric(metrics.get('spatial_domain_ari'))}, "
            f"NMI={_format_metric(metrics.get('spatial_domain_nmi'))}"
        )
    if "deconv_mae" in metrics or "deconv_pearson_r" in metrics:
        print(
            f"Deconvolution: MAE={_format_metric(metrics.get('deconv_mae'))}, "
            f"Pearson_r={_format_metric(metrics.get('deconv_pearson_r'))}"
        )
    print(f"Saved JSON   : {args.output}")


if __name__ == "__main__":
    main()
