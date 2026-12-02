"""4-in-1 publication-grade visualization script for STINR Demo1 results.

Generates a 2x2 overview PNG figure:
  - Panel A: Observed / Noisy Gene Expression (layers["log_norm"])
  - Panel B: STINR Reconstructed / Denoised Expression (adata.X) with gene MSE
  - Panel C: Spatial Domain Detection (obs["spatial_domain"]) with optional ARI
  - Panel D: Cell-type Deconvolution dominant cell-type spatial map [0, 1],
             or Latent Z (PC1) fallback when no scRNA-seq reference is provided.

Strictly follows Omni-S GLOSSARY.md and spatial_data_schema.md:
spot-level granularity and 2D multi-slice semantics are explicitly labeled.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.decomposition import PCA


def _to_dense_1d(matrix: Any, col_idx: int) -> np.ndarray:
    """Extract a single gene column as a dense float64 1D NumPy array."""
    col = matrix[:, col_idx]
    if sp.issparse(col):
        return col.toarray().ravel().astype(np.float64, copy=False)
    return np.asarray(col, dtype=np.float64).ravel()


def _to_dense_2d(matrix: Any) -> np.ndarray:
    """Convert a sparse or dense matrix to a dense float64 2D NumPy array."""
    if sp.issparse(matrix):
        return matrix.toarray().astype(np.float64, copy=False)
    return np.asarray(matrix, dtype=np.float64)


def _normalize_slice_id(val: Any) -> str:
    """Normalize slice identifiers so int 1, float 1.0, and str '1' match consistently."""
    if isinstance(val, (int, np.integer)):
        return str(int(val))
    if isinstance(val, (float, np.floating)) and float(val).is_integer():
        return str(int(val))
    s = str(val).strip()
    if s.endswith(".0"):
        prefix = s[:-2]
        if prefix.lstrip("-").isdigit():
            return prefix
    return s


def _select_slice(adata: ad.AnnData, slice_id: str) -> tuple[ad.AnnData, str]:
    """Filter AnnData to the requested slice_id while preserving order."""
    target = _normalize_slice_id(slice_id)
    if "slice_id" not in adata.obs:
        return adata, target

    normalized = adata.obs["slice_id"].map(_normalize_slice_id)
    mask = (normalized == target).to_numpy()
    if not np.any(mask):
        available = sorted(normalized.unique().tolist())
        raise ValueError(
            f"Requested slice_id='{slice_id}' not found. Available slice_id values: {available}"
        )
    return adata[mask].copy(), target


def _select_gene(adata_slice: ad.AnnData, gene_name: str | None) -> tuple[str, int]:
    """Select target gene by name or highest variance in log_norm (fallback: X)."""
    if gene_name is not None:
        if gene_name not in adata_slice.var_names:
            raise ValueError(f"Requested gene '{gene_name}' not found in adata.var_names.")
        idx = int(adata_slice.var_names.get_loc(gene_name))
        return gene_name, idx

    source = adata_slice.layers["log_norm"] if "log_norm" in adata_slice.layers else adata_slice.X
    mat = _to_dense_2d(source)
    if mat.shape[0] > 1:
        variances = np.var(mat, axis=0)
    else:
        variances = np.abs(mat[0])
    idx = int(np.nanargmax(variances))
    return str(adata_slice.var_names[idx]), idx


def _load_metrics(metrics_path: Path | None) -> dict[str, Any]:
    """Load optional metrics JSON dictionary."""
    if metrics_path is None:
        return {}
    if not metrics_path.exists():
        raise FileNotFoundError(f"Metrics JSON not found: {metrics_path}")
    with metrics_path.open("r", encoding="utf-8") as fh:
        data = json.load(fh)
    return data if isinstance(data, dict) else {}


def _load_slice_proportions(
    adata: ad.AnnData,
    adata_slice: ad.AnnData,
    proportions_path: Path | None,
) -> pd.DataFrame | None:
    """Load spot-level cell-type proportions aligned to adata_slice.obs_names."""
    raw: Any = None
    if proportions_path is not None:
        if not proportions_path.exists():
            raise FileNotFoundError(f"Proportions CSV not found: {proportions_path}")
        raw = pd.read_csv(proportions_path, index_col=0)
    elif "cell_proportions" in adata.obsm:
        raw = adata.obsm["cell_proportions"]
    else:
        return None

    if isinstance(raw, pd.DataFrame):
        df = raw.reindex(adata_slice.obs_names)
    else:
        arr = np.asarray(raw, dtype=np.float64)
        col_names = None
        if "cell_type_names" in adata.uns:
            col_names = list(adata.uns["cell_type_names"])
        elif isinstance(adata.uns.get("omni_s"), dict) and "cell_types" in adata.uns["omni_s"]:
            col_names = list(adata.uns["omni_s"]["cell_types"])
        if col_names is None or len(col_names) != arr.shape[1]:
            col_names = [f"CellType_{i}" for i in range(arr.shape[1])]
        full_df = pd.DataFrame(arr, index=adata.obs_names, columns=col_names)
        df = full_df.reindex(adata_slice.obs_names)

    if df.empty or df.isna().all().all():
        return None
    return df


def _extract_latent_pc1(adata_slice: ad.AnnData) -> tuple[np.ndarray, str]:
    """Extract PC1 of latent Z from obsm (or fallback to expression PC1)."""
    candidate_keys = ["Z", "latent_z", "X_stinr", "latent", "X_pca"]
    chosen_key: str | None = None
    for key in candidate_keys:
        if key in adata_slice.obsm:
            chosen_key = key
            break
    if chosen_key is None:
        for key in adata_slice.obsm.keys():
            if "latent" in key.lower() or key.lower() == "z":
                chosen_key = key
                break

    if chosen_key is not None:
        z_mat = _to_dense_2d(adata_slice.obsm[chosen_key])
        source_label = "Latent Z (PC1) - No scRNA-seq Reference"
    else:
        z_mat = _to_dense_2d(adata_slice.X)
        source_label = "Latent Z (PC1) - No scRNA-seq Reference"

    if z_mat.shape[1] == 1 or z_mat.shape[0] < 2:
        return z_mat[:, 0], source_label

    pc1 = PCA(n_components=1, random_state=0).fit_transform(z_mat)[:, 0]
    return pc1, source_label


def _style_spatial_ax(ax: plt.Axes, title: str, coord_unit: str) -> None:
    """Apply consistent publication-grade styling to a spatial scatter panel."""
    ax.set_title(title, fontsize=11.5, fontweight="bold", pad=8)
    ax.set_xlabel(f"Spatial X ({coord_unit})", fontsize=9.5)
    ax.set_ylabel(f"Spatial Y ({coord_unit})", fontsize=9.5)
    ax.set_aspect("equal", adjustable="datalim")
    ax.tick_params(labelsize=8.5)
    ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.25)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#888888")
    ax.spines["bottom"].set_color("#888888")


def _add_badge(ax: plt.Axes, text: str) -> None:
    """Place a crisp annotation badge in the top-left corner of an axes."""
    ax.text(
        0.03,
        0.97,
        text,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=8.8,
        fontweight="medium",
        color="#1f2937",
        bbox=dict(
            boxstyle="round,pad=0.32",
            facecolor="white",
            edgecolor="#cbd5e1",
            alpha=0.90,
            linewidth=0.8,
        ),
        zorder=6,
    )


def _sort_domain_labels(labels: list[str]) -> list[str]:
    """Sort discrete domain names numerically if possible, otherwise lexicographically."""
    def _sort_key(val: str) -> tuple[int, float | str]:
        try:
            return (0, float(val))
        except ValueError:
            return (1, val)

    return sorted(labels, key=_sort_key)


def _discrete_colors(n_categories: int) -> list[Any]:
    """Return a high-contrast discrete color list for spatial domains."""
    if n_categories <= 10:
        cmap = plt.get_cmap("tab10")
        return [cmap(i) for i in range(n_categories)]
    if n_categories <= 20:
        cmap = plt.get_cmap("tab20")
        return [cmap(i) for i in range(n_categories)]
    cmap = plt.get_cmap("gist_ncar")
    return [cmap(i / max(n_categories, 1)) for i in range(n_categories)]


def plot_stinr_overview(
    input_path: Path,
    output_path: Path,
    metrics_path: Path | None = None,
    proportions_path: Path | None = None,
    slice_id: str = "1",
    gene_name: str | None = None,
) -> Path:
    """Create and save the 2x2 STINR Demo1 overview PNG figure."""
    if not input_path.exists():
        raise FileNotFoundError(f"Input AnnData file not found: {input_path}")

    adata = ad.read_h5ad(input_path)
    if "spatial" not in adata.obsm:
        raise KeyError("Missing required spatial coordinates in adata.obsm['spatial'].")

    adata_slice, slice_label = _select_slice(adata, slice_id)
    coords = np.asarray(adata_slice.obsm["spatial"], dtype=np.float64)[:, :2]
    x_coord, y_coord = coords[:, 0], coords[:, 1]

    omni_s = adata.uns.get("omni_s", {})
    if not isinstance(omni_s, dict):
        omni_s = {}
    granularity = str(omni_s.get("granularity", "spot")).lower()
    granularity_label = "Spot-level" if granularity == "spot" else f"{granularity.capitalize()}-level"
    is_true_3d = bool(omni_s.get("is_true_3d", False))
    view_label = "True 3D View" if is_true_3d else "2D Multi-slice View"
    coord_unit = str(omni_s.get("coord_unit", "pixel"))

    selected_gene, gene_idx = _select_gene(adata_slice, gene_name)
    metrics = _load_metrics(metrics_path)
    prop_df = _load_slice_proportions(adata, adata_slice, proportions_path)

    n_spots_slice = adata_slice.n_obs
    point_size = float(np.clip(5500.0 / max(n_spots_slice, 1), 8.0, 72.0))

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "axes.edgecolor": "#888888",
        }
    )

    fig, axes = plt.subplots(
        2,
        2,
        figsize=(12, 10),
        dpi=180,
        constrained_layout=True,
    )
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Extract Panel A & Panel B expression values on shared color scale
    has_log_norm = "log_norm" in adata_slice.layers
    recon_vals = _to_dense_1d(adata_slice.X, gene_idx)
    if has_log_norm:
        obs_vals = _to_dense_1d(adata_slice.layers["log_norm"], gene_idx)
        vmin = float(min(np.nanmin(obs_vals), np.nanmin(recon_vals)))
        vmax = float(max(np.nanmax(obs_vals), np.nanmax(recon_vals)))
        gene_mse = float(np.mean((recon_vals - obs_vals) ** 2))
    else:
        obs_vals = None
        vmin = float(np.nanmin(recon_vals))
        vmax = float(np.nanmax(recon_vals))
        gene_mse = None

    if not np.isfinite(vmin) or not np.isfinite(vmax) or vmax <= vmin:
        vmin, vmax = 0.0, 1.0

    # Panel A: Observed / Noisy Gene Expression
    if obs_vals is not None:
        sc_a = ax_a.scatter(
            x_coord,
            y_coord,
            c=obs_vals,
            cmap="viridis",
            vmin=vmin,
            vmax=vmax,
            s=point_size,
            edgecolors="none",
            rasterized=n_spots_slice > 3000,
        )
        cbar_a = fig.colorbar(sc_a, ax=ax_a, fraction=0.046, pad=0.04)
        cbar_a.set_label("Log-norm Expr", fontsize=9)
        cbar_a.ax.tick_params(labelsize=8)
    else:
        ax_a.text(
            0.5,
            0.5,
            "layers['log_norm'] not available",
            transform=ax_a.transAxes,
            ha="center",
            va="center",
            fontsize=10,
            color="#6b7280",
        )
    _style_spatial_ax(ax_a, f"A. Observed / Noisy Expression ({selected_gene})", coord_unit)

    # Panel B: STINR Reconstructed / Denoised Expression
    sc_b = ax_b.scatter(
        x_coord,
        y_coord,
        c=recon_vals,
        cmap="viridis",
        vmin=vmin,
        vmax=vmax,
        s=point_size,
        edgecolors="none",
        rasterized=n_spots_slice > 3000,
    )
    cbar_b = fig.colorbar(sc_b, ax=ax_b, fraction=0.046, pad=0.04)
    cbar_b.set_label("Reconstructed Expr", fontsize=9)
    cbar_b.ax.tick_params(labelsize=8)
    _style_spatial_ax(ax_b, f"B. STINR Reconstructed Expression ({selected_gene})", coord_unit)
    if gene_mse is not None:
        _add_badge(ax_b, f"Gene MSE = {gene_mse:.4f}")

    # Panel C: Spatial Domain Detection
    if "spatial_domain" in adata_slice.obs:
        domains = adata_slice.obs["spatial_domain"].astype(str)
        unique_domains = _sort_domain_labels(domains.unique().tolist())
        colors = _discrete_colors(len(unique_domains))
        for dom, color in zip(unique_domains, colors):
            dom_mask = (domains == dom).to_numpy()
            ax_c.scatter(
                x_coord[dom_mask],
                y_coord[dom_mask],
                color=color,
                label=dom,
                s=point_size,
                edgecolors="none",
                rasterized=n_spots_slice > 3000,
            )
        ncol = 1 if len(unique_domains) <= 12 else 2
        ax_c.legend(
            title="Spatial Domain",
            title_fontsize=8.5,
            fontsize=8,
            loc="center left",
            bbox_to_anchor=(1.02, 0.5),
            frameon=True,
            facecolor="white",
            edgecolor="#cbd5e1",
            markerscale=1.2,
            ncol=ncol,
        )
    else:
        ax_c.text(
            0.5,
            0.5,
            "obs['spatial_domain'] not available",
            transform=ax_c.transAxes,
            ha="center",
            va="center",
            fontsize=10,
            color="#6b7280",
        )
    _style_spatial_ax(ax_c, "C. Spatial Domain Detection", coord_unit)
    ari_val = metrics.get("spatial_domain_ari")
    if ari_val is not None:
        _add_badge(ax_c, f"ARI = {float(ari_val):.3f}")

    # Panel D: Cell-type Deconvolution OR Latent Z (PC1) fallback
    if prop_df is not None:
        mean_props = prop_df.mean(axis=0)
        dominant_ct = str(mean_props.idxmax())
        prop_vals = prop_df[dominant_ct].to_numpy(dtype=np.float64)
        sc_d = ax_d.scatter(
            x_coord,
            y_coord,
            c=prop_vals,
            cmap="YlOrRd",
            vmin=0.0,
            vmax=1.0,
            s=point_size,
            edgecolors="none",
            rasterized=n_spots_slice > 3000,
        )
        cbar_d = fig.colorbar(sc_d, ax=ax_d, fraction=0.046, pad=0.04)
        cbar_d.set_label("Spot Proportion", fontsize=9)
        cbar_d.ax.tick_params(labelsize=8)
        _style_spatial_ax(ax_d, f"D. Cell-type Deconvolution ({dominant_ct})", coord_unit)

        badge_lines = [f"Mean Prop = {float(mean_props[dominant_ct]):.3f}"]
        if metrics.get("deconv_mae") is not None:
            badge_lines.append(f"MAE = {float(metrics['deconv_mae']):.3f}")
        _add_badge(ax_d, "\n".join(badge_lines))
    else:
        pc1_vals, fallback_title = _extract_latent_pc1(adata_slice)
        sc_d = ax_d.scatter(
            x_coord,
            y_coord,
            c=pc1_vals,
            cmap="coolwarm",
            s=point_size,
            edgecolors="none",
            rasterized=n_spots_slice > 3000,
        )
        cbar_d = fig.colorbar(sc_d, ax=ax_d, fraction=0.046, pad=0.04)
        cbar_d.set_label("Latent Z (PC1)", fontsize=9)
        cbar_d.ax.tick_params(labelsize=8)
        _style_spatial_ax(ax_d, f"D. {fallback_title}", coord_unit)
        _add_badge(ax_d, "No scRNA-seq Reference")

    fig.suptitle(
        f"STINR Spatial Overview — Slice {slice_label} ({view_label}, {granularity_label})",
        fontsize=14,
        fontweight="bold",
        y=1.02,
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return output_path


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Plot 4-in-1 STINR Demo1 overview figure (2x2 panels)."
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
        help="Path to output overview PNG image.",
    )
    parser.add_argument(
        "--metrics",
        required=False,
        default=None,
        type=Path,
        help="Optional path to evaluation metrics JSON.",
    )
    parser.add_argument(
        "--proportions",
        required=False,
        default=None,
        type=Path,
        help="Optional path to spot-level cell_proportions.csv.",
    )
    parser.add_argument(
        "--slice-id",
        required=False,
        default="1",
        type=str,
        help="Target slice_id to visualize (default: 1).",
    )
    parser.add_argument(
        "--gene",
        required=False,
        default=None,
        type=str,
        help="Gene name to plot in Panels A & B (default: highest-variance gene).",
    )
    return parser.parse_args()


def main() -> None:
    """CLI entrypoint."""
    args = parse_args()
    saved = plot_stinr_overview(
        input_path=args.input,
        output_path=args.output,
        metrics_path=args.metrics,
        proportions_path=args.proportions,
        slice_id=args.slice_id,
        gene_name=args.gene,
    )
    print(f"Saved STINR 4-in-1 overview figure: {saved}")


if __name__ == "__main__":
    main()
