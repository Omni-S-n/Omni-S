"""Generate a lightweight 2-slice synthetic spatial transcriptomics fixture.

Conforms to ``contracts/data/spatial_data_schema.md`` (v0.2) and
``docs/adr/0001-preprocessing-boundary.md`` (raw non-negative integer counts
in ``adata.X`` without normalization or HVG filtering).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd


GRID_NX = 16
GRID_NY = 12
SPOTS_PER_SLICE = GRID_NX * GRID_NY  # 192
N_SLICES = 2
N_GENES = 60
N_CELL_TYPES = 4
DOMAIN_CENTERS = np.array(
    [
        [0.25, 0.25],  # Domain_0
        [0.75, 0.25],  # Domain_1
        [0.25, 0.75],  # Domain_2
        [0.75, 0.75],  # Domain_3
    ],
    dtype=np.float64,
)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate 2-slice synthetic ST data and SC reference CSV."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("tests/fixtures/synthetic_st"),
        help="Output directory for synthetic_st.h5ad and sc_reference.csv.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for reproducible synthetic generation.",
    )
    return parser.parse_args(argv)


def _build_sc_reference(rng: np.random.Generator) -> np.ndarray:
    """Create (4, 60) reference matrix B with clear marker gene blocks."""
    b_mat = rng.uniform(0.4, 1.2, size=(N_CELL_TYPES, N_GENES))
    markers_per_type = N_GENES // N_CELL_TYPES  # 15 genes per cell type
    for c_idx in range(N_CELL_TYPES):
        start = c_idx * markers_per_type
        end = start + markers_per_type
        b_mat[c_idx, start:end] = rng.uniform(8.0, 15.0, size=markers_per_type)
    return np.round(b_mat, 4)


def _generate_slice(
    slice_id: int,
    b_mat: np.ndarray,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[str], list[str]]:
    """Generate coordinates, domains, proportions, and raw counts for one slice."""
    cols, rows = np.meshgrid(np.arange(GRID_NX), np.arange(GRID_NY))
    cols_flat = cols.ravel()
    rows_flat = rows.ravel()

    u = cols_flat / float(GRID_NX - 1)
    v = rows_flat / float(GRID_NY - 1)
    uv = np.column_stack([u, v])

    # Base pixel coordinates (10 px spacing); slice 2 has slight shift + perturbation
    coords = np.column_stack([cols_flat * 10.0, rows_flat * 10.0])
    if slice_id == 2:
        coords[:, 0] += 1.5
        coords[:, 1] -= 1.0
        coords += rng.normal(0.0, 0.25, size=coords.shape)

    # 4 continuous tissue domains on the 2D grid (slight warp on slice 2)
    u_thresh = 0.5 if slice_id == 1 else 0.52
    v_thresh = 0.5 if slice_id == 1 else 0.48
    domain_idx = np.where(
        v < v_thresh,
        np.where(u < u_thresh, 0, 1),
        np.where(u < u_thresh, 2, 3),
    )
    domains = [f"Domain_{d}" for d in domain_idx]

    # Smooth cell-type proportions dominated by the matching domain cell type
    dists_sq = np.sum((uv[:, None, :] - DOMAIN_CENTERS[None, :, :]) ** 2, axis=2)
    smooth_weights = np.exp(-dists_sq / (2.0 * 0.30**2))
    domain_boost = np.zeros((SPOTS_PER_SLICE, N_CELL_TYPES), dtype=np.float64)
    domain_boost[np.arange(SPOTS_PER_SLICE), domain_idx] = 1.6
    weights = smooth_weights + domain_boost
    if slice_id == 2:
        weights *= rng.uniform(0.95, 1.05, size=weights.shape)
    p_true = (weights / weights.sum(axis=1, keepdims=True)).astype(np.float32)

    # Expected expression from P_true @ B with mild spatial gradient and depth factor
    mu = p_true.astype(np.float64) @ b_mat
    spatial_grad = 1.0 + 0.15 * np.sin(2.0 * np.pi * u) * np.cos(2.0 * np.pi * v)
    spot_depth = rng.uniform(0.85, 1.15, size=(SPOTS_PER_SLICE, 1))
    lam = np.clip(mu * spatial_grad[:, None] * spot_depth * 3.0, a_min=0.0, a_max=None)

    y_counts = rng.poisson(lam=lam).astype(np.float32)
    dropout_mask = rng.random(y_counts.shape) < 0.20
    y_counts[dropout_mask] = 0.0

    obs_names = [f"spot_s{slice_id}_{i}" for i in range(SPOTS_PER_SLICE)]
    return coords.astype(np.float32), p_true, y_counts, domains, obs_names


def generate_synthetic_dataset(output_dir: Path, seed: int = 42) -> tuple[Path, Path]:
    """Generate synthetic_st.h5ad and sc_reference.csv in ``output_dir``."""
    rng = np.random.default_rng(seed)
    output_dir.mkdir(parents=True, exist_ok=True)

    b_mat = _build_sc_reference(rng)

    coords_list = []
    props_list = []
    counts_list = []
    domains_all: list[str] = []
    obs_names_all: list[str] = []
    slice_ids_all: list[int] = []

    for slice_id in range(1, N_SLICES + 1):
        coords, p_true, y_counts, domains, obs_names = _generate_slice(
            slice_id=slice_id,
            b_mat=b_mat,
            rng=rng,
        )
        coords_list.append(coords)
        props_list.append(p_true)
        counts_list.append(y_counts)
        domains_all.extend(domains)
        obs_names_all.extend(obs_names)
        slice_ids_all.extend([slice_id] * SPOTS_PER_SLICE)

    x_all = np.vstack(counts_list).astype(np.float32)
    spatial_all = np.vstack(coords_list).astype(np.float32)
    props_all = np.vstack(props_list).astype(np.float32)

    gene_names = [f"Gene_{g}" for g in range(N_GENES)]
    cell_type_names = [f"CellType_{c}" for c in range(N_CELL_TYPES)]

    obs_df = pd.DataFrame(
        {
            "sample_id": pd.Series(["demo1_synthetic"] * len(obs_names_all), index=obs_names_all, dtype="object"),
            "slice_id": pd.Series(slice_ids_all, index=obs_names_all, dtype=np.int64),
            "ground_truth_domain": pd.Series(domains_all, index=obs_names_all, dtype="object"),
        },
        index=pd.Index(obs_names_all, name="spot_id"),
    )
    var_df = pd.DataFrame(index=pd.Index(gene_names, name="gene_id"))

    adata = ad.AnnData(X=x_all, obs=obs_df, var=var_df)
    adata.obsm["spatial"] = spatial_all
    adata.obsm["ground_truth_proportions"] = props_all
    adata.uns["omni_s"] = {
        "schema_version": "0.2",
        "granularity": "spot",
        "coord_unit": "pixel",
        "pixel_to_um": 1.0,
        "is_true_3d": False,
    }

    h5ad_path = output_dir / "synthetic_st.h5ad"
    adata.write_h5ad(h5ad_path, compression="gzip")

    ref_df = pd.DataFrame(
        b_mat,
        index=pd.Index(cell_type_names, name="cell_type"),
        columns=gene_names,
    )
    csv_path = output_dir / "sc_reference.csv"
    ref_df.to_csv(csv_path, encoding="utf-8")

    return h5ad_path, csv_path


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    h5ad_path, csv_path = generate_synthetic_dataset(args.output_dir, seed=args.seed)
    h5ad_kb = h5ad_path.stat().st_size / 1024.0
    csv_kb = csv_path.stat().st_size / 1024.0
    print(f"Generated {h5ad_path} ({h5ad_kb:.1f} KB)")
    print(f"Generated {csv_path} ({csv_kb:.1f} KB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
