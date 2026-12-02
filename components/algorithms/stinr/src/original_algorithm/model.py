"""STINR training and inference model wrapper."""

from __future__ import annotations

import random
from dataclasses import dataclass

import numpy as np
import torch
import torch.optim as optim

from .networks import DeconvNet


def set_seed(seed: int) -> None:
    """Configure deterministic seeds across Python, NumPy, and PyTorch."""
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed(seed)
        torch.cuda.manual_seed_all(seed)
    torch.backends.cudnn.benchmark = False
    torch.backends.cudnn.deterministic = True


def resolve_device(device: str = "auto") -> torch.device:
    """Resolve PyTorch compute device with automatic CPU fallback."""
    req = (device or "auto").strip().lower()
    if req == "auto":
        return torch.device("cuda" if torch.cuda.is_available() else "cpu")
    if req == "cpu":
        return torch.device("cpu")
    if req.startswith("cuda"):
        if not torch.cuda.is_available():
            raise RuntimeError(f"CUDA device '{device}' requested, but CUDA is not available.")
        return torch.device(req)
    raise ValueError(f"Unsupported device specification: '{device}'. Use 'auto', 'cpu', or 'cuda[:idx]'.")


@dataclass
class STINRTrainResult:
    """Outputs produced by STINR training and inference."""

    x_rec: np.ndarray
    latent_z: np.ndarray
    cell_proportions: np.ndarray | None
    final_loss: float
    device: str


class STINRModel:
    """High-level trainer for STINR spatial transcriptomics reconstruction & deconvolution."""

    def __init__(
        self,
        coord_3d: np.ndarray,
        x_norm: np.ndarray,
        raw_counts: np.ndarray,
        slice_indices: np.ndarray,
        n_slices: int,
        basis: np.ndarray | None = None,
        inr_width: int = 200,
        inr_depth: int = 4,
        enc_width: int = 128,
        latent_dim: int = 32,
        slice_emb_dim: int = 16,
        omega_0: float = 3.0,
        deconv_weight: float = 0.1,
        reg_weight: float = 1.0,
        lr: float = 0.005,
        epochs: int = 300,
        seed: int = 42,
        device: str = "auto",
    ) -> None:
        if epochs <= 0:
            raise ValueError(f"epochs must be > 0, got {epochs}")
        if lr <= 0:
            raise ValueError(f"lr must be > 0, got {lr}")
        if inr_width <= 0:
            raise ValueError(f"inr_width must be > 0, got {inr_width}")
        if inr_depth < 2:
            raise ValueError(f"inr_depth must be >= 2, got {inr_depth}")
        if enc_width <= 0:
            raise ValueError(f"enc_width must be > 0, got {enc_width}")
        if latent_dim <= 0:
            raise ValueError(f"latent_dim must be > 0, got {latent_dim}")
        if deconv_weight < 0:
            raise ValueError(f"deconv_weight must be >= 0, got {deconv_weight}")

        set_seed(seed)
        self.seed = seed
        self.epochs = int(epochs)
        self.device = resolve_device(device)

        n_genes = int(x_norm.shape[1])
        n_celltypes = int(basis.shape[0]) if basis is not None else 0

        self.net = DeconvNet(
            n_genes=n_genes,
            n_slices=n_slices,
            n_celltypes=n_celltypes,
            inr_width=inr_width,
            inr_depth=inr_depth,
            enc_width=enc_width,
            latent_dim=latent_dim,
            slice_emb_dim=slice_emb_dim,
            omega_0=omega_0,
            deconv_weight=deconv_weight,
            reg_weight=reg_weight,
        ).to(self.device)

        self.optimizer = optim.Adam(self.net.parameters(), lr=lr)

        self.coord = torch.from_numpy(np.asarray(coord_3d, dtype=np.float32)).to(self.device)
        self.x_norm = torch.from_numpy(np.asarray(x_norm, dtype=np.float32)).to(self.device)
        self.counts = torch.from_numpy(np.asarray(raw_counts, dtype=np.float32)).to(self.device)
        self.library_size = self.counts.sum(dim=1, keepdim=True)
        self.slice_label = torch.from_numpy(np.asarray(slice_indices, dtype=np.int64)).to(self.device)

        if basis is not None:
            basis_arr = np.asarray(basis, dtype=np.float32)
            row_sums = basis_arr.sum(axis=1, keepdims=True)
            basis_norm = np.divide(
                basis_arr,
                np.where(row_sums > 0, row_sums, 1.0),
            ).astype(np.float32)
            self.basis: torch.Tensor | None = torch.from_numpy(basis_norm).to(self.device)
        else:
            self.basis = None

    def fit_predict(self) -> STINRTrainResult:
        """Train STINR for `epochs` iterations and return reconstructed outputs."""
        self.net.train()
        final_loss = float("nan")

        for epoch in range(self.epochs):
            self.optimizer.zero_grad()
            loss, _, _, _, _, _ = self.net(
                coord=self.coord,
                node_feats=self.x_norm,
                count_matrix=self.counts,
                library_size=self.library_size,
                slice_label=self.slice_label,
                basis=self.basis,
            )
            if not torch.isfinite(loss):
                raise RuntimeError(
                    f"Non-finite training loss encountered at epoch {epoch + 1}: {loss.item()}"
                )
            loss.backward()
            self.optimizer.step()
            final_loss = float(loss.detach().cpu().item())

        self.net.eval()
        x_rec_t, z_t, beta_t = self.net.evaluate(
            coord=self.coord,
            slice_label=self.slice_label if self.basis is not None else None,
        )

        x_rec = x_rec_t.detach().cpu().numpy().astype(np.float32, copy=False)
        latent_z = z_t.detach().cpu().numpy().astype(np.float32, copy=False)
        cell_proportions = (
            beta_t.detach().cpu().numpy().astype(np.float32, copy=False)
            if beta_t is not None
            else None
        )

        return STINRTrainResult(
            x_rec=x_rec,
            latent_z=latent_z,
            cell_proportions=cell_proportions,
            final_loss=final_loss,
            device=str(self.device),
        )
