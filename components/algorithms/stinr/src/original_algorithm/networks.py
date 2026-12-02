"""Core neural network modules for STINR (Spatial Transcriptomics Implicit Neural Representation)."""

from __future__ import annotations

import math

import torch
import torch.nn as nn
import torch.nn.functional as F


class DenseLayer(nn.Module):
    """Linear layer with Glorot-style uniform initialization or zero initialization."""

    def __init__(self, c_in: int, c_out: int, zero_init: bool = False) -> None:
        super().__init__()
        self.linear = nn.Linear(c_in, c_out)
        if zero_init:
            nn.init.zeros_(self.linear.weight)
        else:
            bound = math.sqrt(6.0 / (c_in + c_out))
            nn.init.uniform_(self.linear.weight, -bound, bound)
        nn.init.zeros_(self.linear.bias)

    def forward(self, node_feats: torch.Tensor) -> torch.Tensor:
        return self.linear(node_feats)


class SineLayer(nn.Module):
    """SIREN-style sine activation linear layer."""

    def __init__(
        self,
        c_in: int,
        c_out: int,
        bias: bool = True,
        zero_init: bool = False,
        omega_0: float = 1.0,
    ) -> None:
        super().__init__()
        self.omega_0 = omega_0
        self.zero_init = zero_init
        self.in_features = c_in
        self.linear = nn.Linear(c_in, c_out, bias=bias)

        if self.zero_init:
            nn.init.zeros_(self.linear.weight)
        else:
            bound = math.sqrt(6.0 / (c_in + c_out))
            nn.init.uniform_(self.linear.weight, -bound, bound)
        if bias and self.linear.bias is not None:
            nn.init.zeros_(self.linear.bias)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return torch.sin(self.omega_0 * self.linear(x))


def _build_inr(
    n_genes: int,
    inr_width: int,
    inr_depth: int,
    omega_0: float,
) -> nn.Sequential:
    """Build the 3D-coordinate-to-expression SIREN MLP f_theta: R^3 -> R^G."""
    if inr_depth < 2:
        raise ValueError(f"inr_depth must be >= 2, got {inr_depth}")
    if inr_width <= 0:
        raise ValueError(f"inr_width must be > 0, got {inr_width}")

    layers: list[nn.Module] = [SineLayer(3, inr_width, omega_0=omega_0)]
    if inr_depth == 2:
        layers.append(DenseLayer(inr_width, n_genes))
    elif inr_depth == 3:
        bottleneck_dim = min(30, inr_width)
        layers.append(SineLayer(inr_width, bottleneck_dim, omega_0=omega_0))
        layers.append(DenseLayer(bottleneck_dim, n_genes))
    else:
        for _ in range(inr_depth - 3):
            layers.append(SineLayer(inr_width, inr_width, omega_0=omega_0))
        bottleneck_dim = min(30, inr_width)
        layers.append(SineLayer(inr_width, bottleneck_dim, omega_0=omega_0))
        layers.append(DenseLayer(bottleneck_dim, n_genes))
    return nn.Sequential(*layers)


class DeconvNet(nn.Module):
    """STINR joint INR reconstruction, latent encoding, and Poisson deconvolution network."""

    def __init__(
        self,
        n_genes: int,
        n_slices: int,
        n_celltypes: int = 0,
        inr_width: int = 200,
        inr_depth: int = 4,
        enc_width: int = 128,
        latent_dim: int = 32,
        slice_emb_dim: int = 16,
        omega_0: float = 1.0,
        deconv_weight: float = 0.1,
        reg_weight: float = 1.0,
    ) -> None:
        super().__init__()
        if n_genes <= 0:
            raise ValueError(f"n_genes must be > 0, got {n_genes}")
        if n_slices <= 0:
            raise ValueError(f"n_slices must be > 0, got {n_slices}")
        if enc_width <= 0:
            raise ValueError(f"enc_width must be > 0, got {enc_width}")
        if latent_dim <= 0:
            raise ValueError(f"latent_dim must be > 0, got {latent_dim}")

        self.n_genes = n_genes
        self.n_slices = n_slices
        self.n_celltypes = n_celltypes
        self.deconv_weight = float(deconv_weight)
        self.reg_weight = float(reg_weight)

        # f_theta: R^3 -> R^G (SIREN / Sine-MLP INR)
        self.inr = _build_inr(
            n_genes=n_genes,
            inr_width=inr_width,
            inr_depth=inr_depth,
            omega_0=omega_0,
        )

        # g_omega: R^G -> R^r (2-layer Sine-MLP gene encoder)
        self.gene_encoder = nn.Sequential(
            SineLayer(n_genes, enc_width, omega_0=omega_0),
            DenseLayer(enc_width, latent_dim),
        )

        # q_kappa: R^r -> R^G (auxiliary reconstruction regularization network)
        self.decoder = nn.Sequential(
            SineLayer(latent_dim, inr_width, omega_0=omega_0),
            DenseLayer(inr_width, n_genes),
        )

        if n_celltypes > 0:
            # h_phi: R^r -> R^C (2-layer Sine-MLP + Softmax in forward)
            self.deconv_beta_layer = nn.Sequential(
                SineLayer(latent_dim, enc_width, omega_0=omega_0),
                DenseLayer(enc_width, n_celltypes, zero_init=True),
            )
            # b_psi(Z) + gamma batch effect module
            self.slice_emb = nn.Embedding(n_slices, slice_emb_dim)
            self.deconv_alpha_layer = DenseLayer(
                latent_dim + slice_emb_dim, 1, zero_init=True
            )
            self.gamma = nn.Parameter(torch.zeros(n_slices, n_genes))
        else:
            self.deconv_beta_layer = None
            self.slice_emb = None
            self.deconv_alpha_layer = None
            self.gamma = None

    def encode(self, coord: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        """Map normalized 3D coordinates (N, 3) to latent Z and reconstructed X_rec."""
        x_rec = self.inr(coord)
        z = self.gene_encoder(x_rec)
        return z, x_rec

    def deconvolutioner(
        self, z: torch.Tensor, slice_label_emb: torch.Tensor
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Compute cell-type proportions beta and spot-level log-rate offset alpha."""
        if self.deconv_beta_layer is None or self.deconv_alpha_layer is None:
            raise RuntimeError("Deconvolution layers were not initialized (n_celltypes == 0).")
        logits = self.deconv_beta_layer(z)
        beta = F.softmax(logits, dim=1)
        h = torch.sin(torch.cat((z, slice_label_emb), dim=1))
        alpha = self.deconv_alpha_layer(h)
        return beta, alpha

    def forward(
        self,
        coord: torch.Tensor,
        node_feats: torch.Tensor,
        count_matrix: torch.Tensor | None = None,
        library_size: torch.Tensor | None = None,
        slice_label: torch.Tensor | None = None,
        basis: torch.Tensor | None = None,
    ) -> tuple[
        torch.Tensor,
        torch.Tensor,
        torch.Tensor,
        torch.Tensor,
        torch.Tensor | None,
        dict[str, torch.Tensor],
    ]:
        z, x_rec = self.encode(coord)
        x_reg = self.decoder(z)

        # Per-spot sum-over-genes MSE aligns scale with per-spot Poisson NLL
        loss_rec = torch.mean(torch.sum((node_feats - x_rec) ** 2, dim=1))
        loss_reg = self.reg_weight * torch.mean(torch.sum((node_feats - x_reg) ** 2, dim=1))

        if basis is not None and self.n_celltypes > 0:
            if count_matrix is None or library_size is None or slice_label is None:
                raise ValueError(
                    "count_matrix, library_size, and slice_label are required when basis is provided."
                )
            if self.slice_emb is None or self.gamma is None:
                raise RuntimeError("Batch effect modules were not initialized.")
            slice_label_emb = self.slice_emb(slice_label)
            beta, alpha = self.deconvolutioner(z, slice_label_emb)
            log_lam = (
                torch.log(torch.matmul(beta, basis) + 1e-6)
                + alpha
                + self.gamma[slice_label]
            )
            log_lam = torch.clamp(log_lam, min=-20.0, max=20.0)
            lam = torch.exp(log_lam)
            loss_deconv = -torch.mean(
                torch.sum(
                    count_matrix * (torch.log(library_size + 1e-6) + log_lam)
                    - library_size * lam,
                    dim=1,
                )
            )
            total_loss = loss_rec + loss_reg + self.deconv_weight * loss_deconv
        else:
            beta = None
            loss_deconv = x_rec.new_tensor(0.0)
            total_loss = loss_rec + loss_reg

        loss_parts = {
            "loss_rec": loss_rec.detach(),
            "loss_reg": loss_reg.detach(),
            "loss_deconv": loss_deconv.detach(),
        }
        return total_loss, x_rec, x_reg, z, beta, loss_parts

    @torch.no_grad()
    def evaluate(
        self,
        coord: torch.Tensor,
        slice_label: torch.Tensor | None = None,
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor | None]:
        """Run inference to obtain reconstructed X_rec, latent Z, and optional beta."""
        z, x_rec = self.encode(coord)
        if self.n_celltypes > 0 and self.slice_emb is not None and slice_label is not None:
            slice_label_emb = self.slice_emb(slice_label)
            beta, _ = self.deconvolutioner(z, slice_label_emb)
        else:
            beta = None
        return x_rec, z, beta
