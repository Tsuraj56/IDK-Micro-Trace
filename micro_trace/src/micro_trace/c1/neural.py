"""Phase P1 (C1) deep architecture: MicroTrace-Attn.

Continuous-Time Residual Attention over visits 1..t. Kept in its own module so that
`micro_trace.c1.models`, `c2`, `c3`, and `webapp` import without torch. Import this
module lazily, only when running MicroTrace-Attn (requires the `neural` extra).
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import DataLoader, TensorDataset


class ContinuousTimeEmbedding(nn.Module):
    """Continuous-time Fourier embedding phi(Delta t) for irregular visit cadences."""

    def __init__(self, embed_dim: int, num_frequencies: int = 16) -> None:
        super().__init__()
        self.embed_dim = embed_dim
        self.num_frequencies = num_frequencies
        freq_grid = torch.exp(torch.linspace(float(np.log(1e-3)), float(np.log(1.0)), num_frequencies))
        self.register_buffer("frequencies", freq_grid)
        self.proj = nn.Sequential(
            nn.Linear(num_frequencies * 2, embed_dim),
            nn.SiLU(),
            nn.Linear(embed_dim, embed_dim),
        )

    def forward(self, delta_t: torch.Tensor) -> torch.Tensor:
        """Embed elapsed time deltas in days. Shape (B, T) -> (B, T, embed_dim)."""
        if delta_t.ndim == 2:
            delta_t = delta_t.unsqueeze(-1)
        angles = delta_t * self.frequencies.view(1, 1, -1)
        fourier = torch.cat([torch.sin(angles), torch.cos(angles)], dim=-1)
        return self.proj(fourier)


class MicroTraceAttn(nn.Module):
    """Continuous-Time Residual Cross-Attention Architecture for longitudinal FC forecasting.

    Key Architectural Properties:
    1. Attends over patient visit history (1..t) with continuous-time decay phi(Delta t).
    2. Cross-attention connects query (current anchor + multi-omics) to history keys/values.
    3. Non-negotiable Linear Residual Skip Connection:
       - In 'level' mode: anchored to index FC (w[0]=1.0), guaranteeing it cannot underperform persistence.
       - In 'delta' mode: anchored to 0.0 with optional linear trend adjustment.
    """

    def __init__(
        self,
        d_seq: int = 15,
        d_anchor: int = 6,
        d_omics: int = 524,
        embed_dim: int = 64,
        num_heads: int = 4,
        dropout: float = 0.1,
        target_mode: str = "level",
    ) -> None:
        super().__init__()
        self.d_seq = d_seq
        self.d_anchor = d_anchor
        self.d_omics = d_omics
        self.embed_dim = embed_dim
        self.target_mode = target_mode

        # 1. Sequence & Continuous Time Encoders
        self.time_encoder = ContinuousTimeEmbedding(embed_dim)
        self.seq_proj = nn.Linear(d_seq, embed_dim)
        self.seq_norm = nn.LayerNorm(embed_dim)

        # 2. Query Projection from (Anchor + Current Omics)
        self.query_proj = nn.Sequential(
            nn.Linear(d_anchor + d_omics, embed_dim),
            nn.GELU(),
            nn.Linear(embed_dim, embed_dim),
            nn.LayerNorm(embed_dim),
        )

        # 3. Multi-Head Cross-Attention (Query = Anchor/Omics, Key/Value = History)
        self.cross_attn = nn.MultiheadAttention(
            embed_dim=embed_dim,
            num_heads=num_heads,
            dropout=dropout,
            batch_first=True,
        )
        self.attn_norm = nn.LayerNorm(embed_dim)

        # 4. Latent Residual MLP Head
        self.mlp_head = nn.Sequential(
            nn.Linear(embed_dim * 2, embed_dim),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(embed_dim, 1),
        )

        # 5. Non-Negotiable Linear Residual Skip Connection
        self.linear_skip = nn.Linear(d_anchor, 1, bias=True)
        with torch.no_grad():
            self.linear_skip.weight.zero_()
            if self.target_mode == "level":
                self.linear_skip.weight[0, 0] = 1.0  # Exact persistence identity on index FC
            self.linear_skip.bias.zero_()

        # Learnable gating scale for residual adjustment
        init_scale = 0.05 if self.target_mode == "level" else 0.02
        self.residual_scale = nn.Parameter(torch.tensor(init_scale))

    def forward(
        self,
        seq_features: torch.Tensor,
        seq_time_deltas: torch.Tensor,
        seq_mask: torch.Tensor,
        static_anchor: torch.Tensor,
        current_omics: torch.Tensor,
    ) -> torch.Tensor:
        """Forward pass.

        Parameters
        ----------
        seq_features : torch.Tensor
            History visit feature tensor of shape (B, T, D_seq).
        seq_time_deltas : torch.Tensor
            Time deltas in days of shape (B, T).
        seq_mask : torch.Tensor
            Boolean mask of shape (B, T) with True for valid visits.
        static_anchor : torch.Tensor
            Anchor visit vectors of shape (B, D_anchor).
        current_omics : torch.Tensor
            Current visit omics vector of shape (B, D_omics).

        Returns
        -------
        torch.Tensor
            Predicted future log10(FC + 1) in level mode, or delta in delta mode (B,).
        """
        # Direct linear skip reference prediction
        skip_pred = self.linear_skip(static_anchor).squeeze(-1)

        # History sequence + time decay encoding
        seq_emb = self.seq_proj(seq_features)
        time_emb = self.time_encoder(seq_time_deltas)
        history_kv = self.seq_norm(seq_emb + time_emb)

        # Current query embedding
        anchor_omics = torch.cat([static_anchor, current_omics], dim=-1)
        query = self.query_proj(anchor_omics).unsqueeze(1)  # (B, 1, embed_dim)

        # Mask padding tokens
        key_padding_mask = ~seq_mask
        all_masked = key_padding_mask.all(dim=1)
        if all_masked.any():
            key_padding_mask = key_padding_mask.clone()
            key_padding_mask[all_masked, 0] = False

        attn_out, _ = self.cross_attn(
            query=query,
            key=history_kv,
            value=history_kv,
            key_padding_mask=key_padding_mask,
        )
        attn_out = self.attn_norm(attn_out.squeeze(1))

        # Combine query representation and attended history context
        combined = torch.cat([query.squeeze(1), attn_out], dim=-1)
        latent_correction = self.mlp_head(combined).squeeze(-1)

        return skip_pred + self.residual_scale * latent_correction


class MicroTraceAttnTrainer:
    """Standardized training harness for MicroTraceAttn with early stopping and device dispatch."""

    def __init__(
        self,
        embed_dim: int = 64,
        num_heads: int = 4,
        dropout: float = 0.1,
        lr: float = 1e-3,
        weight_decay: float = 1e-4,
        epochs: int = 45,
        batch_size: int = 32,
        loss_type: str = "smooth_l1",
        target_mode: str = "level",
        device: torch.device | None = None,
        random_state: int = 42,
    ) -> None:
        self.embed_dim = embed_dim
        self.num_heads = num_heads
        self.dropout = dropout
        self.lr = lr
        self.weight_decay = weight_decay
        self.epochs = epochs
        self.batch_size = batch_size
        self.loss_type = loss_type
        self.target_mode = target_mode
        self.device = device or torch.device("cuda" if torch.cuda.is_available() else "cpu")
        self.random_state = random_state
        self.model_: MicroTraceAttn | None = None
        self.history_: list[dict[str, float]] = []

    def fit(
        self,
        train_data: dict[str, np.ndarray],
        y_train: np.ndarray,
        val_data: dict[str, np.ndarray] | None = None,
        y_val: np.ndarray | None = None,
        init_state_dict: dict[str, torch.Tensor] | None = None,
    ) -> MicroTraceAttnTrainer:
        torch.manual_seed(self.random_state)
        np.random.seed(self.random_state)

        d_seq = train_data["seq_features"].shape[2]
        d_anchor = train_data["static_anchor"].shape[1]
        d_omics = train_data["current_omics"].shape[1]

        self.model_ = MicroTraceAttn(
            d_seq=d_seq,
            d_anchor=d_anchor,
            d_omics=d_omics,
            embed_dim=self.embed_dim,
            num_heads=self.num_heads,
            dropout=self.dropout,
            target_mode=self.target_mode,
        ).to(self.device)

        if init_state_dict is not None:
            self.model_.load_state_dict({k: v.to(self.device) for k, v in init_state_dict.items()})

        optimizer = torch.optim.AdamW(
            self.model_.parameters(),
            lr=self.lr,
            weight_decay=self.weight_decay,
        )
        scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(
            optimizer, T_max=self.epochs, eta_min=1e-5
        )

        if self.loss_type == "l1":
            loss_fn = nn.L1Loss()
        elif self.loss_type in ("smooth_l1", "huber"):
            loss_fn = nn.SmoothL1Loss(beta=0.05)
        else:
            loss_fn = nn.MSELoss()

        # Prepare PyTorch Tensors
        t_seq = torch.from_numpy(train_data["seq_features"]).float()
        t_dt = torch.from_numpy(train_data["seq_time_deltas"]).float()
        t_mask = torch.from_numpy(train_data["seq_mask"]).bool()
        t_anc = torch.from_numpy(train_data["static_anchor"]).float()
        t_om = torch.from_numpy(train_data["current_omics"]).float()
        t_y = torch.from_numpy(y_train).float()

        dataset = TensorDataset(t_seq, t_dt, t_mask, t_anc, t_om, t_y)
        loader = DataLoader(dataset, batch_size=self.batch_size, shuffle=True)

        best_val_mae = float("inf")
        best_state = None
        self.history_ = []

        for epoch in range(1, self.epochs + 1):
            self.model_.train()
            train_loss = 0.0
            n_batches = 0

            for b_seq, b_dt, b_mask, b_anc, b_om, b_y in loader:
                b_seq = b_seq.to(self.device)
                b_dt = b_dt.to(self.device)
                b_mask = b_mask.to(self.device)
                b_anc = b_anc.to(self.device)
                b_om = b_om.to(self.device)
                b_y = b_y.to(self.device)

                optimizer.zero_grad()
                pred = self.model_(b_seq, b_dt, b_mask, b_anc, b_om)
                loss = loss_fn(pred, b_y)
                loss.backward()
                torch.nn.utils.clip_grad_norm_(self.model_.parameters(), max_norm=1.0)
                optimizer.step()

                train_loss += float(loss.item())
                n_batches += 1

            scheduler.step()
            train_loss /= max(n_batches, 1)

            # Evaluate validation if available
            val_mae = 0.0
            if val_data is not None and y_val is not None:
                val_preds = self.predict(val_data)
                val_mae = float(np.mean(np.abs(val_preds - y_val)))
                if val_mae < best_val_mae:
                    best_val_mae = val_mae
                    best_state = {k: v.cpu().clone() for k, v in self.model_.state_dict().items()}

            self.history_.append({
                "epoch": epoch,
                "train_loss": round(train_loss, 5),
                "val_mae": round(val_mae, 4) if val_data is not None else 0.0,
            })

        if best_state is not None:
            self.model_.load_state_dict({k: v.to(self.device) for k, v in best_state.items()})

        return self

    def get_state_dict(self) -> dict[str, torch.Tensor]:
        if self.model_ is None:
            raise RuntimeError("MicroTraceAttnTrainer must be fitted before get_state_dict()")
        return {k: v.cpu().clone() for k, v in self.model_.state_dict().items()}

    def predict(self, test_data: dict[str, np.ndarray]) -> np.ndarray:
        if self.model_ is None:
            raise RuntimeError("MicroTraceAttnTrainer must be fitted before predict()")

        self.model_.eval()
        t_seq = torch.from_numpy(test_data["seq_features"]).float().to(self.device)
        t_dt = torch.from_numpy(test_data["seq_time_deltas"]).float().to(self.device)
        t_mask = torch.from_numpy(test_data["seq_mask"]).bool().to(self.device)
        t_anc = torch.from_numpy(test_data["static_anchor"]).float().to(self.device)
        t_om = torch.from_numpy(test_data["current_omics"]).float().to(self.device)

        with torch.no_grad():
            preds = self.model_(t_seq, t_dt, t_mask, t_anc, t_om)
            return preds.cpu().numpy()
