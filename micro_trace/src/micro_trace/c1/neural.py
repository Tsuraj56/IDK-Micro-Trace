"""Phase P1 (C1) deep architecture: MicroTrace-Attn.

Continuous-Time Residual Attention over visits 1..t. Kept in its own module so that
`micro_trace.c1.models`, `c2`, `c3`, and `webapp` import without torch. Import this
module lazily, only when running MicroTrace-Attn (requires the `neural` extra).
"""

from __future__ import annotations

import os
import random
from typing import Any

import numpy as np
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


MAX_EPOCHS: int = 35  # epochs ceiling == the fixed cosine horizon T_max (Amendment s.4.5)
_COSINE_ETA_MIN: float = 1e-5


def set_deterministic(seed: int, device: torch.device | None = None) -> None:
    """Seed every RNG and force deterministic algorithms (CPU execution, Amendment s.4.5).

    `torch.use_deterministic_algorithms(True)` raises on any op without a deterministic
    implementation. `CUBLAS_WORKSPACE_CONFIG` is required by PyTorch only for CUDA/cuBLAS, so it
    is set only when a CUDA device is explicitly used.
    """
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if device is not None and device.type == "cuda":
        os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
        torch.cuda.manual_seed_all(seed)
    torch.use_deterministic_algorithms(True)


class MicroTraceAttnTrainer:
    """Training harness for MicroTraceAttn (Amendment s.4.5).

    `fit` trains on an inner split and records `best_epoch_` (lowest inner-validation MAE); it never
    restores a best state, so the fitted model is not used for scoring. A fresh trainer then calls
    `fit_fixed_epochs` on 100% of the outer training fold for exactly `best_epoch_` epochs under the
    same fixed `CosineAnnealingLR(T_max=35)`. `device=None` means CPU; CUDA only when passed explicitly.
    """

    def __init__(
        self,
        embed_dim: int = 48,
        num_heads: int = 4,
        dropout: float = 0.15,
        lr: float = 1e-3,
        weight_decay: float = 1e-3,
        epochs: int = 35,
        batch_size: int = 32,
        loss_type: str = "l1",
        target_mode: str = "delta",
        random_state: int = 42,
        device: torch.device | None = None,
    ) -> None:
        if not 1 <= epochs <= MAX_EPOCHS:
            raise ValueError(f"epochs must be in [1, {MAX_EPOCHS}] (fixed cosine T_max=35); got {epochs}")
        if loss_type not in ("l1", "smooth_l1", "huber", "mse"):
            raise ValueError(f"Unknown loss_type {loss_type!r}")
        self.embed_dim = embed_dim
        self.num_heads = num_heads
        self.dropout = dropout
        self.lr = lr
        self.weight_decay = weight_decay
        self.epochs = epochs
        self.batch_size = batch_size
        self.loss_type = loss_type
        self.target_mode = target_mode
        self.random_state = random_state
        self.device_: torch.device = torch.device("cpu") if device is None else torch.device(device)
        self.model_: MicroTraceAttn | None = None
        self.history_: list[dict[str, float]] = []
        self.best_epoch_: int | None = None
        self.n_train_: int | None = None

    # ------------------------------------------------------------------ internals
    def _loss_fn(self) -> nn.Module:
        if self.loss_type == "l1":
            return nn.L1Loss()
        if self.loss_type in ("smooth_l1", "huber"):
            return nn.SmoothL1Loss(beta=0.05)
        return nn.MSELoss()

    def _train(
        self,
        train_data: dict[str, np.ndarray],
        y_train: np.ndarray,
        n_epochs: int,
        init_state_dict: dict[str, torch.Tensor] | None,
        val_data: dict[str, np.ndarray] | None,
        y_val: np.ndarray | None,
    ) -> None:
        """Train a fresh model for `n_epochs` epochs; records `history_` (and val MAE if given)."""
        if len(y_train) != len(train_data["seq_features"]):
            raise ValueError("y_train length does not match train_data")
        set_deterministic(self.random_state, self.device_)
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
        ).to(self.device_)
        if init_state_dict is not None:
            self.model_.load_state_dict({k: v.to(self.device_) for k, v in init_state_dict.items()})

        optimizer = torch.optim.AdamW(self.model_.parameters(), lr=self.lr, weight_decay=self.weight_decay)
        scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=35, eta_min=_COSINE_ETA_MIN)
        loss_fn = self._loss_fn()

        dataset = TensorDataset(
            torch.from_numpy(train_data["seq_features"]).float(),
            torch.from_numpy(train_data["seq_time_deltas"]).float(),
            torch.from_numpy(train_data["seq_mask"]).bool(),
            torch.from_numpy(train_data["static_anchor"]).float(),
            torch.from_numpy(train_data["current_omics"]).float(),
            torch.from_numpy(np.asarray(y_train)).float(),
        )
        loader = DataLoader(
            dataset,
            batch_size=self.batch_size,
            shuffle=True,
            generator=torch.Generator().manual_seed(self.random_state),
        )

        self.n_train_ = len(dataset)
        self.history_ = []
        for epoch in range(1, n_epochs + 1):
            self.model_.train()
            epoch_lr = float(optimizer.param_groups[0]["lr"])
            train_loss, n_batches = 0.0, 0
            for b_seq, b_dt, b_mask, b_anc, b_om, b_y in loader:
                optimizer.zero_grad()
                pred = self.model_(
                    b_seq.to(self.device_), b_dt.to(self.device_), b_mask.to(self.device_),
                    b_anc.to(self.device_), b_om.to(self.device_),
                )
                loss = loss_fn(pred, b_y.to(self.device_))
                loss.backward()
                torch.nn.utils.clip_grad_norm_(self.model_.parameters(), max_norm=1.0)
                optimizer.step()
                train_loss += float(loss.item())
                n_batches += 1
            scheduler.step()

            record: dict[str, float] = {"epoch": epoch, "train_loss": train_loss / n_batches, "lr": epoch_lr}
            if val_data is not None and y_val is not None:
                record["val_mae"] = float(np.mean(np.abs(self.predict(val_data) - np.asarray(y_val))))
            self.history_.append(record)

    # ------------------------------------------------------------------ public API
    def fit(
        self,
        train_data: dict[str, np.ndarray],
        y_train: np.ndarray,
        val_data: dict[str, np.ndarray],
        y_val: np.ndarray,
        init_state_dict: dict[str, torch.Tensor] | None = None,
    ) -> MicroTraceAttnTrainer:
        """Train `epochs` epochs and record `best_epoch_` (1-based, lowest inner val MAE, ties -> earliest).

        No best-state restore: the model after `fit` is the last-epoch model and must not be used
        for scoring; use `fit_attn_inner_select_then_refit`.
        """
        if val_data is None or y_val is None:
            raise ValueError("fit requires inner validation data (val_data, y_val)")
        self._train(train_data, y_train, self.epochs, init_state_dict, val_data, y_val)
        self.best_epoch_ = int(np.argmin([h["val_mae"] for h in self.history_])) + 1
        return self

    def fit_fixed_epochs(
        self,
        train_data: dict[str, np.ndarray],
        y_train: np.ndarray,
        n_epochs: int,
        init_state_dict: dict[str, torch.Tensor] | None = None,
    ) -> MicroTraceAttnTrainer:
        """Fresh model, same seeds and fixed cosine schedule, stopped after `n_epochs`; no validation data."""
        if not 1 <= n_epochs <= MAX_EPOCHS:
            raise ValueError(f"n_epochs must be in [1, {MAX_EPOCHS}]; got {n_epochs}")
        self.best_epoch_ = None
        self._train(train_data, y_train, n_epochs, init_state_dict, None, None)
        return self

    def get_state_dict(self) -> dict[str, torch.Tensor]:
        if self.model_ is None:
            raise RuntimeError("MicroTraceAttnTrainer must be fitted before get_state_dict()")
        return {k: v.cpu().clone() for k, v in self.model_.state_dict().items()}

    def predict(self, test_data: dict[str, np.ndarray]) -> np.ndarray:
        if self.model_ is None:
            raise RuntimeError("MicroTraceAttnTrainer must be fitted before predict()")

        self.model_.eval()
        t_seq = torch.from_numpy(test_data["seq_features"]).float().to(self.device_)
        t_dt = torch.from_numpy(test_data["seq_time_deltas"]).float().to(self.device_)
        t_mask = torch.from_numpy(test_data["seq_mask"]).bool().to(self.device_)
        t_anc = torch.from_numpy(test_data["static_anchor"]).float().to(self.device_)
        t_om = torch.from_numpy(test_data["current_omics"]).float().to(self.device_)

        with torch.no_grad():
            preds = self.model_(t_seq, t_dt, t_mask, t_anc, t_om)
            return preds.cpu().numpy()


def fit_attn_inner_select_then_refit(
    seq_inner_train: dict[str, np.ndarray],
    y_inner_train: np.ndarray,
    seq_inner_val: dict[str, np.ndarray],
    y_inner_val: np.ndarray,
    seq_full_train: dict[str, np.ndarray],
    y_full_train: np.ndarray,
    *,
    random_state: int,
    use_inner_val: bool = True,
    **trainer_kwargs: Any,
) -> tuple[MicroTraceAttnTrainer, int]:
    """Select the stopping epoch on the inner split, then refit a new trainer on the full outer-train fold.

    The outer evaluation fold is deliberately not an argument: it can never enter a fit.
    Returns (refit trainer ready to score, selected epoch).
    """
    if not use_inner_val:
        raise ValueError("use_inner_val=False is not allowed: the stopping epoch must be chosen on an inner split")
    selector = MicroTraceAttnTrainer(random_state=random_state, **trainer_kwargs)
    selector.fit(seq_inner_train, y_inner_train, seq_inner_val, y_inner_val)
    best_epoch = selector.best_epoch_
    if best_epoch is None:
        raise RuntimeError("inner fit did not record best_epoch_")
    refit = MicroTraceAttnTrainer(random_state=random_state, **trainer_kwargs)
    refit.fit_fixed_epochs(seq_full_train, y_full_train, best_epoch)
    return refit, best_epoch
