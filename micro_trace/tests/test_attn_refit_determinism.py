"""T-2.6: MicroTrace-Attn inner epoch selection, refit at that epoch, deterministic CPU execution
(Amendment 1 s.4.5; plan s.5.6 items 6 and 12)."""
from __future__ import annotations

import inspect
import math

import numpy as np
import pytest

torch = pytest.importorskip("torch")

from micro_trace.c1 import neural  # noqa: E402
from micro_trace.c1.neural import (  # noqa: E402
    MicroTraceAttnTrainer,
    fit_attn_inner_select_then_refit,
    set_deterministic,
)

T, D_SEQ, D_ANCHOR, D_OMICS = 4, 5, 5, 6
SMALL = dict(embed_dim=16, num_heads=2, batch_size=8)


def make_split(n: int, seed: int) -> tuple[dict[str, np.ndarray], np.ndarray]:
    rng = np.random.default_rng(seed)
    data = {
        "seq_features": rng.standard_normal((n, T, D_SEQ)).astype(np.float32),
        "seq_time_deltas": rng.uniform(0, 60, (n, T)).astype(np.float32),
        "seq_mask": np.ones((n, T), dtype=bool),
        "static_anchor": rng.standard_normal((n, D_ANCHOR)).astype(np.float32),
        "current_omics": rng.standard_normal((n, D_OMICS)).astype(np.float32),
    }
    y = (0.3 * data["static_anchor"][:, 0] + 0.1 * rng.standard_normal(n)).astype(np.float32)
    return data, y


@pytest.fixture(scope="module")
def splits():
    return {"train": make_split(24, 1), "val": make_split(10, 2), "full": make_split(30, 3), "eval": make_split(12, 4)}


def cosine_lr(epoch_1based: int, lr: float = 1e-3, eta_min: float = 1e-5, t_max: int = 35) -> float:
    return eta_min + (lr - eta_min) * (1 + math.cos(math.pi * (epoch_1based - 1) / t_max)) / 2


# ------------------------------------------------------------------ Amendment s.4.5 defaults
def test_defaults_equal_amendment_4_5():
    t = MicroTraceAttnTrainer()
    assert (t.embed_dim, t.num_heads, t.dropout) == (48, 4, 0.15)
    assert (t.lr, t.weight_decay, t.epochs, t.batch_size) == (1e-3, 1e-3, 35, 32)
    assert t.loss_type == "l1" and t.target_mode == "delta" and t.random_state == 42
    sig = inspect.signature(MicroTraceAttnTrainer.__init__).parameters
    assert sig["device"].default is None and sig["epochs"].default == 35 and sig["loss_type"].default == "l1"


def test_default_device_is_cpu_even_when_cuda_is_available(monkeypatch):
    monkeypatch.setattr(torch.cuda, "is_available", lambda: True)
    t = MicroTraceAttnTrainer()
    assert t.device_ == torch.device("cpu")


def test_explicit_device_is_recorded():
    assert MicroTraceAttnTrainer(device=torch.device("cpu")).device_ == torch.device("cpu")


# ------------------------------------------------------------------ best_epoch_ on the inner split
def test_best_epoch_is_argmin_of_history_val_mae(splits):
    (Xt, yt), (Xv, yv) = splits["train"], splits["val"]
    tr = MicroTraceAttnTrainer(epochs=6, random_state=42, **SMALL).fit(Xt, yt, Xv, yv)
    maes = [h["val_mae"] for h in tr.history_]
    assert len(tr.history_) == 6
    assert isinstance(tr.best_epoch_, int)
    assert tr.best_epoch_ == int(np.argmin(maes)) + 1  # 1-based, ties -> earliest
    assert tr.history_[tr.best_epoch_ - 1]["val_mae"] == min(maes)


def test_best_epoch_tie_goes_to_earliest(monkeypatch, splits):
    (Xt, yt), (Xv, yv) = splits["train"], splits["val"]
    monkeypatch.setattr(MicroTraceAttnTrainer, "predict", lambda self, d: np.zeros(len(yv), dtype=np.float32))
    tr = MicroTraceAttnTrainer(epochs=4, **SMALL).fit(Xt, yt, Xv, yv)
    assert tr.best_epoch_ == 1


def test_fit_keeps_last_epoch_model_no_state_restore(splits):
    """`fit` does not restore a best state: it equals a plain fixed-epoch run of the same length."""
    (Xt, yt), (Xv, yv), (Xe, _) = splits["train"], splits["val"], splits["eval"]
    a = MicroTraceAttnTrainer(epochs=5, random_state=7, **SMALL).fit(Xt, yt, Xv, yv)
    b = MicroTraceAttnTrainer(epochs=5, random_state=7, **SMALL).fit_fixed_epochs(Xt, yt, 5)
    assert np.array_equal(a.predict(Xe), b.predict(Xe))


def test_fit_requires_validation_data():
    params = inspect.signature(MicroTraceAttnTrainer.fit).parameters
    assert params["val_data"].default is inspect.Parameter.empty
    assert params["y_val"].default is inspect.Parameter.empty


def test_cosine_schedule_uses_fixed_t_max_35_not_epochs(splits):
    (Xt, yt), (Xv, yv) = splits["train"], splits["val"]
    tr = MicroTraceAttnTrainer(epochs=3, **SMALL).fit(Xt, yt, Xv, yv)
    for h in tr.history_:
        assert math.isclose(h["lr"], cosine_lr(h["epoch"]), rel_tol=1e-9)
    refit = MicroTraceAttnTrainer(epochs=35, **SMALL).fit_fixed_epochs(Xt, yt, 3)
    assert [h["lr"] for h in refit.history_] == [h["lr"] for h in tr.history_]


# ------------------------------------------------------------------ fit_fixed_epochs
def test_fit_fixed_epochs_has_no_validation_argument():
    params = inspect.signature(MicroTraceAttnTrainer.fit_fixed_epochs).parameters
    assert not [p for p in params if "val" in p]
    assert list(params)[:4] == ["self", "train_data", "y_train", "n_epochs"]


def test_fit_fixed_epochs_trains_exactly_n_epochs(splits):
    (Xt, yt) = splits["train"]
    tr = MicroTraceAttnTrainer(**SMALL).fit_fixed_epochs(Xt, yt, 4)
    assert [h["epoch"] for h in tr.history_] == [1, 2, 3, 4]
    assert all("val_mae" not in h for h in tr.history_)
    assert tr.best_epoch_ is None


@pytest.mark.parametrize("n_epochs", [0, -1, 36])
def test_fit_fixed_epochs_rejects_out_of_range(splits, n_epochs):
    with pytest.raises(ValueError, match="n_epochs"):
        MicroTraceAttnTrainer(**SMALL).fit_fixed_epochs(splits["train"][0], splits["train"][1], n_epochs)


# ------------------------------------------------------------------ inner-select-then-refit
def test_refit_is_new_trainer_trained_exactly_best_epoch_on_full_fold(splits, monkeypatch):
    (Xi, yi), (Xv, yv), (Xf, yf) = splits["train"], splits["val"], splits["full"]
    seen: list[MicroTraceAttnTrainer] = []
    real_fit = MicroTraceAttnTrainer.fit

    def spy(self, *a, **k):
        seen.append(self)
        return real_fit(self, *a, **k)

    monkeypatch.setattr(MicroTraceAttnTrainer, "fit", spy)
    trainer, best = fit_attn_inner_select_then_refit(Xi, yi, Xv, yv, Xf, yf, random_state=11, epochs=6, **SMALL)
    assert len(seen) == 1 and trainer is not seen[0]
    assert best == seen[0].best_epoch_ and 1 <= best <= 6
    assert len(trainer.history_) == best
    assert trainer.n_train_ == len(yf) and seen[0].n_train_ == len(yi)
    assert trainer.best_epoch_ is None
    assert trainer.model_.d_omics == D_OMICS


def test_refit_handles_a_different_omics_dimension_than_the_inner_fit(splits):
    """100% of the fold retains more prevalence-filtered features than the 80% inner fit."""
    (Xi, yi), (Xv, yv), (Xf, yf) = splits["train"], splits["val"], splits["full"]
    Xf = dict(Xf, current_omics=np.concatenate([Xf["current_omics"], Xf["current_omics"][:, :2]], axis=1))
    trainer, _ = fit_attn_inner_select_then_refit(Xi, yi, Xv, yv, Xf, yf, random_state=11, epochs=3, **SMALL)
    assert trainer.model_.d_omics == D_OMICS + 2


def test_use_inner_val_false_raises(splits):
    (Xi, yi), (Xv, yv), (Xf, yf) = splits["train"], splits["val"], splits["full"]
    with pytest.raises(ValueError, match="use_inner_val"):
        fit_attn_inner_select_then_refit(Xi, yi, Xv, yv, Xf, yf, random_state=1, use_inner_val=False, epochs=2, **SMALL)


def test_no_outer_evaluation_argument_exists():
    params = list(inspect.signature(fit_attn_inner_select_then_refit).parameters)
    assert params[:6] == ["seq_inner_train", "y_inner_train", "seq_inner_val", "y_inner_val", "seq_full_train", "y_full_train"]
    assert not [p for p in params if "outer" in p or "eval" in p or "test" in p]


def test_evaluation_fold_never_reaches_a_fit(splits, monkeypatch):
    (Xi, yi), (Xv, yv), (Xf, yf), (Xe, _) = splits["train"], splits["val"], splits["full"], splits["eval"]
    fit_inputs: list[np.ndarray] = []
    real_fixed = MicroTraceAttnTrainer.fit_fixed_epochs
    real_fit = MicroTraceAttnTrainer.fit

    def spy_fit(self, train, y, val, yv_, *a, **k):
        fit_inputs.extend([train["seq_features"], val["seq_features"]])
        return real_fit(self, train, y, val, yv_, *a, **k)

    def spy_fixed(self, train, y, n, *a, **k):
        fit_inputs.append(train["seq_features"])
        return real_fixed(self, train, y, n, *a, **k)

    monkeypatch.setattr(MicroTraceAttnTrainer, "fit", spy_fit)
    monkeypatch.setattr(MicroTraceAttnTrainer, "fit_fixed_epochs", spy_fixed)
    fit_attn_inner_select_then_refit(Xi, yi, Xv, yv, Xf, yf, random_state=1, epochs=2, **SMALL)
    assert len(fit_inputs) == 3
    for arr in fit_inputs:
        assert not (arr.shape == Xe["seq_features"].shape and np.array_equal(arr, Xe["seq_features"]))


# ------------------------------------------------------------------ determinism
def _run(splits, seed: int) -> np.ndarray:
    (Xi, yi), (Xv, yv), (Xf, yf), (Xe, _) = splits["train"], splits["val"], splits["full"], splits["eval"]
    trainer, _ = fit_attn_inner_select_then_refit(Xi, yi, Xv, yv, Xf, yf, random_state=seed, epochs=5, **SMALL)
    return trainer.predict(Xe)


def test_two_complete_runs_are_bit_identical(splits):
    first = _run(splits, 42)
    np.random.rand(17)  # perturb every global RNG between the runs
    torch.rand(5)
    second = _run(splits, 42)
    assert np.array_equal(first, second)
    assert not np.array_equal(first, _run(splits, 43))


def test_set_deterministic_seeds_and_enables_deterministic_algorithms():
    set_deterministic(5)
    assert torch.are_deterministic_algorithms_enabled()
    a = (np.random.rand(), torch.rand(1).item())
    set_deterministic(5)
    assert a == (np.random.rand(), torch.rand(1).item())


def test_loader_is_seeded_and_neural_module_has_no_best_state_restore():
    src = inspect.getsource(neural)
    assert "best_state" not in src
    assert "generator=" in src and "T_max=35" in src
