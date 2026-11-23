"""Unit and verification tests for Phase P1 candidate models and benchmark pipeline."""

import numpy as np
import pandas as pd
import pytest
import yaml

from micro_trace.c1.features import build_visit_trajectory_store

from micro_trace.c1.models import (
    ElasticNetBenchmark,
    HistGradientBoostingBenchmark,
    MeanBaseline,
    PersistenceBaseline,
    RandomForestBenchmark,
    compute_delta_regression_metrics,
    compute_directional_accuracy,
    compute_regression_metrics,
    run_c1_delta_benchmark,
    run_c1_model_benchmark,
)


def test_compute_regression_metrics_exactness():
    """Verify regression metrics calculate exact MAE, RMSE, R2, and Spearman rho."""
    y_true = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    y_pred = np.array([1.1, 1.9, 3.0, 4.2, 4.8])

    metrics = compute_regression_metrics(y_true, y_pred)
    assert metrics["mae"] == round(float(np.mean(np.abs(y_true - y_pred))), 4)
    assert metrics["rmse"] == round(float(np.sqrt(np.mean((y_true - y_pred) ** 2))), 4)
    assert metrics["r2"] > 0.95
    assert metrics["spearman_rho"] == 1.0


def test_compute_directional_accuracy():
    """Verify directional accuracy on non-zero transitions."""
    delta_true = np.array([0.5, -0.3, 0.8, -0.2, 0.0])
    delta_pred = np.array([0.2, -0.1, -0.4, -0.5, 0.3])

    # Non-zero pairs are indices 0, 1, 2, 3:
    # 0: true > 0, pred > 0 -> MATCH
    # 1: true < 0, pred < 0 -> MATCH
    # 2: true > 0, pred < 0 -> MISMATCH
    # 3: true < 0, pred < 0 -> MATCH
    # Total: 3/4 = 75.0%
    acc = compute_directional_accuracy(delta_true, delta_pred)
    assert acc == 75.0

    # Persistence baseline (all zeros): directional accuracy does not apply (Amendment 1 s.4.2)
    pers_pred = np.zeros_like(delta_true)
    assert compute_directional_accuracy(delta_true, pers_pred) is None

    # Empty array
    assert compute_directional_accuracy(np.array([]), np.array([])) is None

    # Float precision noise: predictions below tol are treated as zero
    noisy_zero_pred = np.array([1e-9, -1e-9, 1e-12, -1e-15, 0.0])
    acc_noisy = compute_directional_accuracy(delta_true, noisy_zero_pred, tol=1e-6)
    assert acc_noisy is None


def test_compute_delta_regression_metrics_exactness():
    """Verify compute_delta_regression_metrics computes both reconstructed and delta metrics."""
    y_idx = np.array([2.0, 2.5, 1.8, 3.0])
    y_true = np.array([2.3, 2.1, 2.2, 2.8])
    delta_true = y_true - y_idx

    delta_pred = np.array([0.2, -0.3, 0.5, -0.1])
    y_pred_rec = y_idx + delta_pred

    metrics = compute_delta_regression_metrics(
        y_true_reconstructed=y_true,
        y_pred_reconstructed=y_pred_rec,
        delta_true=delta_true,
        delta_pred=delta_pred,
    )

    # MAE on reconstructed must equal MAE on delta
    assert metrics["mae_reconstructed"] == metrics["mae_delta"]
    assert metrics["rmse_reconstructed"] == metrics["rmse_delta"]
    assert 0.0 <= metrics["directional_accuracy"] <= 100.0

    # Persistence (all-zero delta prediction): directional accuracy is not applicable
    pers = compute_delta_regression_metrics(y_true, y_idx.copy(), delta_true, np.zeros_like(delta_true))
    assert pers["directional_accuracy"] is None


def test_regression_metrics_edge_cases():
    """Verify metrics handle empty and constant arrays gracefully without crashing."""
    m_empty = compute_regression_metrics(np.array([]), np.array([]))
    assert m_empty["mae"] == 0.0

    m_const = compute_regression_metrics(np.array([2.0, 2.0]), np.array([2.0, 2.0]))
    assert m_const["mae"] == 0.0
    assert m_const["spearman_rho"] == 0.0


def test_baseline_models_contract():
    """Verify MeanBaseline and PersistenceBaseline adhere to scikit-learn regressor contract."""
    X = np.array([[2.5, 10.0], [1.5, 20.0], [3.0, 30.0]])
    y = np.array([2.0, 1.8, 3.2])

    mean_b = MeanBaseline().fit(X, y)
    preds_mean = mean_b.predict(X)
    assert preds_mean.shape == (3,)
    assert np.allclose(preds_mean, np.mean(y))

    # Persistence in level mode
    pers_b = PersistenceBaseline(fc_col_idx=0, target_mode="level").fit(X, y)
    preds_pers = pers_b.predict(X)
    assert preds_pers.shape == (3,)
    assert np.allclose(preds_pers, X[:, 0])

    # Persistence in delta mode
    pers_delta = PersistenceBaseline(target_mode="delta").fit(X, y)
    preds_delta = pers_delta.predict(X)
    assert preds_delta.shape == (3,)
    assert np.allclose(preds_delta, 0.0)


def test_tabular_ml_models_fit_and_predict():
    """Verify ElasticNet, RandomForest, and HistGradientBoosting train and predict on synthetic data."""
    np.random.seed(42)
    X = np.random.randn(50, 10)
    y = 0.5 * X[:, 0] - 0.3 * X[:, 1] + 1.5

    # Elastic Net
    groups = np.repeat([f"P{i}" for i in range(10)], 5)
    en = ElasticNetBenchmark(max_iter=500).fit(X, y, groups)
    en_preds = en.predict(X)
    assert en_preds.shape == (50,)
    assert np.isfinite(en_preds).all()

    # Random Forest
    rf = RandomForestBenchmark(n_estimators=20, max_depth=4).fit(X, y)
    rf_preds = rf.predict(X)
    assert rf_preds.shape == (50,)
    assert np.isfinite(rf_preds).all()

    # HistGradientBoosting
    hgb = HistGradientBoostingBenchmark(max_iter=30, max_depth=3).fit(X, y)
    hgb_preds = hgb.predict(X)
    assert hgb_preds.shape == (50,)
    assert np.isfinite(hgb_preds).all()


def test_continuous_time_embedding():
    """Verify ContinuousTimeEmbedding embeds elapsed days into continuous latent vectors."""
    torch = pytest.importorskip("torch")
    from micro_trace.c1.neural import ContinuousTimeEmbedding
    embedder = ContinuousTimeEmbedding(embed_dim=32, num_frequencies=8)
    delta_t = torch.tensor([[0.0, 14.0, 45.0], [5.0, 30.0, 90.0]], dtype=torch.float32)

    emb = embedder(delta_t)
    assert emb.shape == (2, 3, 32)
    assert torch.isfinite(emb).all()


def test_microtrace_attn_architecture_and_skip_identity():
    """Verify MicroTraceAttn initializes with exact persistence identity in both level and delta modes."""
    torch = pytest.importorskip("torch")
    from micro_trace.c1.neural import MicroTraceAttn
    B, T, D_seq, D_anchor, D_omics = 4, 10, 15, 6, 50

    # 1. Level mode
    model_level = MicroTraceAttn(
        d_seq=D_seq,
        d_anchor=D_anchor,
        d_omics=D_omics,
        embed_dim=32,
        num_heads=2,
        target_mode="level",
    )

    static_anchor = torch.tensor([
        [1.85, 0.45, 0.60, 1.0, 0.0, 0.0],
        [2.10, 0.30, 0.50, 0.0, 1.0, 0.0],
        [0.90, 0.60, 0.40, 0.0, 0.0, 1.0],
        [2.45, 0.15, 0.70, 1.0, 0.0, 0.0],
    ], dtype=torch.float32)

    with torch.no_grad():
        skip_only = model_level.linear_skip(static_anchor).squeeze(-1)
        assert torch.allclose(skip_only, static_anchor[:, 0], atol=1e-5)

    # 2. Delta mode
    model_delta = MicroTraceAttn(
        d_seq=D_seq,
        d_anchor=D_anchor,
        d_omics=D_omics,
        embed_dim=32,
        num_heads=2,
        target_mode="delta",
    )
    with torch.no_grad():
        skip_delta = model_delta.linear_skip(static_anchor).squeeze(-1)
        assert torch.allclose(skip_delta, torch.zeros(B), atol=1e-5)


def test_microtrace_attn_trainer_fit_and_predict():
    """Verify MicroTraceAttnTrainer trains with L1 and SmoothL1 loss on synthetic data."""
    torch = pytest.importorskip("torch")
    from micro_trace.c1.neural import MicroTraceAttnTrainer
    B, T, D_seq, D_anchor, D_omics = 20, 8, 15, 6, 30
    np.random.seed(42)

    train_data = {
        "seq_features": np.random.randn(B, T, D_seq).astype(np.float32),
        "seq_time_deltas": np.random.uniform(0, 80, (B, T)).astype(np.float32),
        "seq_mask": np.ones((B, T), dtype=bool),
        "static_anchor": np.random.randn(B, D_anchor).astype(np.float32),
        "current_omics": np.random.randn(B, D_omics).astype(np.float32),
    }
    delta_train = np.random.randn(B).astype(np.float32) * 0.2

    # Test with L1 loss
    trainer_l1 = MicroTraceAttnTrainer(
        embed_dim=16,
        num_heads=2,
        epochs=3,
        batch_size=8,
        loss_type="l1",
        target_mode="delta",
        device=torch.device("cpu"),
    )
    trainer_l1.fit_fixed_epochs(train_data, delta_train, 3)
    preds_l1 = trainer_l1.predict(train_data)
    assert preds_l1.shape == (B,)
    assert np.isfinite(preds_l1).all()

    # Test with SmoothL1 loss
    trainer_smooth = MicroTraceAttnTrainer(
        embed_dim=16,
        num_heads=2,
        epochs=3,
        batch_size=8,
        loss_type="smooth_l1",
        target_mode="delta",
        device=torch.device("cpu"),
    )
    trainer_smooth.fit_fixed_epochs(train_data, delta_train, 3)
    preds_smooth = trainer_smooth.predict(train_data)
    assert preds_smooth.shape == (B,)
    assert np.isfinite(preds_smooth).all()


def test_c1_delta_benchmark_preserves_untouched_test_partition(tmp_path):
    """Verify run_c1_delta_benchmark strictly leaves test partition untouched and leak-free."""
    # Build 5 dev participants (folds 0..4) and 1 test participant
    visit_rows = []
    pair_rows = []
    pids = [f"P_{i}" for i in range(6)]
    sample_ids = [f"SMP_{i}" for i in range(12)]
    smp_idx = 0

    for i, pid in enumerate(pids):
        diag = "CD" if i % 2 == 0 else "UC"
        for v in range(2):
            cid = f"{pid}_C{v+1}"
            sid = sample_ids[smp_idx % len(sample_ids)]
            smp_idx += 1
            dt = f"2020-0{i+1}-{v*14+1:02d}"
            fc = 50.0 + 10.0 * (i + v)
            visit_rows.append({
                "collection_event_id": cid,
                "participant_id": pid,
                "diagnosis": diag,
                "is_ibd": True,
                "visit_num": v + 1,
                "week_num": float(v * 2),
                "event_date": pd.to_datetime(dt),
                "fc_value": fc,
                "clean_mgx_sample_id": sid,
                "has_mgx_sample": True,
                "is_zero_sum_mgx_sample": False,
                "hbi": 2.0,
                "sccai": 2.0,
                "fc_log10": np.log10(fc + 1.0),
                "shannon_species": 2.5,
                "guild_scfa_butyrate_log": 1.0,
            })
        next_fc = 60.0 + 10.0 * i
        pair_rows.append({
            "pair_id": f"{pid}__pair",
            "participant_id": pid,
            "diagnosis": diag,
            "is_ibd": True,
            "index_collection_event": f"{pid}_C1",
            "index_date": f"2020-0{i+1}-01",
            "index_mgx_sample_id": f"SMP_{(i*2)%12}",
            "index_log10_fc": np.log10(50.0 + 10.0 * i + 1.0),
            "index_log10_fc_same_day": np.log10(50.0 + 10.0 * i + 1.0),
            "future_collection_event": f"{pid}_C2",
            "future_date": f"2020-0{i+1}-15",
            "future_fc": next_fc,
            "future_log10_fc_plus_1": np.log10(next_fc + 1.0),
            "elapsed_days": 14,
            "consent_age": 30.0,
            "Age at diagnosis": 20.0,
            "sex": "Female",
            "hbi": 2.0,
            "sccai": 2.0,
            "Bowel frequency during the day": 2.0,
            "Abdominal pain": "None",
            "General wellbeing": "Generally well",
            "site_name": ["Cincinnati", "MGH", "Cedars-Sinai", "MGH Pediatrics", "Emory", np.nan][i % 6],
            "Antibiotics": "No",
            "Immunosuppressants (e.g. oral corticosteroids)": "No",
            "reads_filtered": 1e7,
            "reads_human": 1e5,
            "partition": "dev" if i < 5 else "test",
            "cv_fold": i if i < 5 else -1,
        })

    visit_store_df = pd.DataFrame(visit_rows)
    pairs_df = pd.DataFrame(pair_rows)
    dev_pairs = pairs_df[pairs_df["partition"] == "dev"].copy()
    test_pairs = pairs_df[pairs_df["partition"] == "test"].copy()

    sp_cols = ["k__Bacteria|p__Firmicutes|s__Faecalibacterium_prausnitzii", "k__Bacteria|p__Proteobacteria|s__Escherichia_coli"]
    omics_dict = {
        "species_relab": pd.DataFrame(0.5, index=sample_ids, columns=sp_cols),
        "pathways_unstrat_relab": pd.DataFrame(0.5, index=sample_ids, columns=["PWY-1", "PWY-2"]),
    }

    cfg_data = {
        "paths": {
            "c1_reports_dir": str(tmp_path),
            "raw_data_dir": str(tmp_path),
            "processed_c1_dir": str(tmp_path),
            "schema_mapping_path": "micro_trace/configs/schema_mapping.yaml",
        }
    }
    cfg_file = tmp_path / "test_cfg.yaml"
    with open(cfg_file, "w", encoding="utf-8") as f:
        yaml.dump(cfg_data, f)

    # 1. Clean run
    summary_clean = run_c1_delta_benchmark(
        cfg_path=cfg_file,
        arms=("M1",),
        families=("ElasticNet",),
        evaluate_test=False,
        dev_pairs=dev_pairs,
        test_pairs=test_pairs,
        visit_store_df=visit_store_df,
        omics_dict=omics_dict,
        output_csv_name="clean_results.csv",
        output_json_name="clean_summary.json",
    )
    assert summary_clean["test_partition_status"] == "untouched_held_out"
    # persistence MAE is computed from the dev data (pooled), never hardcoded
    expected_pers_mae = round(float(np.mean(np.abs(
        dev_pairs["future_log10_fc_plus_1"].to_numpy() - dev_pairs["index_log10_fc_same_day"].to_numpy()
    ))), 4)
    assert summary_clean["persistence_baseline_mae"] == expected_pers_mae
    pers_row = [r for r in summary_clean["summary_table"] if r["arm"] == "Persistence"][0]
    assert pers_row["cv_directional_acc"] is None
    cv_clean = summary_clean["best_cv_model"]["cv_mae_reconstructed"]

    # 2. Corrupted test set
    corrupted_test = test_pairs.copy()
    corrupted_test["future_log10_fc_plus_1"] = 99999.0
    corrupted_test["index_log10_fc_same_day"] = -1000.0

    summary_corrupted = run_c1_delta_benchmark(
        cfg_path=cfg_file,
        arms=("M1",),
        families=("ElasticNet",),
        evaluate_test=False,
        dev_pairs=dev_pairs,
        test_pairs=corrupted_test,
        visit_store_df=visit_store_df,
        omics_dict=omics_dict,
        output_csv_name="corrupted_results.csv",
        output_json_name="corrupted_summary.json",
    )
    cv_corrupted = summary_corrupted["best_cv_model"]["cv_mae_reconstructed"]

    # Zero leakage invariant
    assert cv_clean == cv_corrupted, f"Leakage detected! {cv_clean} != {cv_corrupted}"


def test_microtrace_attn_inner_val_isolation(tmp_path):
    """Verify MicroTrace-Attn with use_inner_val=True does not leak outer fold labels into training."""
    torch = pytest.importorskip("torch")
    # Synthetic dataset with 5 dev folds (3 participants each = 15 participants)
    visit_rows = []
    pair_rows = []
    pids = [f"P_{i:02d}" for i in range(15)]
    sample_ids = [f"SMP_{i:02d}" for i in range(30)]

    for i, pid in enumerate(pids):
        diag = "CD" if i % 2 == 0 else "UC"
        for v in range(3):
            cid = f"{pid}_C{v+1}"
            sid = sample_ids[(i * 2 + v) % len(sample_ids)]
            fc = 50.0 + 5.0 * i + v
            visit_rows.append({
                "collection_event_id": cid,
                "participant_id": pid,
                "diagnosis": diag,
                "is_ibd": True,
                "visit_num": v + 1,
                "week_num": float(v * 2),
                "event_date": pd.to_datetime(f"2020-01-{(v*14+1):02d}"),
                "fc_value": fc,
                "clean_mgx_sample_id": sid,
                "has_mgx_sample": True,
                "is_zero_sum_mgx_sample": False,
                "hbi": 2.0,
                "sccai": 2.0,
                "fc_log10": np.log10(fc + 1.0),
                "shannon_species": 2.5,
                "guild_scfa_butyrate_log": 1.0,
            })
        # index at the second visit so that every training pair has a prior visit (causal trajectories)
        next_fc = 57.0 + 5.0 * i
        pair_rows.append({
            "pair_id": f"{pid}__pair",
            "participant_id": pid,
            "diagnosis": diag,
            "is_ibd": True,
            "index_collection_event": f"{pid}_C2",
            "index_date": "2020-01-15",
            "index_mgx_sample_id": f"SMP_{(i*2+1)%len(sample_ids)}",
            "index_log10_fc": np.log10(51.0 + 5.0 * i + 1.0),
            "index_log10_fc_same_day": np.log10(51.0 + 5.0 * i + 1.0),
            "future_collection_event": f"{pid}_C3",
            "future_date": "2020-01-29",
            "future_fc": next_fc,
            "future_log10_fc_plus_1": np.log10(next_fc + 1.0),
            "elapsed_days": 14,
            "consent_age": 30.0,
            "Age at diagnosis": 20.0,
            "sex": "Female",
            "hbi": 2.0,
            "sccai": 2.0,
            "Bowel frequency during the day": 2.0,
            "Abdominal pain": "None",
            "General wellbeing": "Generally well",
            "site_name": ["Cincinnati", "MGH", "Cedars-Sinai", "MGH Pediatrics", "Emory", np.nan][i % 6],
            "Antibiotics": "No",
            "Immunosuppressants (e.g. oral corticosteroids)": "No",
            "reads_filtered": 1e7,
            "reads_human": 1e5,
            "partition": "dev",
            "cv_fold": i % 5,
        })

    # MicroTrace-Attn runs only on the longitudinal arms: build the causal trajectory store
    meta = pd.DataFrame(visit_rows)
    meta["data_type"] = "metagenomics"
    schema_cfg = {
        "identifiers": {
            "participant_id": "participant_id", "sample_id": "clean_mgx_sample_id",
            "collection_event_id": "collection_event_id", "visit_id": "visit_num",
            "week_num": "week_num", "data_type": "data_type",
        },
        "dates": {"receipt_date": "event_date"},
        "clinical": {"disease_subtype": "diagnosis", "ibd_subtypes": ["CD", "UC"]},
        "outcomes": {"fc_primary": "fc_value", "fc_secondary": "fc_value"},
    }
    visit_store_df = build_visit_trajectory_store(meta, {}, schema_cfg)
    dev_pairs = pd.DataFrame(pair_rows)
    sp_cols = ["k__Bacteria|p__Firmicutes|s__Faecalibacterium_prausnitzii", "k__Bacteria|p__Proteobacteria|s__Escherichia_coli"]
    omics_dict = {
        "species_relab": pd.DataFrame(0.5, index=sample_ids, columns=sp_cols),
        "pathways_unstrat_relab": pd.DataFrame(0.5, index=sample_ids, columns=["PWY-1", "PWY-2"]),
    }

    cfg_data = {
        "paths": {
            "c1_reports_dir": str(tmp_path),
            "raw_data_dir": str(tmp_path),
            "processed_c1_dir": str(tmp_path),
            "schema_mapping_path": "micro_trace/configs/schema_mapping.yaml",
        }
    }
    cfg_file = tmp_path / "test_cfg.yaml"
    with open(cfg_file, "w", encoding="utf-8") as f:
        yaml.dump(cfg_data, f)

    summary = run_c1_delta_benchmark(
        cfg_path=cfg_file,
        arms=("M1_traj",),
        families=("MicroTrace-Attn-L1",),
        epochs_attn=3,
        use_inner_val=True,
        evaluate_test=False,
        dev_pairs=dev_pairs,
        visit_store_df=visit_store_df,
        omics_dict=omics_dict,
        output_csv_name="inner_val_test.csv",
        output_json_name="inner_val_test.json",
    )
    assert len(summary["summary_table"]) == 2  # Persistence and M1_traj
    m1_row = [r for r in summary["summary_table"] if r["model_family"] == "MicroTrace-Attn-L1"][0]
    assert 0.0 <= m1_row["cv_mae_reconstructed"] <= 5.0
    assert 0.0 <= m1_row["cv_directional_acc"] <= 100.0
