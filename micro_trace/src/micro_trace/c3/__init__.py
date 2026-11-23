"""Phase P3 (C3: Uncertainty-Aware Prediction, Participant-Grouped OOF Cross-Conformal & Selective Abstention)."""

from micro_trace.c3.conformal import (
    compute_interval_metrics,
    compute_subgroup_calibration_audit,
    conformal_quantile,
    evaluate_uncertainty_systems_cv,
    participant_cluster_conformal_quantile,
    participant_weighted_left_quantile,
)

__all__ = [
    "conformal_quantile",
    "participant_cluster_conformal_quantile",
    "participant_weighted_left_quantile",
    "compute_interval_metrics",
    "compute_subgroup_calibration_audit",
    "evaluate_uncertainty_systems_cv",
]
