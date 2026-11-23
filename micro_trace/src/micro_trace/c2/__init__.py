"""Phase P2 (C2: Reproducible Taxonomic, Functional, Guild & Cross-Omic Signatures)."""

from micro_trace.c2.lme_signatures import (
    attach_features,
    benjamini_hochberg,
    build_mundlak_design,
    build_c2_current_fc_cohort,
    build_c2_future_fc_cohort,
    fit_lme_single_feature,
    fit_reml_random_intercept,
    run_lme_family_scan,
    run_subtype_sensitivity,
)

__all__ = [
    "attach_features",
    "benjamini_hochberg",
    "build_mundlak_design",
    "fit_reml_random_intercept",
    "build_c2_current_fc_cohort",
    "build_c2_future_fc_cohort",
    "fit_lme_single_feature",
    "run_lme_family_scan",
    "run_subtype_sensitivity",
]
