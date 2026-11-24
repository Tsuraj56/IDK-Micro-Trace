from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from micro_trace.reporting import dev_descriptives as dd


def _inputs():
    base = {c: 1.0 for c in dd.MISSING} | {"site_name": "A"}
    rows = [base | {"diagnosis": "CD", "index_mgx_sample_id": "s1", "antibiotics": 1.0, "sccai": np.nan},
            base | {"diagnosis": "UC", "index_mgx_sample_id": "s2", "antibiotics": 0.0, "hbi": np.nan},
            base | {"diagnosis": "UC", "index_mgx_sample_id": "s3", "antibiotics": 0.0, "hbi": np.nan}]
    species = pd.DataFrame([[0.5, 0.5], [1.0, 0.0], [0.0, 0.0]], index=["s1", "s2", "s3"], columns=["k|s__X", "k|s__Y"])
    return pd.DataFrame(rows), species


def test_counts_missingness_and_failed_profiles():
    out = dd.compute(*_inputs())
    assert out["treatments"]["CD"]["antibiotics"] == 1 and out["treatments"]["UC"]["antibiotics"] == 0
    assert out["missing"]["all"]["hbi"] == 2 and out["missing"]["CD"]["sccai"] == 1
    m = out["microbiome"]
    assert (m["index_visits"], m["with_valid_species_profile"]) == (3, 2)  # s3 is empty and excluded, not zero-filled
    assert m["shannon_q25_q50_q75"][1] == pytest.approx(np.log(2) / 2)
    assert m["top_species"][0] == {"species": "X", "mean_relative_abundance": 0.75, "prevalence": 1.0}


def test_missing_sample_raises():
    pairs, species = _inputs()
    with pytest.raises(KeyError):
        dd.compute(pairs, species.drop(index="s2"))
