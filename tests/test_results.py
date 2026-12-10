"""Consistency checks on the shipped result files."""
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import make_tables  # noqa: E402


def test_study1_main_accuracy_table():
    t = make_tables.study1_main()
    assert set(t.columns) == {1, 5, 10}
    assert t.loc["ProtoNet-Head (ours)", 5] > t.loc["SimpleShot-CL2N", 5]


def test_clinical_cox_identical_across_settings():
    vals = {}
    for enc, cap, sub in make_tables.SETTINGS:
        for c in ["STAD", "CRC"]:
            s = pd.read_csv(REPO / "results" / "study2" / sub / f"v2_{c}_{enc}_{cap}_summary.csv").set_index("method")
            vals.setdefault(c, set()).add(round(float(s.loc["Clinical-Cox", "pooled_c"]), 6))
    assert all(len(v) == 1 for v in vals.values())


def test_zero_residual_matches_clinical_ranking():
    for c in ["STAD", "CRC"]:
        s = pd.read_csv(REPO / "results" / "study2" / "main" / f"v2_{c}_uni_cap500_summary.csv").set_index("method")
        assert abs(s.loc["Cox+zero-residual", "pooled_c"] - s.loc["Clinical-Cox", "pooled_c"]) < 1e-3


def test_contrast_table_complete():
    t = make_tables.study2_contrasts()
    assert len(t) == 5 * 2 * 2


def test_clinical_sets_table_complete():
    t = make_tables.study2_clinical_sets()
    assert t.shape == (19, 6)
    assert not t.isna().any().any()


def test_cross_set_contrasts_match_summaries():
    d = pd.read_csv(REPO / "results" / "study2" / "clinical_sets" / "cross_set_contrasts.csv")
    t = make_tables.study2_clinical_sets()
    for r in d.itertuples():
        if r.contrast.startswith("Cox ") and " - Cox " in r.contrast:
            a, b = r.contrast.replace("Cox ", "").split(" - ")
            assert abs(t.loc["Clinical-Cox", (r.cohort, a)] - r.C_a) < 1e-3
            assert abs(t.loc["Clinical-Cox", (r.cohort, b)] - r.C_b) < 1e-3


def test_clinical_variable_counts_sum_to_cohort():
    for c, n in [("STAD", 278), ("CRC", 358)]:
        v = pd.read_csv(REPO / "results" / "study2" / "clinical_sets" / f"v2_{c}_uni_cap500_clinext_clinical_variables.csv")
        for var, g in v[~v.variable.isin(["age", "sex"])].groupby("variable"):
            assert g.n.astype(int).sum() == n, (c, var)
