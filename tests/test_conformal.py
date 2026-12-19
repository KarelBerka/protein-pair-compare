"""Offline unit tests for Conformal Protein Retrieval (CPR) statistical calibration."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from protein_pair_compare.conformal import (
    compute_conformal_layer,
    conformal_fdr_threshold,
    conformal_fnr_threshold,
    conformal_p_value,
    get_builtin_calibration,
    isotonic_regression_pava,
    load_calibration_csv,
    venn_abers_predict,
)


def test_isotonic_regression_pava_monotonic_and_ties():
    x = np.array([1.0, 2.0, 2.0, 3.0, 4.0, 5.0])
    y = np.array([0.0, 1.0, 0.0, 0.0, 1.0, 1.0])
    ux, y_fit = isotonic_regression_pava(x, y)
    assert ux.tolist() == [1.0, 2.0, 3.0, 4.0, 5.0]
    assert np.all(np.diff(y_fit) >= -1e-12)
    assert np.isclose(y_fit[0], 0.0)
    assert np.isclose(y_fit[-1], 1.0)


def test_venn_abers_and_conformal_p_value_bounds():
    cal_x, cal_y, src = get_builtin_calibration("tm_max")
    assert cal_x.size == 400 and "Xu & Zhang" in src

    va_hi = venn_abers_predict(cal_x, cal_y, 0.90)
    va_lo = venn_abers_predict(cal_x, cal_y, 0.18)
    assert 0.0 <= va_hi["p0"] <= va_hi["p_calibrated"] <= va_hi["p1"] <= 1.0
    assert 0.0 <= va_lo["p0"] <= va_lo["p_calibrated"] <= va_lo["p1"] <= 1.0
    assert va_hi["p_calibrated"] > 0.95
    assert va_lo["p_calibrated"] < 0.05

    neg = cal_x[cal_y == 0]
    p_hi = conformal_p_value(neg, 0.90)
    p_lo = conformal_p_value(neg, 0.15)
    assert 0.0 < p_hi < 0.05
    assert p_lo > 0.50


def test_fnr_and_fdr_thresholds_and_custom_csv(tmp_path: Path):
    cal_x, cal_y, _ = get_builtin_calibration("tm_max")
    lam_fnr = conformal_fnr_threshold(cal_x, cal_y, alpha=0.10)
    lam_fdr, emp_fdr = conformal_fdr_threshold(cal_x, cal_y, alpha=0.10, delta=0.10)
    assert 0.35 < lam_fnr < 0.70
    assert 0.45 < lam_fdr < 0.85
    assert emp_fdr <= 0.10

    # Custom CSV loading
    csv_path = tmp_path / "custom_cal.csv"
    lines = ["score,label"] + [f"{0.10 + 0.01 * i:.2f},{1 if i >= 40 else 0}" for i in range(80)]
    csv_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    xs, ys, label = load_calibration_csv(csv_path)
    assert xs.size == 80 and int(np.sum(ys == 1)) == 40
    assert "custom_cal.csv" in label

    res = compute_conformal_layer(
        {"global_identity_minlen_pct": 85.0},
        {"tm_max": 0.85},
        None,
        metric="tm_max",
        alpha=0.10,
        calibration_path=csv_path,
    )
    assert res["is_empirical"] is True
    assert res["passes_fdr"] is True
    assert res["passes_fnr"] is True
    assert res["p_calibrated"] > 0.90


def test_ltt_fdr_stops_at_first_failed_top_threshold():
    # Top score is a false positive (label=0), so at the first testable threshold (n_disc=22 for
    # alpha=0.10, delta=0.10), p-value = P(Binom(22, 0.10) <= 1) > 0.10.
    # Strict LTT fixed-sequence testing MUST stop immediately and return inf.
    scores = np.array([float(i) for i in range(60)] + [100.0])
    labels = np.array([1] * 60 + [0], dtype=np.int8)
    lam_fdr, top_fdr = conformal_fdr_threshold(scores, labels, alpha=0.10, delta=0.10)
    assert math.isinf(lam_fdr) and lam_fdr > 0
    assert math.isclose(top_fdr, 1.0 / 22.0, rel_tol=1e-6)


def test_conformal_fallback_when_plm_missing_and_validation():
    res = compute_conformal_layer(
        {"global_identity_minlen_pct": 25.0},
        {"tm_max": 0.82},
        plm_res=None,
        metric="plm_mean_eba",
        alpha=0.10,
    )
    # Gracefully falls back to tm_max when plm_res is None
    assert res["metric"] == "tm_max"
    assert res["is_empirical"] is False
    assert "illustrative prior" in res["decision"]
    assert res["p_calibrated"] > 0.90

    # Custom array marks calibration as empirical
    res_emp = compute_conformal_layer(
        {"global_identity_minlen_pct": 80.0},
        {"tm_max": 0.85},
        cal_scores=[0.1, 0.2, 0.3, 0.7, 0.8, 0.9],
        cal_labels=[0, 0, 0, 1, 1, 1],
    )
    assert res_emp["is_empirical"] is True

    with pytest.raises(ValueError):
        compute_conformal_layer({"global_identity_minlen_pct": 50.0}, {"tm_max": 0.6}, alpha=1.5)
