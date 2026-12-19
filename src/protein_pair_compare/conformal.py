"""Conformal Protein Retrieval (CPR) calibration: Venn-Abers intervals, split p-values, and FNR/FDR risk control.

Implements the distribution-free statistical calibration framework from:
- Boger, Chithrananda, Angelopoulos, Yoon, Jordan & Doudna (2025), Nature Communications 16:85
  (https://doi.org/10.1038/s41467-024-55676-y)
- Vovk & Petej (2014), Venn-Abers Predictors (UAI 2014, arXiv:1211.0025)
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any, Literal

import numpy as np

ConformalMetric = Literal["tm_max", "plm_mean_eba", "seq_identity"]

VALID_CONFORMAL_METRICS: tuple[str, ...] = ("tm_max", "plm_mean_eba", "seq_identity")


def isotonic_regression_pava(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Exact non-decreasing Pool-Adjacent-Violators Algorithm (PAVA) matching sklearn IsotonicRegression.

    Returns (unique_sorted_x, fitted_y_at_unique_x).
    """
    x_arr = np.asarray(x, dtype=np.float64)
    y_arr = np.asarray(y, dtype=np.float64)
    if x_arr.size == 0 or x_arr.size != y_arr.size:
        raise ValueError("x and y must be non-empty 1D arrays of equal length.")

    order = np.argsort(x_arr, kind="mergesort")
    xs = x_arr[order]
    ys = y_arr[order]

    # Aggregate identical x values into weighted groups before PAVA
    uniq_x: list[float] = []
    grp_sum: list[float] = []
    grp_w: list[float] = []
    for xi, yi in zip(xs, ys, strict=True):
        if uniq_x and xi == uniq_x[-1]:
            grp_sum[-1] += float(yi)
            grp_w[-1] += 1.0
        else:
            uniq_x.append(float(xi))
            grp_sum.append(float(yi))
            grp_w.append(1.0)

    # PAVA stack: each block is [start_idx, end_idx, sum_y, weight]
    blocks: list[list[float]] = []
    for idx, (sy, w) in enumerate(zip(grp_sum, grp_w, strict=True)):
        blocks.append([float(idx), float(idx), sy, w])
        while len(blocks) >= 2 and (blocks[-2][2] / blocks[-2][3]) > (blocks[-1][2] / blocks[-1][3]):
            last = blocks.pop()
            blocks[-1][1] = last[1]
            blocks[-1][2] += last[2]
            blocks[-1][3] += last[3]

    y_fit = np.empty(len(uniq_x), dtype=np.float64)
    for st, en, sy, w in blocks:
        val = sy / w
        y_fit[int(st) : int(en) + 1] = val

    return np.asarray(uniq_x, dtype=np.float64), y_fit


def _predict_isotonic(uniq_x: np.ndarray, y_fit: np.ndarray, x_query: float) -> float:
    """Evaluate fitted PAVA curve with out_of_bounds='clip' and linear interpolation between knots."""
    if x_query <= uniq_x[0]:
        return float(y_fit[0])
    if x_query >= uniq_x[-1]:
        return float(y_fit[-1])
    pos = int(np.searchsorted(uniq_x, x_query, side="left"))
    if uniq_x[pos] == x_query:
        return float(y_fit[pos])
    x0, x1 = float(uniq_x[pos - 1]), float(uniq_x[pos])
    y0, y1 = float(y_fit[pos - 1]), float(y_fit[pos])
    if x1 == x0:
        return 0.5 * (y0 + y1)
    t = (x_query - x0) / (x1 - x0)
    return y0 + t * (y1 - y0)


def venn_abers_predict(
    cal_scores: np.ndarray,
    cal_labels: np.ndarray,
    test_score: float,
) -> dict[str, float]:
    """Compute exact Venn-Abers calibrated probability interval [p0, p1] and minimax point probability.

    Under exchangeability of calibration and test pairs, the true conditional probability lies
    in [p0, p1] with valid finite-sample calibration (Vovk & Petej, 2014; Boger et al., 2025).
    """
    xs = np.asarray(cal_scores, dtype=np.float64)
    ys = np.asarray(cal_labels, dtype=np.float64)
    if xs.size == 0 or xs.size != ys.size:
        raise ValueError("Calibration scores and labels must be non-empty 1D arrays of equal length.")

    x_aug = np.append(xs, float(test_score))

    y0 = np.append(ys, 0.0)
    ux0, fit0 = isotonic_regression_pava(x_aug, y0)
    p0 = float(np.clip(_predict_isotonic(ux0, fit0, float(test_score)), 0.0, 1.0))

    y1 = np.append(ys, 1.0)
    ux1, fit1 = isotonic_regression_pava(x_aug, y1)
    p1 = float(np.clip(_predict_isotonic(ux1, fit1, float(test_score)), 0.0, 1.0))

    if p0 > p1:
        p0, p1 = p1, p0

    denom = 1.0 - p0 + p1
    p_point = float(p1 / denom) if denom > 1e-12 else 0.5
    return {
        "p0": p0,
        "p1": p1,
        "p_calibrated": p_point,
        "interval_width": float(max(0.0, p1 - p0)),
    }


def conformal_p_value(null_scores: np.ndarray, test_score: float) -> float:
    """Exact finite-sample split conformal p-value against a negative (non-homolog) calibration set."""
    neg = np.asarray(null_scores, dtype=np.float64)
    if neg.size == 0:
        return 1.0
    ge_count = int(np.sum(neg >= float(test_score)))
    return float((1 + ge_count) / (1 + neg.size))


def conformal_fnr_threshold(cal_scores: np.ndarray, cal_labels: np.ndarray, alpha: float = 0.10) -> float:
    """Conformal Risk Control threshold controlling False Negative Rate <= alpha (Boger et al., 2025)."""
    xs = np.asarray(cal_scores, dtype=np.float64)
    ys = np.asarray(cal_labels, dtype=bool)
    pos = np.sort(xs[ys])
    n = int(pos.size)
    if n == 0:
        return float(np.min(xs)) if xs.size else 0.0
    q = max(float(alpha) - (1.0 - float(alpha)) / n, 0.0)
    idx = int(math.floor(q * (n - 1)))
    return float(pos[idx])


def _binom_cdf_exact(k: int, n: int, p: float) -> float:
    """Exact lower-tail Binomial CDF P(Binom(n, p) <= k) using log-gamma (no scipy dependency)."""
    if k < 0:
        return 0.0
    if k >= n:
        return 1.0
    if p <= 0.0:
        return 1.0
    if p >= 1.0:
        return 0.0
    log_p = math.log(p)
    log_q = math.log(1.0 - p)
    lg_n1 = math.lgamma(n + 1)
    log_terms = [
        lg_n1 - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * log_p + (n - i) * log_q
        for i in range(k + 1)
    ]
    m = max(log_terms)
    total = math.exp(m) * sum(math.exp(lt - m) for lt in log_terms)
    return float(min(1.0, max(0.0, total)))


def conformal_fdr_threshold(
    cal_scores: np.ndarray,
    cal_labels: np.ndarray,
    alpha: float = 0.10,
    delta: float = 0.10,
    n_grid: int | None = None,
) -> tuple[float, float]:
    """Learn-Then-Test (LTT) FDR threshold controlling empirical FDR <= alpha at confidence 1 - delta.

    Uses exact finite-sample Binomial tail p-values across unique sorted scores in strict descending
    fixed-sequence order (Angelopoulos et al., 2021; Boger et al., 2025): testing stops immediately
    at the first non-empty threshold failing ``p <= delta`` to preserve finite-sample FWER control.
    Returns ``(lambda_fdr, empirical_fdr_at_lambda)``. If no threshold passes, returns ``(inf, top_fdr)``.
    """
    xs = np.asarray(cal_scores, dtype=np.float64)
    ys = np.asarray(cal_labels, dtype=bool)
    if xs.size == 0:
        return float("inf"), 1.0

    if n_grid is not None and n_grid > 0:
        lo, hi = float(np.min(xs)), float(np.max(xs))
        lambdas = np.array([hi], dtype=np.float64) if hi <= lo else np.linspace(lo, hi, n_grid)
    else:
        lambdas = np.unique(xs)

    # Label-free minimum discovery count required so P(Binom(n, alpha) <= 0) = (1 - alpha)^n <= delta
    min_disc = max(1, math.ceil(math.log(float(delta)) / math.log(1.0 - float(alpha))))

    best_idx: int | None = None
    best_fdr: float = 0.0
    top_fdr: float | None = None

    for idx in range(lambdas.size - 1, -1, -1):
        lam = float(lambdas[idx])
        selected = xs >= lam
        n_disc = int(np.sum(selected))
        if n_disc < min_disc:
            continue
        n_false = int(np.sum((~ys) & selected))
        emp_fdr = float(n_false / n_disc)
        if top_fdr is None:
            top_fdr = emp_fdr
        pval = _binom_cdf_exact(n_false, n_disc, float(alpha))
        if pval <= float(delta):
            best_idx = idx
            best_fdr = emp_fdr
        else:
            # Strict fixed-sequence testing: stop immediately at first failing testable threshold
            break

    if best_idx is None:
        return float("inf"), float(top_fdr if top_fdr is not None else 1.0)
    return float(lambdas[best_idx]), float(best_fdr)


def get_builtin_calibration(metric: ConformalMetric = "tm_max") -> tuple[np.ndarray, np.ndarray, str]:
    """Return a deterministic illustrative parametric prior (scores, labels, source_label).

    Uses an exact 400-point grid with a 32-bit Knuth hash so Python and TypeScript implementations
    yield bit-identical calibration arrays. This prior is **non-empirical**: for strict finite-sample
    distribution-free guarantees on a specific domain, supply an empirical calibration CSV via
    ``calibration_path`` or ``cal_scores`` / ``cal_labels``.
    """
    n = 400
    i_vals = np.arange(n, dtype=np.float64)
    u = np.array([((i * 2654435761) & 0xFFFFFFFF) / 4294967296.0 for i in range(n)], dtype=np.float64)

    if metric == "tm_max":
        scores = 0.08 + (0.99 - 0.08) * (i_vals / (n - 1))
        probs = 1.0 / (1.0 + np.exp(-22.0 * (scores - 0.50)))
        labels = (u < probs).astype(np.int8)
        src = "illustrative_parametric_prior (Xu & Zhang 2010 TM curve; n=400; non-empirical)"
        return scores, labels, src

    if metric == "plm_mean_eba":
        scores = -0.5 + (5.5 - (-0.5)) * (i_vals / (n - 1))
        probs = 1.0 / (1.0 + np.exp(-2.8 * (scores - 1.85)))
        labels = (u < probs).astype(np.int8)
        src = "illustrative_parametric_prior (Pantolini et al. 2024 EBA curve; n=400; non-empirical)"
        return scores, labels, src

    if metric == "seq_identity":
        scores = 5.0 + (98.0 - 5.0) * (i_vals / (n - 1))
        probs = 1.0 / (1.0 + np.exp(-0.24 * (scores - 28.0)))
        labels = (u < probs).astype(np.int8)
        src = "illustrative_parametric_prior (Rost 1999 twilight curve; n=400; non-empirical)"
        return scores, labels, src

    raise ValueError(f"Unsupported conformal metric '{metric}'. Expected one of {VALID_CONFORMAL_METRICS}.")


def load_calibration_csv(path: str | Path) -> tuple[np.ndarray, np.ndarray, str]:
    """Load a user-supplied calibration CSV containing columns `score` and `label` (0/1 or true/false)."""
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Calibration CSV not found: {p}")
    scores: list[float] = []
    labels: list[int] = []
    with p.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames or "score" not in reader.fieldnames or "label" not in reader.fieldnames:
            raise ValueError(
                f"Calibration CSV '{p.name}' must have header columns 'score' and 'label' "
                f"(found: {reader.fieldnames})."
            )
        for row in reader:
            raw_s = (row.get("score") or "").strip()
            raw_l = (row.get("label") or "").strip().lower()
            if not raw_s or not raw_l:
                continue
            scores.append(float(raw_s))
            if raw_l in {"1", "true", "yes", "t", "y"}:
                labels.append(1)
            elif raw_l in {"0", "false", "no", "f", "n"}:
                labels.append(0)
            else:
                labels.append(int(float(raw_l) > 0.5))
    if len(scores) < 5:
        raise ValueError(f"Calibration CSV '{p.name}' contains too few valid rows ({len(scores)}; need >= 5).")
    return (
        np.asarray(scores, dtype=np.float64),
        np.asarray(labels, dtype=np.int8),
        f"empirical_csv ({p.name}; n={len(scores)})",
    )


def _extract_pair_score(
    metric: ConformalMetric,
    seq_res: dict[str, Any],
    struct_res: dict[str, Any],
    plm_res: dict[str, Any] | None,
) -> tuple[str, float]:
    """Extract the scalar similarity score for the chosen conformal calibration metric."""
    if metric == "plm_mean_eba":
        if plm_res is not None and np.isfinite(plm_res.get("plm_mean_eba", np.nan)):
            return "plm_mean_eba", float(plm_res["plm_mean_eba"])
        # Graceful fallback to TM-score when pLM was skipped
        return "tm_max", float(struct_res["tm_max"])
    if metric == "seq_identity":
        return "seq_identity", float(seq_res["global_identity_minlen_pct"])
    return "tm_max", float(struct_res["tm_max"])


def compute_conformal_layer(
    seq_res: dict[str, Any],
    struct_res: dict[str, Any],
    plm_res: dict[str, Any] | None = None,
    *,
    metric: ConformalMetric = "tm_max",
    alpha: float = 0.10,
    delta: float = 0.10,
    calibration_path: str | Path | None = None,
    cal_scores: np.ndarray | list[float] | None = None,
    cal_labels: np.ndarray | list[int] | None = None,
) -> dict[str, Any]:
    """Run Conformal Protein Retrieval calibration (Venn-Abers interval, split p-value, FNR/FDR thresholds)."""
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"conformal alpha must lie in (0, 1), got {alpha}.")
    if not (0.0 < delta < 1.0):
        raise ValueError(f"conformal delta must lie in (0, 1), got {delta}.")

    eff_metric, test_score = _extract_pair_score(metric, seq_res, struct_res, plm_res)

    if cal_scores is not None and cal_labels is not None:
        xs = np.asarray(cal_scores, dtype=np.float64)
        ys = np.asarray(cal_labels, dtype=np.int8)
        cal_source = f"empirical_array (n={xs.size})"
        is_empirical = True
    elif calibration_path is not None:
        xs, ys, cal_source = load_calibration_csv(calibration_path)
        is_empirical = True
    else:
        xs, ys, cal_source = get_builtin_calibration(eff_metric)  # type: ignore[arg-type]
        is_empirical = False

    va = venn_abers_predict(xs, ys, test_score)
    neg_scores = xs[ys == 0]
    p_val = conformal_p_value(neg_scores, test_score)
    lam_fnr = conformal_fnr_threshold(xs, ys, alpha=alpha)
    lam_fdr, emp_fdr = conformal_fdr_threshold(xs, ys, alpha=alpha, delta=delta)

    passes_fnr = bool(test_score >= lam_fnr)
    passes_fdr = bool(math.isfinite(lam_fdr) and test_score >= lam_fdr)
    if passes_fdr:
        decision = f"HIGH-CONFIDENCE HIT (passes FDR <= {alpha:.0%} & FNR <= {alpha:.0%})"
    elif passes_fnr:
        decision = f"CANDIDATE HIT (passes FNR <= {alpha:.0%} recall screen; below strict FDR <= {alpha:.0%})"
    else:
        decision = f"BELOW CONFORMAL THRESHOLD (alpha={alpha:.2f})"
    if not is_empirical:
        decision += " [illustrative prior — supply --conformal-cal for empirical guarantees]"

    return {
        "metric": eff_metric,
        "score": float(test_score),
        "calibration_source": cal_source,
        "is_empirical": is_empirical,
        "n_cal": int(xs.size),
        "n_cal_pos": int(np.sum(ys == 1)),
        "n_cal_neg": int(np.sum(ys == 0)),
        "p0": va["p0"],
        "p1": va["p1"],
        "p_calibrated": va["p_calibrated"],
        "interval_width": va["interval_width"],
        "p_value": p_val,
        "alpha": float(alpha),
        "delta": float(delta),
        "lambda_fnr": lam_fnr,
        "lambda_fdr": lam_fdr,
        "empirical_fdr_at_lambda": emp_fdr,
        "passes_fnr": passes_fnr,
        "passes_fdr": passes_fdr,
        "decision": decision,
    }
