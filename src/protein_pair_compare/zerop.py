"""Zero-parameter C-alpha protein structure comparison (0p / zerop, Boger & Doudna, 2026).

Pure-NumPy implementation of the training-free 0p biophysical structural alignment method:
1. 55D per-residue ``ca_reflect`` descriptors from C-alpha coordinates only (K=4 nearest
   non-adjacent neighbors via midpoint reflection, 10 geometric invariants + 45 quadratic
   products, standardized against a closed-form 3D Gaussian-polymer Jacobson-Stockmayer null).
2. Vectorized anti-diagonal Gotoh affine-gap Smith-Waterman alignment with fixed 0p constants:
   ``55*cos - 20 + aa_weight*BLOSUM62``, gap open 21.0, extend 2.1, window-40 AA composition
   bias, and reverse-query decoy subtraction (``fwd - rev``).
3. 3D rescoring ``swrev3d = max(0, fwd - rev) * sqrt(LDDT * TM_path)`` using C-alpha LDDT
   (15 A cutoff) and fragment-seeded Kabsch TM-score over the 0p alignment.
4. Exact SCOPe40 Simplified Venn-Abers (SVA) calibrated probabilities at Family, Superfamily,
   and Fold levels plus certified Stage-2 Conformal Risk Control (CRC) thresholds.

Reference:
- Boger, R. S. & Doudna, J. A. (2026). A zero-parameter biophysical model outperforms learned
  protein structural alignments. bioRxiv, doi:10.64898/2026.12.03.771265.
- Adapted under the MIT License from https://github.com/ronboger/zerop (Copyright (c) 2026 Ron Boger).
"""

from __future__ import annotations

import csv
import json
import math
from functools import lru_cache
from importlib import resources
from typing import Any

import numpy as np

from protein_pair_compare.sequence import build_blosum_matrix

ZEROP_DIM = 55
ZEROP_COS_SCALE = 55.0
ZEROP_COS_SHIFT = -20.0
ZEROP_GAP_OPEN = 21.0
ZEROP_GAP_EXTEND = 2.1
ZEROP_AA_WEIGHT_PRIMARY = 1.4

_IU = [(r, c) for r in range(10) for c in range(10) if c > r]
_OFF_LP = np.array([r for r, _ in _IU], dtype=np.int64)
_OFF_CP = np.array([c for _, c in _IU], dtype=np.int64)

_FS_ORDER = "ACDEFGHIKLMNPQRSTVWY"
_FS_INDEX = {aa: idx for idx, aa in enumerate(_FS_ORDER)}

# MMseqs2 (MIT) BLOSUM62 1/2-bit scores & background frequencies used for window-40 composition bias in 0p
_PROBM = np.array(
    [
        [3.9291, -0.4085, -1.7534, -0.8639, -2.2101, 0.1596, -1.6251, -1.3218, -0.7340, -1.4646, -0.9353, -1.5307, -0.8143, -0.8040, -1.4135, 1.1158, -0.0454, -0.1894, -2.5269, -1.7640],
        [-0.4085, 8.5821, -3.4600, -3.6125, -2.3755, -2.5004, -2.9878, -1.2277, -3.0363, -1.2775, -1.4198, -2.6598, -2.7952, -2.9019, -3.3892, -0.8750, -0.8667, -0.8077, -2.3041, -2.4071],
        [-1.7534, -3.4600, 5.7742, 1.5103, -3.4839, -1.3135, -1.1189, -3.1212, -0.7018, -3.6057, -3.0585, 1.2717, -1.4801, -0.3134, -1.6058, -0.2610, -1.0507, -3.1426, -4.2143, -3.0650],
        [-0.8639, -3.6125, 1.5103, 4.9028, -3.1924, -2.1102, -0.1177, -3.1944, 0.7753, -2.8465, -1.9980, -0.2680, -1.1162, 1.8546, -0.1154, -0.1469, -0.8633, -2.4423, -2.8354, -2.0205],
        [-2.2101, -2.3755, -3.4839, -3.1924, 6.0461, -3.1074, -1.2342, -0.1609, -3.0787, 0.4148, 0.0126, -2.9940, -3.5973, -3.1644, -2.7863, -2.3690, -2.1076, -0.8490, 0.9176, 2.9391],
        [0.1596, -2.5004, -1.3135, -2.1102, -3.1074, 5.5633, -2.0409, -3.7249, -1.5280, -3.6270, -2.6766, -0.4228, -2.1335, -1.7852, -2.3041, -0.2925, -1.5754, -3.1387, -2.4915, -3.0398],
        [-1.6251, -2.9878, -1.1189, -0.1177, -1.2342, -2.0409, 7.5111, -3.2316, -0.7210, -2.7867, -1.5513, 0.5785, -2.1609, 0.4480, -0.2499, -0.8816, -1.6859, -3.1175, -2.3422, 1.6926],
        [-1.3218, -1.2277, -3.1212, -3.1944, -0.1609, -3.7249, -3.2316, 3.9985, -2.6701, 1.5216, 1.1268, -3.2170, -2.7567, -2.7696, -2.9902, -2.3482, -0.7176, 2.5470, -2.5805, -1.3314],
        [-0.7340, -3.0363, -0.7018, 0.7753, -3.0787, -1.5280, -0.7210, -2.6701, 4.5046, -2.4468, -1.3547, -0.1790, -1.0136, 1.2726, 2.1087, -0.2034, -0.6696, -2.2624, -2.9564, -1.8200],
        [-1.4646, -1.2775, -3.6057, -2.8465, 0.4148, -3.6270, -2.7867, 1.5216, -2.4468, 3.8494, 1.9918, -3.3789, -2.8601, -2.1339, -2.1546, -2.4426, -1.1975, 0.7884, -1.6319, -1.0621],
        [-0.9353, -1.4198, -3.0585, -1.9980, 0.0126, -2.6766, -1.5513, 1.1268, -1.3547, 1.9918, 5.3926, -2.1509, -2.4764, -0.4210, -1.3671, -1.4809, -0.6663, 0.6872, -1.4248, -0.9949],
        [-1.5307, -2.6598, 1.2717, -0.2680, -2.9940, -0.4228, 0.5785, -3.2170, -0.1790, -3.3789, -2.1509, 5.6532, -2.0004, 0.0017, -0.4398, 0.6009, -0.0461, -2.8763, -3.6959, -2.0818],
        [-0.8143, -2.7952, -1.4801, -1.1162, -3.5973, -2.1335, -2.1609, -2.7567, -1.0136, -2.8601, -2.4764, -2.0004, 7.3646, -1.2819, -2.1086, -0.8090, -1.0753, -2.3487, -3.6542, -2.9198],
        [-0.8040, -2.9019, -0.3134, 1.8546, -3.1644, -1.7852, 0.4480, -2.7696, 1.2726, -2.1339, -0.4210, 0.0017, -1.2819, 5.2851, 0.9828, -0.1011, -0.6753, -2.1984, -1.9465, -1.4211],
        [-1.4135, -3.3892, -1.6058, -0.1154, -2.7863, -2.3041, -0.2499, -2.9902, 2.1087, -2.1546, -1.3671, -0.4398, -2.1086, 0.9828, 5.4735, -0.7648, -1.1223, -2.5026, -2.6794, -1.6939],
        [1.1158, -0.8750, -0.2610, -0.1469, -2.3690, -0.2925, -0.8816, -2.3482, -0.2034, -2.4426, -1.4809, 0.6009, -0.8090, -0.1011, -0.7648, 3.8844, 1.3811, -1.6462, -2.7519, -1.6858],
        [-0.0454, -0.8667, -1.0507, -0.8633, -2.1076, -1.5754, -1.6859, -0.7176, -0.6696, -1.1975, -0.6663, -0.0461, -1.0753, -0.6753, -1.1223, 1.3811, 4.5453, -0.0555, -2.4289, -1.6060],
        [-0.1894, -0.8077, -3.1426, -2.4423, -0.8490, -3.1387, -3.1175, 2.5470, -2.2624, 0.7884, 0.6872, -2.8763, -2.3487, -2.1984, -2.5026, -1.6462, -0.0555, 3.7689, -2.8343, -1.2075],
        [-2.5269, -2.3041, -4.2143, -2.8354, 0.9176, -2.4915, -2.3422, -2.5805, -2.9564, -1.6319, -1.4248, -3.6959, -3.6542, -1.9465, -2.6794, -2.7519, -2.4289, -2.8343, 10.5040, 2.1542],
        [-1.7640, -2.4071, -3.0650, -2.0205, 2.9391, -3.0398, 1.6926, -1.3314, -1.8200, -1.0621, -0.9949, -2.0818, -2.9198, -1.4211, -1.6939, -1.6859, -1.6060, -1.2075, 2.1542, 6.5950],
    ],
    dtype=np.float64,
)
_PBACK_RAW = np.array(
    [
        0.07422, 0.02469, 0.05363, 0.05431, 0.04742, 0.07415, 0.02621, 0.06792, 0.05815, 0.09891,
        0.02499, 0.04465, 0.03854, 0.03426, 0.05161, 0.05723, 0.05089, 0.07292, 0.01303, 0.03228,
        0.00001,
    ],
    dtype=np.float64,
)


def _unit(x: np.ndarray) -> np.ndarray:
    return x / np.maximum(np.linalg.norm(x, axis=-1, keepdims=True), 1e-10)


def _l2n(x: np.ndarray) -> np.ndarray:
    arr = np.asarray(x, dtype=np.float32)
    return arr / np.maximum(np.linalg.norm(arr, axis=-1, keepdims=True), 1e-8)


def _virtual_centers_ca(ca_coords: np.ndarray) -> np.ndarray:
    """Reflect neighbors' midpoint through each CA_i: 2*CA_i - 0.5*(CA_{i-1} + CA_{i+1})."""
    ca = np.asarray(ca_coords, dtype=np.float64)
    n = len(ca)
    vc = ca.copy()
    if n >= 3:
        out = 2.0 * ca[1:-1] - 0.5 * (ca[:-2] + ca[2:])
        ok = np.isfinite(out).all(axis=-1)
        vc[1:-1] = np.where(ok[:, None], out, ca[1:-1])
    return vc


@lru_cache(maxsize=4096)
def polymer_null_moments(seq_len: int) -> tuple[np.ndarray, np.ndarray]:
    """Closed-form single-partner mean and sd of the 10 invariants under a 3D Gaussian-polymer null."""
    s_cos = 1.0 / math.sqrt(3.0)
    s_chir1 = math.sqrt(2.0) / 3.0
    rg = np.linspace(3.8, 20.0, 2049)
    wr = (rg ** 2) * np.exp(-(rg ** 2) / 32.0)
    wr = wr / wr.sum()
    mu_r = float(np.sum(wr * rg))
    sd_r = float(math.sqrt(np.sum(wr * ((rg - mu_r) ** 2))))

    if seq_len >= 4:
        d = np.arange(2, seq_len, dtype=np.float64)
        wt = (seq_len - d) * (d ** -1.5)
        wt = wt / wt.sum()
        sd_sep4 = float(math.sqrt(np.sum(wt * (np.minimum(d, 4.0) ** 2))))
        sd_log = float(math.sqrt(np.sum(wt * (np.log1p(d) ** 2))))
        f = d / float(seq_len)
        mu_f = float(np.sum(wt * f))
        sd_f = float(math.sqrt(max(np.sum(wt * (f ** 2)) - mu_f * mu_f, 1e-6)))
    else:
        sd_sep4, sd_log, mu_f, sd_f = 3.0, math.log1p(max(seq_len, 2)), 0.1, 0.15

    mu0 = np.array([1.0 / 3.0, 0.0, 0.0, 0.0, mu_r, 0.0, 0.0, mu_f, 0.0, 0.0], dtype=np.float64)
    sd0 = np.array([0.5 * s_cos, s_cos, s_cos, s_cos, sd_r, sd_sep4, sd_log, sd_f, s_chir1, s_cos], dtype=np.float64)
    mu0.setflags(write=False)
    sd0.setflags(write=False)
    return mu0, sd0


def featurize_ca_reflect(ca_coords: np.ndarray) -> np.ndarray:
    """Compute exact 0p (L, 55) float32 unit descriptors directly from (L, 3) C-alpha coordinates."""
    ca = np.asarray(ca_coords, dtype=np.float32).astype(np.float64)
    n = len(ca)
    if n < 3:
        return np.zeros((n, ZEROP_DIM), dtype=np.float32)

    k_nn = min(4, max(n - 1, 1))
    frame_ok = np.isfinite(ca).all(axis=-1)
    idx = np.arange(n)
    inside = np.zeros(n, dtype=bool)
    inside[1:-1] = True

    vc = _virtual_centers_ca(ca)
    vd = np.linalg.norm(vc[None, :, :] - vc[:, None, :], axis=-1)
    adj = np.abs(idx[:, None] - idx[None, :]) <= 1
    good = np.broadcast_to(inside[None, :], (n, n)).copy() & (~adj)
    no_good = ~good.any(axis=1)
    if no_good.any():
        fallback = np.broadcast_to(inside[None, :], (n, n)).copy()
        np.fill_diagonal(fallback, False)
        good[no_good] = fallback[no_good]
    vd[~good] = np.inf

    j = np.argsort(vd, axis=1)[:, :k_nn]
    jd = np.take_along_axis(vd, j, axis=1)

    safej = np.clip(j, 1, n - 2)
    prev = np.maximum(idx - 1, 0)
    nxt = np.minimum(idx + 1, n - 1)
    u1 = _unit(ca - ca[prev])
    u2 = _unit(ca[nxt] - ca)
    u3 = u1[safej]
    u4 = u2[safej]
    u5 = _unit(ca[safej] - ca[:, None, :])
    sep = (safej - idx[:, None]).astype(np.float64)

    def _dot(a: np.ndarray, b: np.ndarray) -> np.ndarray:
        return (a * b).sum(axis=-1)

    u1b = np.broadcast_to(u1[:, None, :], u3.shape)
    raw = np.stack(
        [
            _dot(u3, u4),
            _dot(u1[:, None, :], u4),
            _dot(u2[:, None, :], u3),
            _dot(u1[:, None, :], u3),
            np.linalg.norm(ca[safej] - ca[:, None, :], axis=-1),
            np.sign(sep) * np.minimum(np.abs(sep), 4.0),
            np.sign(sep) * np.log1p(np.abs(sep)),
            np.abs(sep) / float(n),
            _dot(np.cross(u1b, u3), u5),
            _dot(_unit(np.cross(u1, u2))[:, None, :], u5),
        ],
        axis=-1,
    )

    w = np.exp(-(jd ** 2) / 32.0)
    w /= np.maximum(w.sum(axis=1, keepdims=True), 1e-30)
    valid = frame_ok & inside & np.isfinite(jd).any(axis=1)

    p_bar = (w[:, :, None] * raw).sum(axis=1)
    p_rc = (w[:, :, None] * (raw[:, :, _OFF_LP] * raw[:, :, _OFF_CP])).sum(axis=1)
    mu, sd = polymer_null_moments(n)
    mur, muc = mu[_OFF_LP], mu[_OFF_CP]
    sdr, sdc = sd[_OFF_LP], sd[_OFF_CP]
    pr, pc = p_bar[:, _OFF_LP], p_bar[:, _OFF_CP]

    vmask = valid[:, None]
    lin = np.where(vmask, ((p_bar - mu) / sd) / math.sqrt(10.0), 0.0)
    quad = np.where(vmask, ((p_rc - mur * pc - muc * pr + mur * muc) / (sdr * sdc)) / math.sqrt(45.0), 0.0)
    return _l2n(np.nan_to_num(np.concatenate([lin, quad], axis=1)).astype(np.float32))


def _compute_comp_bias(seq: str, aa_weight: float) -> np.ndarray:
    """Window-40 MMseqs2-style local AA composition bias correction matching 0p."""
    n = len(seq)
    if n == 0 or aa_weight <= 0.0:
        return np.zeros(n, dtype=np.float32)

    lam_over_ln2 = 0.34657 / math.log(2.0)
    p_back = np.empty(21, dtype=np.float64)
    p_back[:20] = _PBACK_RAW[:20] * (1.0 - _PBACK_RAW[20])
    p_back[20] = _PBACK_RAW[20]

    sub_m = np.empty((21, 21), dtype=np.int16)
    vals = aa_weight * lam_over_ln2 * _PROBM
    sub_m[:20, :20] = np.trunc(np.where(vals < 0.0, vals - 0.5, vals + 0.5)).astype(np.int16)
    xv = aa_weight * lam_over_ln2 * (-1.0)
    x_int = int(xv - 0.5 if xv < 0.0 else xv + 0.5)
    sub_m[:, 20] = x_int
    sub_m[20, :] = x_int

    seq_ids = np.array([_FS_INDEX.get(ch.upper(), 20) for ch in seq], dtype=np.int32)
    row_bg = sub_m.astype(np.float64) @ p_back
    out = np.zeros(n, dtype=np.float32)
    half_win = 20
    for i in range(n):
        lo = max(0, i - half_win)
        hi = min(n, i + half_win)
        wlen = hi - lo
        si = int(seq_ids[i])
        row = sub_m[si]
        s_val = int(np.sum(row[seq_ids[lo:hi]])) - int(row[si])
        delta_s = (-float(s_val) / float(wlen)) + float(row_bg[si])
        out[i] = float(int(delta_s - 0.5 if delta_s < 0.0 else delta_s + 0.5))
    return out


def gotoh_affine_sw_0p(
    score_matrix: np.ndarray,
    *,
    gap_open: float = ZEROP_GAP_OPEN,
    gap_extend: float = ZEROP_GAP_EXTEND,
    need_path: bool = True,
) -> tuple[float, list[tuple[int, int]]]:
    """Vectorized anti-diagonal Gotoh affine-gap Smith-Waterman matching 0p's C++ kernel."""
    u = np.asarray(score_matrix, dtype=np.float64)
    n, m = u.shape
    if n == 0 or m == 0:
        return 0.0, []

    neg = -1e30
    H = np.zeros((n + 1, m + 1), dtype=np.float64)
    E = np.full((n + 1, m + 1), neg, dtype=np.float64)
    F = np.full((n + 1, m + 1), neg, dtype=np.float64)
    trace = np.zeros((n + 1, m + 1), dtype=np.uint8) if need_path else None

    for d in range(2, n + m + 1):
        i_start = max(1, d - m)
        i_end = min(n, d - 1)
        ii = np.arange(i_start, i_end + 1)
        jj = d - ii

        e_open = H[ii, jj - 1] - gap_open
        e_ext = E[ii, jj - 1] - gap_extend
        e_from_ext = e_ext > e_open
        e_val = np.where(e_from_ext, e_ext, e_open)
        E[ii, jj] = e_val

        f_open = H[ii - 1, jj] - gap_open
        f_ext = F[ii - 1, jj] - gap_extend
        f_from_ext = f_ext > f_open
        f_val = np.where(f_from_ext, f_ext, f_open)
        F[ii, jj] = f_val

        h_diag = H[ii - 1, jj - 1] + u[ii - 1, jj - 1]
        h_val = np.maximum(0.0, np.maximum(h_diag, np.maximum(e_val, f_val)))
        H[ii, jj] = h_val

        if trace is not None:
            h_src = np.zeros(h_val.shape, dtype=np.uint8)
            m_diag = h_diag > 0.0
            h_src = np.where(m_diag, np.uint8(1), h_src)
            cur = np.where(m_diag, h_diag, 0.0)
            m_e = e_val > cur
            h_src = np.where(m_e, np.uint8(2), h_src)
            cur = np.where(m_e, e_val, cur)
            m_f = f_val > cur
            h_src = np.where(m_f, np.uint8(3), h_src)
            trace[ii, jj] = (
                h_src
                | (e_from_ext.astype(np.uint8) << np.uint8(2))
                | (f_from_ext.astype(np.uint8) << np.uint8(3))
            )

    best_flat = int(np.argmax(H))
    bi, bj = divmod(best_flat, m + 1)
    best_score = float(H[bi, bj])

    if not need_path or trace is None or best_score <= 0.0:
        return best_score, []

    pairs: list[tuple[int, int]] = []
    i, j = bi, bj
    state = 0
    while i > 0 and j > 0:
        t = int(trace[i, j])
        if state == 0:
            hs = t & 3
            if hs == 0:
                break
            if hs == 1:
                pairs.append((i - 1, j - 1))
                i -= 1
                j -= 1
            elif hs == 2:
                state = 1
            else:
                state = 2
        elif state == 1:
            es = (t >> 2) & 1
            j -= 1
            if es == 0:
                state = 0
        else:
            fs = (t >> 3) & 1
            i -= 1
            if fs == 0:
                state = 0
    pairs.reverse()
    return best_score, pairs


def compute_aln_lddt(
    pairs: list[tuple[int, int]],
    coords_a: np.ndarray,
    coords_b: np.ndarray,
    cutoff: float = 15.0,
) -> float:
    """Exact C-alpha LDDT over an aligned residue path (15 A cutoff; 0.5/1/2/4 A thresholds)."""
    if len(pairs) < 2:
        return 0.0
    ca_a = np.asarray(coords_a, dtype=np.float64)
    ca_b = np.asarray(coords_b, dtype=np.float64)

    # Full-query neighbor count within cutoff for each residue i in A
    da_full = np.linalg.norm(ca_a[:, None, :] - ca_a[None, :, :], axis=-1)
    np.fill_diagonal(da_full, np.inf)
    q_counts = np.sum(da_full < cutoff, axis=1)

    idx_a = np.array([p[0] for p in pairs], dtype=int)
    idx_b = np.array([p[1] for p in pairs], dtype=int)
    da_sub = np.linalg.norm(ca_a[idx_a][:, None, :] - ca_a[idx_a][None, :, :], axis=-1)
    db_sub = np.linalg.norm(ca_b[idx_b][:, None, :] - ca_b[idx_b][None, :, :], axis=-1)
    np.fill_diagonal(da_sub, np.inf)

    in_cut = da_sub < cutoff
    dl = np.abs(da_sub - db_sub)
    sc = 0.25 * (
        (dl < 0.5).astype(np.float64)
        + (dl < 1.0).astype(np.float64)
        + (dl < 2.0).astype(np.float64)
        + (dl < 4.0).astype(np.float64)
    )
    preserved = np.sum(np.where(in_cut, sc, 0.0), axis=1)
    denom = q_counts[idx_a]
    valid = denom > 0
    if not np.any(valid):
        return 0.0
    return float(np.mean(preserved[valid] / denom[valid]))


def _kabsch_align(p: np.ndarray, q: np.ndarray, weights: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Weighted Kabsch superposition finding (R, t) minimizing sum w_k ||p_k @ R.T + t - q_k||^2."""
    if weights is None:
        w = np.ones(len(p), dtype=np.float64)
    else:
        w = np.asarray(weights, dtype=np.float64)
    w_sum = max(float(np.sum(w)), 1e-12)
    mu_p = np.sum(p * w[:, None], axis=0) / w_sum
    mu_q = np.sum(q * w[:, None], axis=0) / w_sum
    pc = p - mu_p
    qc = q - mu_q
    cov = (qc * w[:, None]).T @ pc
    u_mat, _, vt = np.linalg.svd(cov)
    d_sign = 1.0 if np.linalg.det(u_mat @ vt) >= 0.0 else -1.0
    r_mat = u_mat @ np.diag([1.0, 1.0, d_sign]) @ vt
    t_vec = mu_q - mu_p @ r_mat.T
    return r_mat, t_vec


def compute_path_tm_and_rmsd(
    pairs: list[tuple[int, int]],
    coords_a: np.ndarray,
    coords_b: np.ndarray,
) -> tuple[float, float]:
    """Fragment-seeded iterative TM-score (normalized by min aligned span, matching 0p) and Kabsch RMSD."""
    k = len(pairs)
    if k < 3:
        return 0.0, np.nan

    idx_a = np.array([p[0] for p in pairs], dtype=int)
    idx_b = np.array([p[1] for p in pairs], dtype=int)
    pa = np.asarray(coords_a, dtype=np.float64)[idx_a]
    pb = np.asarray(coords_b, dtype=np.float64)[idx_b]

    # Unweighted Kabsch RMSD over the 0p path
    r0, t0 = _kabsch_align(pa, pb)
    d0_sq = np.sum((pa @ r0.T + t0 - pb) ** 2, axis=1)
    rmsd = float(np.sqrt(np.mean(d0_sq)))

    # TM-score normalized by min(q_span, t_span) as in zerop_tm_mit.h
    q_span = int(idx_a[-1] - idx_a[0] + 1)
    t_span = int(idx_b[-1] - idx_b[0] + 1)
    norm_len = max(min(q_span, t_span), 1)
    d0 = (1.24 * ((norm_len - 15.0) ** (1.0 / 3.0)) - 1.8) if norm_len > 21 else 0.5
    d0 = max(d0, 0.5)
    d02 = d0 * d0

    best_tm = float(np.sum(1.0 / (1.0 + d0_sq / d02)) / norm_len)

    # Fragment-seeded iterative TM-score optimization (lengths K, K/2, K/4, >=4)
    frag_lens = sorted({k, max(4, k // 2), max(4, k // 4)}, reverse=True)
    for flen in frag_lens:
        if flen > k:
            continue
        step = max(1, flen // 2)
        starts = list(range(0, k - flen + 1, step))
        if starts[-1] != k - flen:
            starts.append(k - flen)
        for st in starts[:12]:
            r_cur, t_cur = _kabsch_align(pa[st : st + flen], pb[st : st + flen])
            for _ in range(3):
                dsq = np.sum((pa @ r_cur.T + t_cur - pb) ** 2, axis=1)
                tm_cur = float(np.sum(1.0 / (1.0 + dsq / d02)) / norm_len)
                if tm_cur > best_tm:
                    best_tm = tm_cur
                w = 1.0 / (1.0 + dsq / d02)
                r_cur, t_cur = _kabsch_align(pa, pb, weights=w)

    return float(min(1.0, best_tm)), rmsd


@lru_cache(maxsize=4)
def _load_sva_table(table_key: str) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    fname = "zerop_sva_scope_aa00.csv" if table_key == "scope_aa00" else "zerop_sva_scope_aa14.csv"
    cols_names = (
        "fam_p_low", "fam_p_high", "fam_p",
        "sfam_p_low", "sfam_p_high", "sfam_p",
        "fold_p_low", "fold_p_high", "fold_p",
    )
    with resources.files("protein_pair_compare.data").joinpath(fname).open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        rows = [[float(r["score"])] + [float(r[c]) for c in cols_names] for r in reader]
    arr = np.asarray(rows, dtype=np.float64)
    return arr[:, 0], {c: arr[:, idx + 1] for idx, c in enumerate(cols_names)}


def lookup_zerop_sva(score_swrev3d: float, *, aa_weight: float = ZEROP_AA_WEIGHT_PRIMARY) -> dict[str, Any]:
    """Interpolate SCOPe40 Simplified Venn-Abers (SVA) Family, Superfamily, and Fold probabilities."""
    table_key = "scope_aa00" if aa_weight == 0.0 else "scope_aa14"
    grid, cols = _load_sva_table(table_key)
    s = float(score_swrev3d)
    raw = {k: float(np.interp(s, grid, v)) for k, v in cols.items()}
    # Enforce hierarchy monotonicity: fam <= sfam <= fold
    for suf in ("_p_low", "_p_high", "_p"):
        raw["sfam" + suf] = max(raw["sfam" + suf], raw["fam" + suf])
        raw["fold" + suf] = max(raw["fold" + suf], raw["sfam" + suf])
    return {
        "table": table_key,
        "fam_p_low": raw["fam_p_low"],
        "fam_p_high": raw["fam_p_high"],
        "fam_p": raw["fam_p"],
        "sfam_p_low": raw["sfam_p_low"],
        "sfam_p_high": raw["sfam_p_high"],
        "sfam_p": raw["sfam_p"],
        "fold_p_low": raw["fold_p_low"],
        "fold_p_high": raw["fold_p_high"],
        "fold_p": raw["fold_p"],
    }


@lru_cache(maxsize=1)
def _load_crc_thresholds() -> dict[str, Any]:
    with resources.files("protein_pair_compare.data").joinpath("zerop_stage2_crc.json").open("r", encoding="utf-8") as fh:
        return json.load(fh)


def lookup_zerop_crc_threshold(
    alpha: float = 0.10,
    *,
    level: str = "sfam_excl",
    aa_weight: float = ZEROP_AA_WEIGHT_PRIMARY,
) -> dict[str, Any] | None:
    """Return the certified Stage-2 Conformal Risk Control cutoff from Boger & Doudna's SCOPe40 table."""
    table_key = "scope_aa00" if aa_weight == 0.0 else "scope_aa14"
    data = _load_crc_thresholds().get(table_key, {}).get(level)
    if not data:
        return None
    certified = {float(a): entry for a, entry in data["alphas"].items() if entry.get("certified")}
    grid_alpha = max((a for a in certified if a <= alpha + 1e-12), default=None)
    if grid_alpha is None:
        return None
    entry = certified[grid_alpha]
    return {
        "table": table_key,
        "level": level,
        "alpha_requested": float(alpha),
        "alpha_certified": float(grid_alpha),
        "threshold": float(entry["threshold"]),
        "cal_cfnr": float(entry["cal_cfnr"]),
        "crc_upper": float(entry["crc_upper"]),
    }


def compute_zerop_layer(
    prot_a: dict[str, Any],
    prot_b: dict[str, Any],
    *,
    aa_weight: float = ZEROP_AA_WEIGHT_PRIMARY,
    crc_alpha: float = 0.10,
) -> dict[str, Any]:
    """Compute the complete zero-parameter 0p C-alpha structural comparison + SCOPe40 SVA/CRC calibration."""
    coords_a = np.asarray(prot_a["coords"], dtype=np.float64)
    coords_b = np.asarray(prot_b["coords"], dtype=np.float64)
    seq_a = prot_a["seq"]
    seq_b = prot_b["seq"]
    la, lb = len(seq_a), len(seq_b)

    feat_a = featurize_ca_reflect(coords_a)
    feat_b = featurize_ca_reflect(coords_b)
    cos_matrix = (feat_a @ feat_b.T).astype(np.float32)

    b62 = build_blosum_matrix(seq_a, seq_b).astype(np.float32) if aa_weight > 0.0 else None
    u_fwd = ZEROP_COS_SCALE * cos_matrix + ZEROP_COS_SHIFT
    if b62 is not None:
        u_fwd = u_fwd + float(aa_weight) * b62
        bias_fwd = _compute_comp_bias(seq_a, aa_weight)
        u_fwd = u_fwd + bias_fwd[:, None]

    fwd_score, pairs = gotoh_affine_sw_0p(u_fwd, need_path=True)

    # Reverse-query decoy subtraction
    cos_rev = cos_matrix[::-1, :]
    u_rev = ZEROP_COS_SCALE * cos_rev + ZEROP_COS_SHIFT
    if b62 is not None:
        u_rev = u_rev + float(aa_weight) * b62[::-1, :]
        bias_rev = _compute_comp_bias(seq_a[::-1], aa_weight)
        u_rev = u_rev + bias_rev[:, None]
    rev_score, _ = gotoh_affine_sw_0p(u_rev, need_path=False)

    fwd_minus_rev = float(fwd_score - rev_score)
    lddt = compute_aln_lddt(pairs, coords_a, coords_b) if pairs else 0.0
    tm_path, rmsd_path = compute_path_tm_and_rmsd(pairs, coords_a, coords_b)
    swrev3d = float(max(0.0, fwd_minus_rev) * math.sqrt(max(0.0, lddt) * max(0.0, tm_path)))

    sva = lookup_zerop_sva(swrev3d, aa_weight=aa_weight)
    crc_sfam = lookup_zerop_crc_threshold(crc_alpha, level="sfam_excl", aa_weight=aa_weight)
    crc_fold = lookup_zerop_crc_threshold(crc_alpha, level="fold", aa_weight=aa_weight)

    pair_b_1d = np.full(la, -1, dtype=int)
    cos_aligned_1d = np.full(la, np.nan, dtype=float)
    cos_max_1d = np.max(cos_matrix, axis=1).astype(float) if (la > 0 and lb > 0) else np.zeros(la, dtype=float)
    pair_a_1d = np.full(lb, -1, dtype=int)
    cos_aligned_1d_b = np.full(lb, np.nan, dtype=float)
    cos_max_1d_b = np.max(cos_matrix, axis=0).astype(float) if (la > 0 and lb > 0) else np.zeros(lb, dtype=float)
    for i, j in pairs:
        pair_b_1d[i] = j
        cos_aligned_1d[i] = float(cos_matrix[i, j])
        pair_a_1d[j] = i
        cos_aligned_1d_b[j] = float(cos_matrix[i, j])

    mean_cos_aln = float(np.mean([cos_matrix[i, j] for i, j in pairs])) if pairs else 0.0
    aln_ident_pct = (
        100.0 * sum(1 for i, j in pairs if seq_a[i] == seq_b[j]) / len(pairs)
        if pairs
        else 0.0
    )
    span_a = (int(prot_a["resnums"][pairs[0][0]]), int(prot_a["resnums"][pairs[-1][0]])) if pairs else None
    span_b = (int(prot_b["resnums"][pairs[0][1]]), int(prot_b["resnums"][pairs[-1][1]])) if pairs else None

    return {
        "aa_weight": float(aa_weight),
        "fwd_score": float(fwd_score),
        "rev_score": float(rev_score),
        "fwd_minus_rev": fwd_minus_rev,
        "lddt": float(lddt),
        "tm_path": float(tm_path),
        "rmsd_path_A": rmsd_path,
        "swrev3d": swrev3d,
        "aln_len": len(pairs),
        "aln_ident_pct": aln_ident_pct,
        "mean_cos_aln": mean_cos_aln,
        "span_a": span_a,
        "span_b": span_b,
        "pairs": pairs,
        "pair_b_1d": pair_b_1d,
        "cos_matrix": cos_matrix,
        "cos_aligned_1d": cos_aligned_1d,
        "cos_max_1d": cos_max_1d,
        "pair_a_1d": pair_a_1d,
        "cos_aligned_1d_b": cos_aligned_1d_b,
        "cos_max_1d_b": cos_max_1d_b,
        "sva": sva,
        "crc_sfam": crc_sfam,
        "crc_fold": crc_fold,
        "passes_crc_sfam": bool(crc_sfam is not None and swrev3d >= crc_sfam["threshold"]),
        "passes_crc_fold": bool(crc_fold is not None and swrev3d >= crc_fold["threshold"]),
    }
