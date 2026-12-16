"""Layer 2: 3D structural superposition (TM-align), proximity matrices, and region RMSD."""

from __future__ import annotations

from typing import Any

import numpy as np
from tmtools import tm_align


def superpose_coords_verified(
    coords_a: np.ndarray,
    coords_b: np.ndarray,
    aligned_pairs: list[tuple[int, int]],
    u: np.ndarray,
    t: np.ndarray,
    expected_rmsd: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Verify rotation convention (coords @ u.T + t vs. coords @ u + t) against TM-align RMSD."""
    r1 = np.asarray(u, dtype=np.float64).T
    r2 = np.asarray(u, dtype=np.float64)
    t_vec = np.asarray(t, dtype=np.float64)
    cand1 = coords_a @ r1 + t_vec
    cand2 = coords_a @ r2 + t_vec
    if not aligned_pairs:
        return cand1, r1, t_vec

    idx_a = [i for i, _ in aligned_pairs]
    idx_b = [j for _, j in aligned_pairs]
    rmsd1 = float(np.sqrt(np.mean(np.sum((cand1[idx_a] - coords_b[idx_b]) ** 2, axis=1))))
    rmsd2 = float(np.sqrt(np.mean(np.sum((cand2[idx_a] - coords_b[idx_b]) ** 2, axis=1))))
    if abs(rmsd1 - expected_rmsd) <= abs(rmsd2 - expected_rmsd):
        return cand1, r1, t_vec
    return cand2, r2, t_vec


def compute_structure_layer(
    prot_a: dict[str, Any],
    prot_b: dict[str, Any],
    highlight_regions_a: set[int] | None = None,
) -> dict[str, Any]:
    """Run 3D structural superposition via TM-align and compute pairwise C-alpha proximity metrics."""
    if len(prot_a["coords"]) < 3 or len(prot_b["coords"]) < 3:
        raise ValueError("Both proteins must have at least 3 residues with CA atoms for TM-align.")

    res = tm_align(prot_a["coords"], prot_b["coords"], prot_a["seq"], prot_b["seq"])

    aligned_pairs: list[tuple[int, int]] = []
    i_idx = 0
    j_idx = 0
    for ch_a, ch_b in zip(res.seqxA, res.seqyA, strict=True):
        has_a = ch_a != "-"
        has_b = ch_b != "-"
        if has_a and has_b:
            aligned_pairs.append((i_idx, j_idx))
        if has_a:
            i_idx += 1
        if has_b:
            j_idx += 1

    coords_a_sup, rot_matrix, trans_vec = superpose_coords_verified(
        prot_a["coords"], prot_b["coords"], aligned_pairs, res.u, res.t, float(res.rmsd)
    )

    diff = coords_a_sup[:, None, :] - prot_b["coords"][None, :, :]
    dist_matrix = np.sqrt(np.sum(diff ** 2, axis=-1))
    struct_sim_matrix = 1.0 / (1.0 + (dist_matrix / 5.0) ** 2)

    struct_ident_pct = 0.0
    if aligned_pairs:
        matches = sum(1 for i, j in aligned_pairs if prot_a["seq"][i] == prot_b["seq"][j])
        struct_ident_pct = 100.0 * matches / len(aligned_pairs)

    la, lb = len(prot_a["seq"]), len(prot_b["seq"])
    aligned_dist_1d = np.full(la, np.nan, dtype=float)
    aligned_pair_b = np.full(la, -1, dtype=int)
    aligned_dist_1d_b = np.full(lb, np.nan, dtype=float)
    aligned_pair_a = np.full(lb, -1, dtype=int)
    for i, j in aligned_pairs:
        d = dist_matrix[i, j]
        aligned_dist_1d[i] = d
        aligned_pair_b[i] = j
        aligned_dist_1d_b[j] = d
        aligned_pair_a[j] = i
    nearest_dist_1d = np.min(dist_matrix, axis=1)
    nearest_dist_1d_b = np.min(dist_matrix, axis=0)

    region_stats = None
    if highlight_regions_a:
        reg_indices_a = [i for i, rn in enumerate(prot_a["resnums"]) if int(rn) in highlight_regions_a]
        if reg_indices_a:
            reg_aligned = [(i, j) for i, j in aligned_pairs if int(prot_a["resnums"][i]) in highlight_regions_a]
            reg_nearest = nearest_dist_1d[reg_indices_a]
            if reg_aligned:
                reg_dists = np.array([dist_matrix[i, j] for i, j in reg_aligned])
                reg_rmsd = float(np.sqrt(np.mean(reg_dists ** 2)))
                frac_3a = 100.0 * float(np.mean(reg_dists <= 3.0))
                frac_5a = 100.0 * float(np.mean(reg_dists <= 5.0))
            else:
                reg_rmsd, frac_3a, frac_5a = np.nan, 0.0, 0.0

            region_stats = {
                "region_total_res": len(reg_indices_a),
                "region_aligned_res": len(reg_aligned),
                "region_rmsd_A": reg_rmsd,
                "region_within_3A_pct": frac_3a,
                "region_within_5A_pct": frac_5a,
                "region_mean_nearest_A": float(np.mean(reg_nearest)),
            }

    return {
        "tm_norm_a": float(res.tm_norm_chain1),
        "tm_norm_b": float(res.tm_norm_chain2),
        "tm_max": float(max(res.tm_norm_chain1, res.tm_norm_chain2)),
        "rmsd_A": float(res.rmsd),
        "aligned_len": len(aligned_pairs),
        "struct_seq_identity_pct": struct_ident_pct,
        "aligned_pairs": aligned_pairs,
        "coords_a_sup": coords_a_sup,
        "rot_matrix": rot_matrix,
        "trans_vec": trans_vec,
        "dist_matrix": dist_matrix,
        "struct_sim_matrix": struct_sim_matrix,
        "aligned_dist_1d": aligned_dist_1d,
        "aligned_pair_b": aligned_pair_b,
        "nearest_dist_1d": nearest_dist_1d,
        "aligned_dist_1d_b": aligned_dist_1d_b,
        "aligned_pair_a": aligned_pair_a,
        "nearest_dist_1d_b": nearest_dist_1d_b,
        "region_stats": region_stats,
    }
