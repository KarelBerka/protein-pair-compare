"""Offline unit tests for the pure-NumPy 0p (zerop) C-alpha structural alignment module."""

from __future__ import annotations

import numpy as np

from protein_pair_compare.structures import load_protein
from protein_pair_compare.zerop import (
    ZEROP_DIM,
    compute_aln_lddt,
    compute_path_tm_and_rmsd,
    compute_zerop_layer,
    featurize_ca_reflect,
    gotoh_affine_sw_0p,
    lookup_zerop_crc_threshold,
    lookup_zerop_sva,
    polymer_null_moments,
)


def test_featurize_ca_reflect_shape_unit_norm_and_rigid_invariance(helix_pair_pdbs):
    path_a, _ = helix_pair_pdbs
    prot_a = load_protein(str(path_a))
    coords = prot_a["coords"]

    feat = featurize_ca_reflect(coords)
    assert feat.shape == (len(coords), ZEROP_DIM)
    assert feat.dtype == np.float32
    # Interior residues (1..L-2) have unit L2 norm; terminal residues are zero
    norms = np.linalg.norm(feat[1:-1], axis=1)
    assert np.allclose(norms, 1.0, atol=1e-4)
    assert np.allclose(feat[0], 0.0)
    assert np.allclose(feat[-1], 0.0)

    # Rigid 3D rotation + translation invariance
    theta = np.deg2rad(127.0)
    rot = np.array([
        [np.cos(theta), -np.sin(theta), 0.0],
        [np.sin(theta), np.cos(theta), 0.0],
        [0.0, 0.0, 1.0],
    ])
    coords_rot = coords @ rot.T + np.array([-42.0, 19.3, 8.1])
    feat_rot = featurize_ca_reflect(coords_rot)
    assert np.allclose(feat, feat_rot, atol=1e-4)

    # Short chain graceful fallback
    short_feat = featurize_ca_reflect(coords[:2])
    assert short_feat.shape == (2, ZEROP_DIM)
    assert np.allclose(short_feat, 0.0)


def test_polymer_null_moments_and_gotoh_sw():
    mu, sd = polymer_null_moments(120)
    assert mu.shape == (10,) and sd.shape == (10,)
    assert np.all(sd > 0)

    score_mat = np.full((10, 10), -10.0, dtype=np.float32)
    for k in range(10):
        score_mat[k, k] = 35.0
    best, pairs = gotoh_affine_sw_0p(score_mat, need_path=True)
    assert best == 350.0
    assert pairs == [(k, k) for k in range(10)]


def test_sva_lookup_monotonicity_and_crc_thresholds():
    lo = lookup_zerop_sva(10.0, aa_weight=1.4)
    mid = lookup_zerop_sva(400.0, aa_weight=1.4)
    hi = lookup_zerop_sva(3000.0, aa_weight=1.4)

    for lvl in ("fam", "sfam", "fold"):
        assert 0.0 <= lo[f"{lvl}_p_low"] <= lo[f"{lvl}_p"] <= lo[f"{lvl}_p_high"] <= 1.0
        assert lo[f"{lvl}_p"] <= mid[f"{lvl}_p"] <= hi[f"{lvl}_p"]
    # Hierarchy consistency: P(fam) <= P(sfam) <= P(fold)
    assert mid["fam_p"] <= mid["sfam_p"] <= mid["fold_p"]
    assert hi["fold_p"] > 0.99

    # Pure C-alpha (aa_weight=0.0) SVA table also loads cleanly
    hi_ca = lookup_zerop_sva(3000.0, aa_weight=0.0)
    assert hi_ca["table"] == "scope_aa00"
    assert hi_ca["fold_p"] > 0.99

    # Stage-2 CRC lookup
    crc = lookup_zerop_crc_threshold(0.10, level="sfam_excl", aa_weight=1.4)
    assert crc is not None
    assert crc["table"] == "scope_aa14"
    assert crc["threshold"] > 50.0
    assert crc["crc_upper"] <= 0.10


def test_compute_zerop_layer_end_to_end_and_ca_only(helix_pair_pdbs, ca_only_pdb):
    path_a, path_b = helix_pair_pdbs
    prot_a = load_protein(str(path_a))
    prot_b = load_protein(str(path_b))

    zp = compute_zerop_layer(prot_a, prot_b, aa_weight=1.4, crc_alpha=0.10)
    assert zp["aln_len"] >= 20
    assert zp["lddt"] > 0.85
    assert zp["tm_path"] > 0.80
    assert zp["rmsd_path_A"] < 0.5
    assert zp["swrev3d"] > 200.0
    assert zp["passes_crc_sfam"] is True
    assert zp["cos_matrix"].shape == (len(prot_a["seq"]), len(prot_b["seq"]))
    assert zp["sva"]["fold_p"] > 0.50

    # Pure C-alpha mode (aa_weight=0.0)
    zp_ca = compute_zerop_layer(prot_a, prot_b, aa_weight=0.0, crc_alpha=0.10)
    assert zp_ca["sva"]["table"] == "scope_aa00"
    assert zp_ca["lddt"] > 0.80
    assert zp_ca["swrev3d"] > 100.0

    # Works seamlessly on CA-only PDB with no sidechains or N/C atoms
    prot_ca = load_protein(str(ca_only_pdb))
    zp_self = compute_zerop_layer(prot_ca, prot_ca, aa_weight=0.0)
    assert zp_self["lddt"] > 0.90
    assert zp_self["tm_path"] > 0.99
    assert compute_aln_lddt(zp_self["pairs"], prot_ca["coords"], prot_ca["coords"]) > 0.90
    tm_p, rmsd_p = compute_path_tm_and_rmsd(zp_self["pairs"], prot_ca["coords"], prot_ca["coords"])
    assert tm_p > 0.99 and rmsd_p < 1e-3
