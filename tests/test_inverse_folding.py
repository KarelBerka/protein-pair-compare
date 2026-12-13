"""Offline tests for the opt-in ESM-IF1 3D backbone inverse folding layer."""

from __future__ import annotations

import builtins
import sys

import numpy as np
import pytest

from protein_pair_compare.inverse_folding import (
    ESM_IF1_MODEL_NAME,
    clear_esm_if1_caches,
    compute_inverse_folding_layer,
    extract_backbone_n_ca_c,
    get_esm_if1_model,
    is_esm_if1_available,
)
from protein_pair_compare.sequence import compute_sequence_layer
from protein_pair_compare.structure_align import compute_structure_layer
from protein_pair_compare.structures import load_protein


def test_extract_backbone_n_ca_c_full_atom_and_ca_only(helix_pair_pdbs, ca_only_pdb):
    path_a, _ = helix_pair_pdbs
    prot_full = load_protein(str(path_a))
    coords_full, n_complete = extract_backbone_n_ca_c(prot_full)
    assert coords_full.shape == (len(prot_full["seq"]), 3, 3)
    assert coords_full.dtype == np.float32
    assert n_complete == len(prot_full["seq"])
    assert np.all(np.isfinite(coords_full))

    prot_ca = load_protein(str(ca_only_pdb))
    coords_ca, n_ca_complete = extract_backbone_n_ca_c(prot_ca)
    assert coords_ca.shape == (len(prot_ca["seq"]), 3, 3)
    assert n_ca_complete == 0
    assert np.all(np.isfinite(coords_ca[:, 1, :]))
    assert np.all(np.isnan(coords_ca[:, 0, :]))


def test_esm_if1_missing_deps_error(monkeypatch: pytest.MonkeyPatch):
    clear_esm_if1_caches()
    monkeypatch.delitem(sys.modules, "esm", raising=False)
    real_import = builtins.__import__

    def _blocked_import(name, *args, **kwargs):
        if name == "esm" or name.startswith("esm."):
            raise ImportError("No module named 'esm'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", _blocked_import)
    assert is_esm_if1_available() is False
    with pytest.raises(ImportError, match="inverse-folding"):
        get_esm_if1_model()


def test_compute_inverse_folding_layer_offline_mock(helix_pair_pdbs, mock_esm_if1_env):
    assert is_esm_if1_available() is True
    path_a, path_b = helix_pair_pdbs
    prot_a = load_protein(str(path_a))
    prot_b = load_protein(str(path_b))
    seq_res = compute_sequence_layer(prot_a["seq"], prot_b["seq"])
    struct_res = compute_structure_layer(prot_a, prot_b)

    if1 = compute_inverse_folding_layer(
        prot_a,
        prot_b,
        struct_res,
        seq_res=seq_res,
        highlight_regions_a={5, 6, 7, 8, 9, 10},
        regions_label="Core helix",
    )
    assert if1["model_name"] == ESM_IF1_MODEL_NAME
    assert if1["backbone_complete_a"] == len(prot_a["seq"])
    assert np.isfinite(if1["ll_native_a"])
    assert np.isfinite(if1["delta_ll_b_on_a"])
    assert np.isfinite(if1["delta_ll_a_on_b"])
    assert -1.0 <= if1["encoder_global_cosine"] <= 1.01
    assert if1["encoder_global_cosine"] > 0.90  # same alpha-helix geometry!
    assert if1["n_substituted"] >= 2  # helix_pair_pdbs has 2 mutations (L->A, E->D)
    assert len(if1["if1_dllr_1d"]) == len(prot_a["seq"])
    assert len(if1["if1_entropy_1d"]) == len(prot_a["seq"])
    assert not if1["destabilizing_df"].empty
    assert "ESM-IF1 ΔLLR" in if1["destabilizing_df"].columns
