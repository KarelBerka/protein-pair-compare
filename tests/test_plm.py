"""Tests for Layer 3 optional pLM embeddings, >1022 AA windowing, caching, EBA Z-score, and fast SW."""

from __future__ import annotations

import builtins

import numpy as np
import pytest

from protein_pair_compare.plm import (
    PLM_MODEL_REVISIONS,
    clear_plm_caches,
    compute_eba_matrix,
    compute_plm_layer,
    detect_plm_family,
    extract_per_residue_embeddings,
    extract_per_residue_embeddings_with_logits,
    get_plm_model,
    local_plm_alignment,
    resolve_plm_model,
)
from protein_pair_compare.sequence import compute_sequence_layer
from protein_pair_compare.structure_align import compute_structure_layer
from protein_pair_compare.structures import load_protein


def _sw_naive(score_matrix: np.ndarray, gap_penalty: float = 1.0, score_shift: float = 0.5):
    la, lb = score_matrix.shape
    H = np.zeros((la + 1, lb + 1), dtype=np.float64)
    trace = np.zeros((la + 1, lb + 1), dtype=np.int8)
    best_score = 0.0
    best_pos = (0, 0)
    for i in range(1, la + 1):
        for j in range(1, lb + 1):
            s_diag = H[i - 1, j - 1] + (float(score_matrix[i - 1, j - 1]) - score_shift)
            s_up = H[i - 1, j] - gap_penalty
            s_left = H[i, j - 1] - gap_penalty
            val = max(0.0, s_diag, s_up, s_left)
            H[i, j] = val
            if val == 0.0:
                trace[i, j] = 0
            elif val == s_diag:
                trace[i, j] = 1
            elif val == s_up:
                trace[i, j] = 2
            else:
                trace[i, j] = 3
            if val > best_score:
                best_score = val
                best_pos = (i, j)
    pairs = []
    i, j = best_pos
    while i > 0 and j > 0 and trace[i, j] != 0:
        mv = trace[i, j]
        if mv == 1:
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif mv == 2:
            i -= 1
        else:
            j -= 1
    pairs.reverse()
    return best_score, pairs


def test_vectorized_smith_waterman_exact_equivalence():
    rng = np.random.default_rng(7)
    mat = rng.normal(0.2, 1.5, size=(65, 72))
    res = local_plm_alignment(mat, gap_penalty=1.0, score_shift=0.5)
    naive_score, naive_pairs = _sw_naive(mat, gap_penalty=1.0, score_shift=0.5)
    assert np.isclose(res["raw_score"], naive_score)
    assert res["pairs"] == naive_pairs


def test_eba_matrix_zero_mean_property():
    rng = np.random.default_rng(11)
    cos = rng.uniform(0.5, 1.0, size=(30, 35))
    eba = compute_eba_matrix(cos)
    assert eba.shape == cos.shape
    assert abs(float(np.mean(eba))) < 1e-6


def test_missing_plm_deps_raises_helpful_error(monkeypatch):
    clear_plm_caches()
    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name in {"torch", "transformers"}:
            raise ImportError(f"No module named '{name}'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)
    with pytest.raises(ImportError, match="protein-pair-compare\\[plm\\]"):
        get_plm_model("facebook/esm2_t12_35M_UR50D")


def test_windowed_embeddings_over_1022_aa_and_caching(mock_esm_env):
    long_seq = ("ACDEFGHIKLMNPQRSTVWY" * 65)[:1250]
    emb1, pool1 = extract_per_residue_embeddings(long_seq, "mock-esm")
    calls_after_first = mock_esm_env["calls"]
    emb2, pool2 = extract_per_residue_embeddings(long_seq, "mock-esm")

    assert emb1.shape == (1250, 64)
    assert pool1.shape == (64,)
    assert np.allclose(np.linalg.norm(emb1, axis=1), 1.0, atol=1e-5)
    assert calls_after_first >= 2
    assert mock_esm_env["calls"] == calls_after_first  # served from _EMB_CACHE
    assert np.array_equal(emb1, emb2)
    assert np.array_equal(pool1, pool2)


def test_compute_plm_layer_end_to_end(helix_pair_pdbs, mock_esm_env):
    path_a, path_b = helix_pair_pdbs
    prot_a = load_protein(str(path_a))
    prot_b = load_protein(str(path_b))
    st = compute_structure_layer(prot_a, prot_b)

    plm = compute_plm_layer(
        prot_a,
        prot_b,
        st,
        model_name="mock-esm",
        motif_window=8,
        highlight_regions_a={5, 6, 7, 8},
        regions_label="Active Site",
    )
    assert plm["eba_matrix"].shape == (len(prot_a["seq"]), len(prot_b["seq"]))
    assert plm["plm_aln_len"] > 10
    assert len(plm["motifs_records"]) >= 1
    assert "Overlap (Active Site)" in plm["motifs_df"].columns
    assert plm["zero_shot"] is not None
    zs = plm["zero_shot"]
    assert zs["mode"] == "wt-marginal"
    assert zs["n_substituted"] >= 1
    assert np.all((zs["entropy_1d"] >= 0.0) & (zs["entropy_1d"] <= np.log2(20) + 1e-4))
    assert not zs["disruptive_df"].empty


def test_plm_model_aliases_and_family_detection():
    assert resolve_plm_model("esm2-150m") == "facebook/esm2_t30_150M_UR50D"
    assert resolve_plm_model("esmc-300m") == "Synthyra/ESMplusplus_small"
    assert resolve_plm_model("prostt5") == "Rostlab/ProstT5"
    assert resolve_plm_model("custom/org-model") == "custom/org-model"

    assert detect_plm_family("facebook/esm2_t30_150M_UR50D") == "esm2"
    assert detect_plm_family("Synthyra/ESMplusplus_small") == "esmc"
    assert detect_plm_family("biohub/ESMC-300M") == "esmc"
    assert detect_plm_family("Rostlab/ProstT5") == "prostt5"


def test_multi_backbone_esmc_and_prostt5_and_zero_shot_modes(helix_pair_pdbs, mock_esm_env):
    path_a, path_b = helix_pair_pdbs
    prot_a = load_protein(str(path_a))
    prot_b = load_protein(str(path_b))
    seq_res = compute_sequence_layer(prot_a["seq"], prot_b["seq"], prot_a["resnums"], prot_b["resnums"])
    st = compute_structure_layer(prot_a, prot_b)

    # ESM-C with masked-marginal ΔLLR (uses trust_remote_code=True + batched masking)
    plm_esmc = compute_plm_layer(
        prot_a, prot_b, st, model_name="esmc-300m", seq_res=seq_res, zs_mode="masked-marginal"
    )
    assert plm_esmc["model_family"] == "esmc"
    assert plm_esmc["model_name"] == "Synthyra/ESMplusplus_small"
    assert any(
        kind == "mlm"
        and "ESMplusplus_small" in name
        and kwargs.get("trust_remote_code") is True
        and kwargs.get("revision") == PLM_MODEL_REVISIONS["Synthyra/ESMplusplus_small"]
        for kind, name, kwargs in mock_esm_env["loaded_models"]
    )
    # Unpinned custom ESM-C repo must refuse execution unless trust_remote_code=True
    clear_plm_caches()
    with pytest.raises(ValueError, match="unpinned remote code"):
        get_plm_model("custom/my-esmc-model")
    with pytest.raises(ValueError, match="trust_remote_code=False"):
        get_plm_model("esmc-300m", trust_remote_code=False)
    assert plm_esmc["zero_shot"] is not None
    assert plm_esmc["zero_shot"]["mode"] == "masked-marginal"
    # Identical aligned sites must score exactly 0.0
    dllr = plm_esmc["zero_shot"]["dllr_1d"]
    assert np.any(dllr == 0.0)

    # Zero-shot explicitly disabled
    plm_off = compute_plm_layer(prot_a, prot_b, st, model_name="esmc-300m", seq_res=seq_res, zs_mode="off")
    assert plm_off["zero_shot"] is None

    # ProstT5 encoder-only (<AA2fold> prefix, 1024-dim embeddings, no MLM logits -> zero_shot is None)
    emb_p5, pool_p5, lp_p5 = extract_per_residue_embeddings_with_logits(prot_a["seq"], "prostt5")
    assert emb_p5.shape == (len(prot_a["seq"]), 1024)
    assert pool_p5.shape == (1024,)
    assert lp_p5 is None
    plm_p5 = compute_plm_layer(prot_a, prot_b, st, model_name="prostt5", seq_res=seq_res, zs_mode="wt-marginal")
    assert plm_p5["model_family"] == "prostt5"
    assert plm_p5["zero_shot"] is None
