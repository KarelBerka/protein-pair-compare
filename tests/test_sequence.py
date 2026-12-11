"""Tests for Layer 1 sequence alignment, vectorized BLOSUM62, and opt-in FAO/WHO allergenicity rules."""

from __future__ import annotations

import numpy as np

from protein_pair_compare.sequence import (
    blosum_score,
    build_blosum_matrix,
    compute_sequence_layer,
    fao_who_80aa_check,
    longest_exact_kmer,
)


def test_vectorized_blosum_matrix_matches_scalar():
    seq_a = "ACDEFGHIKLMNPQRSTVWYX"
    seq_b = "MKVLWAALLVTFLAGCQAKVE"
    mat = build_blosum_matrix(seq_a, seq_b)
    assert mat.shape == (len(seq_a), len(seq_b))
    for i, a in enumerate(seq_a):
        for j, b in enumerate(seq_b):
            assert mat[i, j] == blosum_score(a, b)


def test_allergenicity_is_opt_in_by_default():
    res_default = compute_sequence_layer("ACDEFGHIKLMNP", "ACDEFGHIKLMNP")
    assert res_default["include_allergenicity"] is False
    assert res_default["fao_80"] is None
    assert res_default["kmers"] is None

    res_all = compute_sequence_layer("ACDEFGHIKLMNP", "ACDEFGHIKLMNP", include_allergenicity=True)
    assert res_all["include_allergenicity"] is True
    assert res_all["fao_80"] is not None
    assert res_all["kmers"]["longest_exact_len"] == 13
    assert res_all["kmers"]["exact_6aa_count"] == 8
    assert res_all["kmers"]["exact_8aa_count"] == 6


def test_zero_match_local_alignment_no_index_error():
    res = compute_sequence_layer("WWWWWWWWWWWW", "GGGGGGGGGGGG", include_allergenicity=True)
    assert res["local_pairs"] == []
    assert res["local_span_a"] is None
    assert res["local_span_b"] is None
    assert res["fao_80"]["max_80aa_identity_pct"] == 0.0
    assert res["kmers"]["longest_exact_len"] == 0


def test_fao_who_gap_inclusive_denominator_and_symmetry():
    s_a = "LIVTQTMKGLDIQKVAGTWYSLAMAASDISLLDAQSAPLRVYVEELKPTPEGDLEILLQKWENGECAQKKIIAEKTKIPA"
    # 15-residue insertion inside B causes gapped alignment length = 95 (> 80)
    s_b = s_a[:32] + "GGGGGGGGGGGGGGG" + s_a[32:]
    fao = fao_who_80aa_check(s_a, s_b)
    assert fao["best_aln_len"] >= 90
    # Matches=80 divided by gapped length 95 = 84.2%, NOT 80/80 = 100%
    assert 80.0 < fao["a_to_b_pct"] < 90.0
    assert fao["fao_who_80aa_positive"] is True


def test_longest_exact_kmer_uses_actual_resnums():
    resnums_a = np.arange(100, 112)
    resnums_b = np.arange(-5, 7)
    km = longest_exact_kmer("AAKIIAEKTTGG", "CCKIIAEKDDDD", resnums_a=resnums_a, resnums_b=resnums_b)
    assert km["longest_exact_len"] == 6
    assert km["longest_exact_seq"] == "KIIAEK"
    assert km["longest_pos_a"] == 102
    assert km["longest_pos_b"] == -3
    assert len(km["exact_runs_6plus"]) == 1
