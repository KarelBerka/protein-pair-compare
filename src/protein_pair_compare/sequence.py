"""Layer 1: Pairwise sequence alignment (BLOSUM62) and optional FAO/WHO allergenicity rules."""

from __future__ import annotations

from typing import Any

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices

BLOSUM62 = substitution_matrices.load("BLOSUM62")

# Vectorized BLOSUM62 lookup table for fast L_A x L_B matrix construction
_B62_ALPHABET = list(BLOSUM62.alphabet)
_B62_LOOKUP = np.full(128, _B62_ALPHABET.index("X"), dtype=np.int32)
for _idx_ch, _ch in enumerate(_B62_ALPHABET):
    if len(_ch) == 1 and ord(_ch) < 128:
        _B62_LOOKUP[ord(_ch)] = _idx_ch
_B62_ARRAY = np.array(BLOSUM62, dtype=np.float32)


def blosum_score(aa1: str, aa2: str) -> float:
    """Return BLOSUM62 substitution score for two amino acids (fallback to X)."""
    a = aa1 if aa1 in BLOSUM62.alphabet else "X"
    b = aa2 if aa2 in BLOSUM62.alphabet else "X"
    return float(BLOSUM62[a, b])


def build_blosum_matrix(seq_a: str, seq_b: str) -> np.ndarray:
    """Build the pairwise BLOSUM62 substitution matrix (L_A x L_B) using vectorized indexing."""
    idx_a = _B62_LOOKUP[np.frombuffer(seq_a.encode("ascii", "replace"), dtype=np.uint8) & 0x7F]
    idx_b = _B62_LOOKUP[np.frombuffer(seq_b.encode("ascii", "replace"), dtype=np.uint8) & 0x7F]
    return _B62_ARRAY[np.ix_(idx_a, idx_b)].astype(float)


def _extract_aligned_pairs(alignment: Any) -> list[tuple[int, int]]:
    if alignment is None:
        return []
    blocks_a, blocks_b = alignment.aligned
    pairs: list[tuple[int, int]] = []
    for (s_a, e_a), (s_b, _e_b) in zip(blocks_a, blocks_b, strict=True):
        for offset in range(e_a - s_a):
            pairs.append((int(s_a + offset), int(s_b + offset)))
    return pairs


def _safe_best_alignment(aligner: PairwiseAligner, seq1: str, seq2: str) -> Any:
    """Safely return the top alignment or None when a local alignment has no positive-scoring match."""
    alns = aligner.align(seq1, seq2)
    if len(alns) == 0:
        return None
    return alns[0]


def _fao_who_directional(query_seq: str, target_seq: str, win_len: int = 80) -> dict[str, Any]:
    """One-way FAO/WHO / Codex Alimentarius 80-AA sliding window: matches / max(80, gapped alignment length)."""
    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.substitution_matrix = BLOSUM62
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    if len(query_seq) <= win_len:
        windows = [(0, query_seq)]
    else:
        windows = [(start, query_seq[start : start + win_len]) for start in range(len(query_seq) - win_len + 1)]

    best: dict[str, Any] = {
        "pct": 0.0,
        "matches": 0,
        "aln_len": win_len,
        "q_start_idx": 0,
        "q_end_idx": max(0, min(len(query_seq), win_len) - 1),
        "t_span_idx": None,
    }

    for start, subseq in windows:
        aln = _safe_best_alignment(aligner, subseq, target_seq)
        if aln is None:
            continue
        pairs = _extract_aligned_pairs(aln)
        if not pairs:
            continue
        matches = sum(1 for i, j in pairs if subseq[i] == target_seq[j])
        denom = max(win_len, int(aln.length))
        pct = 100.0 * matches / denom
        if pct > best["pct"]:
            best = {
                "pct": pct,
                "matches": matches,
                "aln_len": int(aln.length),
                "q_start_idx": start,
                "q_end_idx": start + len(subseq) - 1,
                "t_span_idx": (pairs[0][1], pairs[-1][1]),
            }
    return best


def fao_who_80aa_check(
    seq_a: str,
    seq_b: str,
    resnums_a: np.ndarray | None = None,
    resnums_b: np.ndarray | None = None,
) -> dict[str, Any]:
    """Symmetric FAO/WHO (2001/2003) check: sliding 80-AA window in both directions (A->B and B->A), >= 35%."""
    ab = _fao_who_directional(seq_a, seq_b, win_len=80)
    ba = _fao_who_directional(seq_b, seq_a, win_len=80)

    def _rn(resnums: np.ndarray | None, idx: int) -> int:
        return int(resnums[idx]) if resnums is not None else int(idx + 1)

    if ab["pct"] >= ba["pct"]:
        direction = "A→B"
        best_pct = ab["pct"]
        best_matches = ab["matches"]
        best_aln_len = ab["aln_len"]
        win_idx_a = (ab["q_start_idx"], ab["q_end_idx"])
        win_span_a = (_rn(resnums_a, ab["q_start_idx"]), _rn(resnums_a, ab["q_end_idx"]))
        win_span_b = (
            (_rn(resnums_b, ab["t_span_idx"][0]), _rn(resnums_b, ab["t_span_idx"][1]))
            if ab["t_span_idx"] is not None
            else None
        )
    else:
        direction = "B→A"
        best_pct = ba["pct"]
        best_matches = ba["matches"]
        best_aln_len = ba["aln_len"]
        win_idx_a = ba["t_span_idx"] if ba["t_span_idx"] is not None else (0, max(0, min(len(seq_a), 80) - 1))
        win_span_a = (
            (_rn(resnums_a, ba["t_span_idx"][0]), _rn(resnums_a, ba["t_span_idx"][1]))
            if ba["t_span_idx"] is not None
            else None
        )
        win_span_b = (_rn(resnums_b, ba["q_start_idx"]), _rn(resnums_b, ba["q_end_idx"]))

    return {
        "max_80aa_identity_pct": best_pct,
        "a_to_b_pct": ab["pct"],
        "b_to_a_pct": ba["pct"],
        "direction": direction,
        "best_matches": best_matches,
        "best_aln_len": best_aln_len,
        "best_window_start_a": win_span_a[0] if win_span_a else 1,
        "best_window_span_a": win_span_a,
        "best_window_span_b": win_span_b,
        "best_window_idx_a": win_idx_a,
        "fao_who_80aa_positive": best_pct >= 35.0,
    }


def longest_exact_kmer(
    seq_a: str,
    seq_b: str,
    resnums_a: np.ndarray | None = None,
    resnums_b: np.ndarray | None = None,
) -> dict[str, Any]:
    """Find the longest identical contiguous segment and all maximal exact matches of length >= 6 AA and >= 8 AA."""
    la, lb = len(seq_a), len(seq_b)
    dp = np.zeros((la + 1, lb + 1), dtype=np.int32)
    max_len = 0
    max_end_a = 0
    max_end_b = 0

    for i in range(1, la + 1):
        ch_a = seq_a[i - 1]
        for j in range(1, lb + 1):
            if ch_a == seq_b[j - 1]:
                val = dp[i - 1, j - 1] + 1
                dp[i, j] = val
                if val > max_len:
                    max_len = int(val)
                    max_end_a = i
                    max_end_b = j

    def _rn(resnums: np.ndarray | None, idx: int) -> int:
        return int(resnums[idx]) if resnums is not None else int(idx + 1)

    exact_runs_6: list[dict[str, Any]] = []
    for i in range(1, la + 1):
        for j in range(1, lb + 1):
            run_len = int(dp[i, j])
            if run_len >= 6:
                is_maximal = (i == la) or (j == lb) or (dp[i + 1, j + 1] == 0)
                if is_maximal:
                    sa_idx = i - run_len
                    sb_idx = j - run_len
                    exact_runs_6.append({
                        "idx_a_start": sa_idx,
                        "idx_a_end": i - 1,
                        "idx_b_start": sb_idx,
                        "idx_b_end": j - 1,
                        "pos_a": _rn(resnums_a, sa_idx),
                        "pos_a_end": _rn(resnums_a, i - 1),
                        "pos_b": _rn(resnums_b, sb_idx),
                        "pos_b_end": _rn(resnums_b, j - 1),
                        "length": run_len,
                        "peptide": seq_a[sa_idx:i],
                    })
    exact_runs_6.sort(key=lambda d: (-d["length"], d["idx_a_start"]))

    count_6 = sum(max(0, r["length"] - 6 + 1) for r in exact_runs_6)
    count_8 = sum(max(0, r["length"] - 8 + 1) for r in exact_runs_6)

    return {
        "longest_exact_len": max_len,
        "longest_exact_seq": seq_a[max_end_a - max_len : max_end_a] if max_len > 0 else "",
        "longest_pos_a": _rn(resnums_a, max_end_a - max_len) if max_len > 0 else None,
        "longest_pos_b": _rn(resnums_b, max_end_b - max_len) if max_len > 0 else None,
        "exact_6aa_count": count_6,
        "exact_8aa_count": count_8,
        "exact_runs_6plus": exact_runs_6,
        "exact_6aa_examples": exact_runs_6[:5],
    }


def compute_sequence_layer(
    seq_a: str,
    seq_b: str,
    resnums_a: np.ndarray | None = None,
    resnums_b: np.ndarray | None = None,
    include_allergenicity: bool = False,
) -> dict[str, Any]:
    """Compute global & local sequence similarity, per-residue identity profile, and optional FAO/WHO rules."""
    global_aligner = PairwiseAligner()
    global_aligner.mode = "global"
    global_aligner.substitution_matrix = BLOSUM62
    global_aligner.open_gap_score = -10.0
    global_aligner.extend_gap_score = -0.5

    local_aligner = PairwiseAligner()
    local_aligner.mode = "local"
    local_aligner.substitution_matrix = BLOSUM62
    local_aligner.open_gap_score = -10.0
    local_aligner.extend_gap_score = -0.5

    def _rn(resnums: np.ndarray | None, idx: int) -> int:
        return int(resnums[idx]) if resnums is not None else int(idx + 1)

    g_aln = _safe_best_alignment(global_aligner, seq_a, seq_b)
    g_pairs = _extract_aligned_pairs(g_aln)
    g_ident_count = sum(1 for i, j in g_pairs if seq_a[i] == seq_b[j])
    g_pos_count = sum(1 for i, j in g_pairs if blosum_score(seq_a[i], seq_b[j]) > 0)
    g_aln_len = max(int(g_aln.length) if g_aln is not None else 0, len(g_pairs), 1)
    min_len = min(len(seq_a), len(seq_b))

    l_aln = _safe_best_alignment(local_aligner, seq_a, seq_b)
    l_pairs = _extract_aligned_pairs(l_aln)
    l_ident_count = sum(1 for i, j in l_pairs if seq_a[i] == seq_b[j])
    l_pos_count = sum(1 for i, j in l_pairs if blosum_score(seq_a[i], seq_b[j]) > 0)
    l_aln_len = max(int(l_aln.length) if l_aln is not None else 0, len(l_pairs), 1)

    seq_matrix = build_blosum_matrix(seq_a, seq_b)
    fao_80 = (
        fao_who_80aa_check(seq_a, seq_b, resnums_a=resnums_a, resnums_b=resnums_b)
        if include_allergenicity
        else None
    )
    kmers = (
        longest_exact_kmer(seq_a, seq_b, resnums_a=resnums_a, resnums_b=resnums_b)
        if include_allergenicity
        else None
    )

    la, lb = len(seq_a), len(seq_b)
    global_pair_b = np.full(la, -1, dtype=int)
    global_ident_flag = np.zeros(la, dtype=float)
    global_blosum_1d = np.full(la, np.nan, dtype=float)
    global_pair_a = np.full(lb, -1, dtype=int)
    global_ident_flag_b = np.zeros(lb, dtype=float)
    global_blosum_1d_b = np.full(lb, np.nan, dtype=float)
    for i, j in g_pairs:
        global_pair_b[i] = j
        global_ident_flag[i] = 1.0 if seq_a[i] == seq_b[j] else 0.0
        global_blosum_1d[i] = seq_matrix[i, j]
        global_pair_a[j] = i
        global_ident_flag_b[j] = 1.0 if seq_a[i] == seq_b[j] else 0.0
        global_blosum_1d_b[j] = seq_matrix[i, j]

    local_pair_b = np.full(la, -1, dtype=int)
    local_blosum_1d = np.full(la, np.nan, dtype=float)
    local_pair_a = np.full(lb, -1, dtype=int)
    local_blosum_1d_b = np.full(lb, np.nan, dtype=float)
    for i, j in l_pairs:
        local_pair_b[i] = j
        local_blosum_1d[i] = seq_matrix[i, j]
        local_pair_a[j] = i
        local_blosum_1d_b[j] = seq_matrix[i, j]

    half_w = 5
    local_win_ident_1d = np.zeros(la, dtype=float)
    for i in range(la):
        lo = max(0, i - half_w)
        hi = min(la, i + half_w + 1)
        local_win_ident_1d[i] = 100.0 * float(np.mean(global_ident_flag[lo:hi]))

    local_win_ident_1d_b = np.zeros(lb, dtype=float)
    for j in range(lb):
        lo = max(0, j - half_w)
        hi = min(lb, j + half_w + 1)
        local_win_ident_1d_b[j] = 100.0 * float(np.mean(global_ident_flag_b[lo:hi]))

    return {
        "include_allergenicity": include_allergenicity,
        "global_score": float(g_aln.score) if g_aln is not None else 0.0,
        "global_identity_minlen_pct": 100.0 * g_ident_count / max(min_len, 1),
        "global_identity_aln_pct": 100.0 * g_ident_count / g_aln_len,
        "global_similarity_pct": 100.0 * g_pos_count / g_aln_len,
        "global_pairs": g_pairs,
        "global_pair_b": global_pair_b,
        "global_blosum_1d": global_blosum_1d,
        "global_pair_a": global_pair_a,
        "global_blosum_1d_b": global_blosum_1d_b,
        "local_score": float(l_aln.score) if l_aln is not None else 0.0,
        "local_identity_pct": (100.0 * l_ident_count / l_aln_len) if l_pairs else 0.0,
        "local_similarity_pct": (100.0 * l_pos_count / l_aln_len) if l_pairs else 0.0,
        "local_span_a": (_rn(resnums_a, l_pairs[0][0]), _rn(resnums_a, l_pairs[-1][0])) if l_pairs else None,
        "local_span_b": (_rn(resnums_b, l_pairs[0][1]), _rn(resnums_b, l_pairs[-1][1])) if l_pairs else None,
        "local_pairs": l_pairs,
        "local_pair_b": local_pair_b,
        "local_blosum_1d": local_blosum_1d,
        "local_win_ident_1d": local_win_ident_1d,
        "local_pair_a": local_pair_a,
        "local_blosum_1d_b": local_blosum_1d_b,
        "local_win_ident_1d_b": local_win_ident_1d_b,
        "seq_matrix": seq_matrix,
        "fao_80": fao_80,
        "kmers": kmers,
    }
