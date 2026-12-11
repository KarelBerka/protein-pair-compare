"""Layer 3: Optional Protein Language Model (ESM-2) embeddings, EBA Z-score, and local alignment."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

DEFAULT_PLM_MODEL = "facebook/esm2_t30_150M_UR50D"

_PLM_CACHE: dict[str, tuple[Any, Any, str]] = {}
_EMB_CACHE: dict[tuple[str, str], tuple[np.ndarray, np.ndarray]] = {}


def is_plm_available() -> bool:
    """Return True if optional PyTorch and Transformers packages are installed."""
    try:
        import torch  # noqa: F401
        import transformers  # noqa: F401
    except ImportError:
        return False
    return True


def clear_plm_caches() -> None:
    """Clear in-memory model and per-sequence embedding caches."""
    _PLM_CACHE.clear()
    _EMB_CACHE.clear()


def get_plm_model(model_name: str = DEFAULT_PLM_MODEL) -> tuple[Any, Any, str]:
    """Load and cache the ESM-2 tokenizer and model on GPU/CPU."""
    if model_name not in _PLM_CACHE:
        try:
            import torch
            from transformers import AutoModel, AutoTokenizer
        except ImportError as exc:
            raise ImportError(
                "ESM-2 pLM analysis requires optional dependencies 'torch' and 'transformers'. "
                "Install them with: pip install 'protein-pair-compare[plm]' (or run with --no-plm)."
            ) from exc

        device = "cuda" if torch.cuda.is_available() else "cpu"
        tokenizer = AutoTokenizer.from_pretrained(model_name)
        model = AutoModel.from_pretrained(model_name).to(device)
        model.eval()
        _PLM_CACHE[model_name] = (tokenizer, model, device)
    return _PLM_CACHE[model_name]


def _embed_single_window(seq_chunk: str, tokenizer: Any, model: Any, device: str) -> np.ndarray:
    import torch

    inputs = tokenizer(seq_chunk, return_tensors="pt", add_special_tokens=True)
    inputs = {k: v.to(device) for k, v in inputs.items()}
    with torch.no_grad():
        outputs = model(**inputs)
    return outputs.last_hidden_state[0, 1 : len(seq_chunk) + 1, :].detach().cpu().numpy().astype(np.float32)


def extract_per_residue_embeddings(
    seq: str,
    model_name: str = DEFAULT_PLM_MODEL,
    max_aa: int = 1022,
    stride: int = 512,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (L2-normalized per-residue embeddings (L, D), L2-normalized mean-pooled vector (D,)).

    Proteins longer than `max_aa` are automatically processed with overlapping sliding windows
    using triangular center weighting to preserve bidirectional context without truncation.
    """
    cache_key = (seq, model_name)
    if cache_key in _EMB_CACHE:
        return _EMB_CACHE[cache_key]

    tokenizer, model, device = get_plm_model(model_name)
    seq_len = len(seq)

    if seq_len <= max_aa:
        raw_emb = _embed_single_window(seq, tokenizer, model, device)
    else:
        starts = list(range(0, max(1, seq_len - max_aa + 1), stride))
        if starts[-1] + max_aa < seq_len:
            starts.append(seq_len - max_aa)
        emb_sum: np.ndarray | None = None
        weight_sum = np.zeros((seq_len, 1), dtype=np.float32)
        for st in starts:
            en = min(st + max_aa, seq_len)
            chunk = _embed_single_window(seq[st:en], tokenizer, model, device)
            if emb_sum is None:
                emb_sum = np.zeros((seq_len, chunk.shape[1]), dtype=np.float32)
            clen = en - st
            pos = np.linspace(0.0, 1.0, clen, dtype=np.float32)
            w = 1.0 - np.abs(2.0 * pos - 1.0) * 0.75
            if st == 0:
                w[: clen // 2] = 1.0
            if en == seq_len:
                w[clen // 2 :] = 1.0
            emb_sum[st:en] += chunk * w[:, None]
            weight_sum[st:en] += w[:, None]
        assert emb_sum is not None
        raw_emb = emb_sum / np.clip(weight_sum, 1e-8, None)

    pool = np.mean(raw_emb, axis=0)
    pool_norm = pool / np.clip(np.linalg.norm(pool), 1e-12, None)

    norms = np.linalg.norm(raw_emb, axis=1, keepdims=True)
    emb_norm = raw_emb / np.clip(norms, 1e-12, None)

    _EMB_CACHE[cache_key] = (emb_norm, pool_norm)
    return emb_norm, pool_norm


def compute_eba_matrix(cos_matrix: np.ndarray) -> np.ndarray:
    """EBA (Embedding-Based Alignment) signal-enhanced Z-score matrix (Pantolini et al., 2024)."""
    row_mean = np.mean(cos_matrix, axis=1, keepdims=True)
    row_std = np.clip(np.std(cos_matrix, axis=1, keepdims=True), 1e-8, None)
    z_rows = (cos_matrix - row_mean) / row_std

    col_mean = np.mean(cos_matrix, axis=0, keepdims=True)
    col_std = np.clip(np.std(cos_matrix, axis=0, keepdims=True), 1e-8, None)
    z_cols = (cos_matrix - col_mean) / col_std

    return 0.5 * (z_rows + z_cols)


def local_plm_alignment(
    score_matrix: np.ndarray,
    gap_penalty: float = 1.0,
    score_shift: float = 0.5,
) -> dict[str, Any]:
    """Vectorized anti-diagonal Smith-Waterman local alignment on the EBA Z-score matrix."""
    S = np.asarray(score_matrix, dtype=np.float64) - score_shift
    la, lb = S.shape
    H = np.zeros((la + 1, lb + 1), dtype=np.float64)
    trace = np.zeros((la + 1, lb + 1), dtype=np.int8)  # 0=stop, 1=diag, 2=up(gap B), 3=left(gap A)

    for d in range(2, la + lb + 1):
        i_start = max(1, d - lb)
        i_end = min(la, d - 1)
        ii = np.arange(i_start, i_end + 1)
        jj = d - ii
        s_diag = H[ii - 1, jj - 1] + S[ii - 1, jj - 1]
        s_up = H[ii - 1, jj] - gap_penalty
        s_left = H[ii, jj - 1] - gap_penalty
        val = np.maximum(0.0, np.maximum(s_diag, np.maximum(s_up, s_left)))
        H[ii, jj] = val

        tr = np.full(val.shape, 3, dtype=np.int8)
        tr[val == s_up] = 2
        tr[val == s_diag] = 1
        tr[val == 0.0] = 0
        trace[ii, jj] = tr

    best_flat = int(np.argmax(H))
    bi, bj = divmod(best_flat, lb + 1)
    best_score = float(H[bi, bj])

    pairs: list[tuple[int, int]] = []
    i, j = bi, bj
    while i > 0 and j > 0 and trace[i, j] != 0:
        move = int(trace[i, j])
        if move == 1:
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif move == 2:
            i -= 1
        else:
            j -= 1
    pairs.reverse()

    return {
        "raw_score": best_score,
        "norm_score": float(best_score / max(min(la, lb), 1)),
        "pairs": pairs,
    }


def find_top_motifs(
    eba_matrix: np.ndarray,
    cos_matrix: np.ndarray,
    dist_matrix: np.ndarray,
    prot_a: dict[str, Any],
    prot_b: dict[str, Any],
    window: int = 10,
    top_n: int = 5,
    highlight_regions_a: set[int] | None = None,
    regions_label: str = "Highlighted Regions",
) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
    """Vectorized search for Top-N highest-scoring ungapped diagonal windows on the EBA matrix."""
    la, lb = eba_matrix.shape
    if la < window or lb < window or window < 1:
        return pd.DataFrame(), []

    h, w = la - window + 1, lb - window + 1
    win_sum = np.zeros((h, w), dtype=np.float64)
    for k in range(window):
        win_sum += eba_matrix[k : k + h, k : k + w]
    win_mean = win_sum / window

    flat = win_mean.ravel()
    k_cand = min(flat.size, max(top_n * 80, 500))
    top_flat_idx = np.argpartition(flat, -k_cand)[-k_cand:]
    top_flat_idx = top_flat_idx[np.argsort(flat[top_flat_idx])[::-1]]

    selected: list[tuple[float, int, int]] = []
    min_sep = max(3, window // 2)
    for fidx in top_flat_idx:
        i, j = divmod(int(fidx), w)
        mean_eba = float(flat[fidx])
        too_close = any(abs(i - si) < min_sep and abs(j - sj) < min_sep for _, si, sj in selected)
        if too_close:
            continue
        selected.append((mean_eba, i, j))
        if len(selected) >= top_n:
            break

    rows = []
    records = []
    rsa_a = prot_a.get("rsa")
    for rank, (mean_eba, i, j) in enumerate(selected, start=1):
        sub_a = prot_a["seq"][i : i + window]
        sub_b = prot_b["seq"][j : j + window]
        diag_cos = [float(cos_matrix[i + k, j + k]) for k in range(window)]
        diag_dist = [float(dist_matrix[i + k, j + k]) for k in range(window)]
        seq_ident = 100.0 * sum(1 for a, b in zip(sub_a, sub_b, strict=True) if a == b) / window
        res_a = [int(prot_a["resnums"][i + k]) for k in range(window)]
        res_b = [int(prot_b["resnums"][j + k]) for k in range(window)]
        reg_overlap = sum(1 for r in res_a if highlight_regions_a and r in highlight_regions_a)

        mean_rsa_str = "N/A"
        mean_rsa_val = np.nan
        if rsa_a is not None and len(rsa_a) >= i + window:
            rsa_slice = rsa_a[i : i + window]
            if np.any(np.isfinite(rsa_slice)):
                mean_rsa_val = float(np.nanmean(rsa_slice))
                mean_rsa_str = f"{mean_rsa_val:.0f}%"

        row_dict: dict[str, Any] = {
            "Rank": rank,
            "Region A": f"{res_a[0]}–{res_a[-1]}",
            "Sequence A": sub_a,
            "Region B": f"{res_b[0]}–{res_b[-1]}",
            "Sequence B": sub_b,
            "Mean EBA Z-score": round(mean_eba, 2),
            "Mean Cosine Sim.": round(float(np.mean(diag_cos)), 3),
            "Seq. Identity (%)": round(seq_ident, 1),
            "Mean 3D Dist. (Å)": round(float(np.mean(diag_dist)), 2),
            "Mean RSA A": mean_rsa_str,
        }
        if highlight_regions_a:
            row_dict[f"Overlap ({regions_label})"] = f"{reg_overlap}/{window}"
        rows.append(row_dict)

        records.append({
            "rank": rank,
            "idx_a_start": i,
            "idx_a_end": i + window - 1,
            "idx_b_start": j,
            "idx_b_end": j + window - 1,
            "res_a": res_a,
            "res_b": res_b,
            "seq_a": sub_a,
            "seq_b": sub_b,
            "mean_eba": mean_eba,
            "mean_cos": float(np.mean(diag_cos)),
            "seq_ident_pct": seq_ident,
            "mean_dist_A": float(np.mean(diag_dist)),
            "mean_rsa_pct": mean_rsa_val,
            "region_overlap": reg_overlap,
        })

    return pd.DataFrame(rows), records


def compute_plm_layer(
    prot_a: dict[str, Any],
    prot_b: dict[str, Any],
    struct_res: dict[str, Any],
    model_name: str = DEFAULT_PLM_MODEL,
    motif_window: int = 10,
    highlight_regions_a: set[int] | None = None,
    regions_label: str = "Highlighted Regions",
) -> dict[str, Any]:
    """Compute ESM-2 embeddings, EBA Z-score matrix, local Smith-Waterman alignment, and Top-5 motifs."""
    emb_a, pool_a = extract_per_residue_embeddings(prot_a["seq"], model_name)
    emb_b, pool_b = extract_per_residue_embeddings(prot_b["seq"], model_name)

    la, lb = emb_a.shape[0], emb_b.shape[0]
    global_cosine = float(np.dot(pool_a, pool_b))

    cos_matrix = emb_a @ emb_b.T
    eba_matrix = compute_eba_matrix(cos_matrix)
    plm_aln = local_plm_alignment(eba_matrix)

    p_pairs = plm_aln["pairs"]
    plm_ident_pct = 0.0
    plm_mean_cos = 0.0
    plm_mean_eba = 0.0
    plm_pair_b = np.full(la, -1, dtype=int)
    plm_eba_aligned_1d = np.full(la, np.nan, dtype=float)
    plm_cos_aligned_1d = np.full(la, np.nan, dtype=float)
    if p_pairs:
        plm_ident_pct = 100.0 * sum(1 for i, j in p_pairs if prot_a["seq"][i] == prot_b["seq"][j]) / len(p_pairs)
        plm_mean_cos = float(np.mean([cos_matrix[i, j] for i, j in p_pairs]))
        plm_mean_eba = float(np.mean([eba_matrix[i, j] for i, j in p_pairs]))
        for i, j in p_pairs:
            plm_pair_b[i] = j
            plm_eba_aligned_1d[i] = eba_matrix[i, j]
            plm_cos_aligned_1d[i] = cos_matrix[i, j]

    corr_cos_struct = np.nan
    corr_eba_struct = np.nan
    s_pairs = [(i, j) for i, j in struct_res["aligned_pairs"] if i < la and j < lb]
    if len(s_pairs) >= 5:
        s_sim = np.array([struct_res["struct_sim_matrix"][i, j] for i, j in s_pairs])
        c_val = np.array([cos_matrix[i, j] for i, j in s_pairs])
        e_val = np.array([eba_matrix[i, j] for i, j in s_pairs])
        if np.std(s_sim) > 1e-8 and np.std(c_val) > 1e-8:
            corr_cos_struct = float(np.corrcoef(s_sim, c_val)[0, 1])
        if np.std(s_sim) > 1e-8 and np.std(e_val) > 1e-8:
            corr_eba_struct = float(np.corrcoef(s_sim, e_val)[0, 1])

    motifs_df, motifs_records = find_top_motifs(
        eba_matrix,
        cos_matrix,
        struct_res["dist_matrix"][:la, :lb],
        prot_a,
        prot_b,
        window=motif_window,
        top_n=5,
        highlight_regions_a=highlight_regions_a,
        regions_label=regions_label,
    )

    span_a = (int(prot_a["resnums"][p_pairs[0][0]]), int(prot_a["resnums"][p_pairs[-1][0]])) if p_pairs else None
    span_b = (int(prot_b["resnums"][p_pairs[0][1]]), int(prot_b["resnums"][p_pairs[-1][1]])) if p_pairs else None

    return {
        "model_name": model_name,
        "global_cosine": global_cosine,
        "cos_matrix": cos_matrix,
        "eba_matrix": eba_matrix,
        "plm_aln": plm_aln,
        "plm_aln_len": len(p_pairs),
        "plm_span_a": span_a,
        "plm_span_b": span_b,
        "plm_pair_b": plm_pair_b,
        "plm_eba_aligned_1d": plm_eba_aligned_1d,
        "plm_cos_aligned_1d": plm_cos_aligned_1d,
        "plm_ident_pct": plm_ident_pct,
        "plm_mean_cos": plm_mean_cos,
        "plm_mean_eba": plm_mean_eba,
        "corr_cos_struct": corr_cos_struct,
        "corr_eba_struct": corr_eba_struct,
        "motifs_df": motifs_df,
        "motifs_records": motifs_records,
    }
