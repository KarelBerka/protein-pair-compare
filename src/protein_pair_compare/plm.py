"""Layer 3: Multi-backbone pLM (ESM-2, ESM-C, ProstT5), EBA Z-score, local alignment, and zero-shot ΔLLR."""

from __future__ import annotations

import re
from typing import Any, Literal

import numpy as np
import pandas as pd

DEFAULT_PLM_MODEL = "facebook/esm2_t30_150M_UR50D"

CANONICAL_AAS = "ACDEFGHIKLMNPQRSTVWY"

PLM_MODEL_ALIASES: dict[str, str] = {
    "esm2-35m": "facebook/esm2_t12_35M_UR50D",
    "esm2-150m": "facebook/esm2_t30_150M_UR50D",
    "esm2-650m": "facebook/esm2_t33_650M_UR50D",
    "esmc-300m": "Synthyra/ESMplusplus_small",
    "esmc-600m": "Synthyra/ESMplusplus_large",
    "prostt5": "Rostlab/ProstT5",
}

# Pinned immutable HuggingFace commit SHAs for models requiring remote code execution
PLM_MODEL_REVISIONS: dict[str, str] = {
    "Synthyra/ESMplusplus_small": "37b1a0f775ca4758c54cdc0f6657a783a2ef5620",
    "Synthyra/ESMplusplus_large": "04bf383fbc2066a916e983f55257bf995dd16ee1",
}

ZeroShotMode = Literal["wt-marginal", "masked-marginal", "off"]

# Cache: model_id -> (tokenizer, model, device, family, supports_mlm)
_PLM_CACHE: dict[str, tuple[Any, Any, str, str, bool]] = {}
# Cache: (seq, model_id) -> (emb_norm (L,D), pool_norm (D,), log_probs_20 (L,20) | None)
_EMB_CACHE: dict[tuple[str, str], tuple[np.ndarray, np.ndarray, np.ndarray | None]] = {}


def resolve_plm_model(model_name: str) -> str:
    """Resolve friendly model aliases (e.g. 'esm2-150m', 'esmc-300m', 'prostt5') to HuggingFace IDs."""
    key = model_name.strip().lower()
    return PLM_MODEL_ALIASES.get(key, model_name.strip())


def detect_plm_family(model_id: str) -> str:
    """Detect backbone architecture family: 'prostt5', 'esmc', or 'esm2'."""
    low = model_id.lower()
    if "prostt5" in low or "prot_t5" in low or "prott5" in low:
        return "prostt5"
    if "esmc" in low or "esmplusplus" in low or "esm++" in low:
        return "esmc"
    return "esm2"


def is_plm_available() -> bool:
    """Return True if optional PyTorch and Transformers packages are installed."""
    try:
        import torch  # noqa: F401
        import transformers  # noqa: F401
    except ImportError:
        return False
    return True


def clear_plm_caches() -> None:
    """Clear in-memory model and per-sequence embedding/logit caches."""
    _PLM_CACHE.clear()
    _EMB_CACHE.clear()


def _log_softmax_20(logits_20: np.ndarray) -> np.ndarray:
    """Numerically stable log-softmax along the 20 canonical amino-acid axis."""
    shifted = logits_20 - np.max(logits_20, axis=-1, keepdims=True)
    log_denom = np.log(np.sum(np.exp(shifted), axis=-1, keepdims=True))
    return shifted - log_denom


def _get_canonical_aa_token_ids(tokenizer: Any) -> list[int] | None:
    """Map the 20 canonical amino acids to tokenizer vocabulary IDs, or None if unavailable."""
    ids: list[int] = []
    for aa in CANONICAL_AAS:
        tid = None
        if hasattr(tokenizer, "convert_tokens_to_ids"):
            tid = tokenizer.convert_tokens_to_ids(aa)
        if tid is None or (isinstance(tid, int) and tid < 0):
            return None
        ids.append(int(tid))
    return ids


def get_plm_model(
    model_name: str = DEFAULT_PLM_MODEL,
    *,
    trust_remote_code: bool | None = None,
    revision: str | None = None,
) -> tuple[Any, Any, str, str, bool]:
    """Load and cache the selected pLM backbone (ESM-2, ESM-C, or ProstT5) on GPU/CPU.

    For ESM-C models requiring ``trust_remote_code=True``, built-in aliases are pinned to
    immutable HuggingFace commit SHAs (``PLM_MODEL_REVISIONS``). Unpinned custom ESM-C
    repositories are rejected unless ``trust_remote_code=True`` is passed explicitly.
    """
    model_id = resolve_plm_model(model_name)
    eff_rev = revision or PLM_MODEL_REVISIONS.get(model_id)
    if model_id not in _PLM_CACHE:
        try:
            import torch
            import transformers
        except ImportError as exc:
            raise ImportError(
                "pLM analysis requires optional dependencies 'torch' and 'transformers'. "
                "Install them with: pip install 'protein-pair-compare[plm]' (or run with --no-plm)."
            ) from exc

        device = "cuda" if torch.cuda.is_available() else "cpu"
        family = detect_plm_family(model_id)
        rev_kwargs: dict[str, Any] = {"revision": eff_rev} if eff_rev is not None else {}

        if family == "prostt5":
            try:
                tokenizer = transformers.T5Tokenizer.from_pretrained(model_id, do_lower_case=False, **rev_kwargs)
                model = transformers.T5EncoderModel.from_pretrained(model_id, **rev_kwargs).to(device)
            except ImportError as exc:
                raise ImportError(
                    "ProstT5 requires 'sentencepiece'. Install with: pip install sentencepiece"
                ) from exc
            if device == "cuda":
                model = model.half()
            model.eval()
            supports_mlm = False
        elif family == "esmc":
            if trust_remote_code is False:
                raise ValueError(
                    f"ESM-C model '{model_id}' requires remote code execution; cannot load with trust_remote_code=False."
                )
            if eff_rev is None and trust_remote_code is not True:
                raise ValueError(
                    f"Refusing to execute unpinned remote code for ESM-C model '{model_id}'. "
                    "Pass a pinned HuggingFace commit via revision=... or explicitly set trust_remote_code=True "
                    "(CLI: --trust-remote-code)."
                )
            model = transformers.AutoModelForMaskedLM.from_pretrained(
                model_id, trust_remote_code=True, **rev_kwargs
            ).to(device)
            tokenizer = getattr(model, "tokenizer", None)
            if tokenizer is None:
                tokenizer = transformers.AutoTokenizer.from_pretrained(
                    model_id, trust_remote_code=True, **rev_kwargs
                )
            model.eval()
            supports_mlm = True
        else:
            tokenizer = transformers.AutoTokenizer.from_pretrained(model_id, **rev_kwargs)
            if hasattr(transformers, "AutoModelForMaskedLM"):
                try:
                    model = transformers.AutoModelForMaskedLM.from_pretrained(model_id, **rev_kwargs).to(device)
                    supports_mlm = True
                except Exception:
                    model = transformers.AutoModel.from_pretrained(model_id, **rev_kwargs).to(device)
                    supports_mlm = False
            else:
                model = transformers.AutoModel.from_pretrained(model_id, **rev_kwargs).to(device)
                supports_mlm = False
            model.eval()

        _PLM_CACHE[model_id] = (tokenizer, model, device, family, supports_mlm)
    return _PLM_CACHE[model_id]


def _prepare_prostt5_input(seq_chunk: str, model_id: str) -> str:
    cleaned = re.sub(r"[UZOB]", "X", seq_chunk.upper())
    spaced = " ".join(list(cleaned))
    if "prostt5" in model_id.lower():
        return "<AA2fold> " + spaced
    return spaced


def _embed_single_window(
    seq_chunk: str,
    tokenizer: Any,
    model: Any,
    device: str,
    family: str,
    model_id: str,
    supports_mlm: bool,
) -> tuple[np.ndarray, np.ndarray | None]:
    """Run one forward pass returning (raw_emb (L, D), log_probs_20 (L, 20) | None)."""
    import torch

    seq_len = len(seq_chunk)
    if family == "prostt5":
        text = _prepare_prostt5_input(seq_chunk, model_id)
        inputs = tokenizer(text, return_tensors="pt", add_special_tokens=True)
        inputs = {k: v.to(device) for k, v in inputs.items()}
        with torch.no_grad():
            outputs = model(**inputs)
        offset = 1 if "prostt5" in model_id.lower() else 0
        raw = outputs.last_hidden_state[0, offset : offset + seq_len, :].detach().cpu().numpy().astype(np.float32)
        return raw, None

    inputs = tokenizer(seq_chunk, return_tensors="pt", add_special_tokens=True)
    inputs = {k: v.to(device) for k, v in inputs.items()}
    with torch.no_grad():
        if supports_mlm:
            outputs = model(**inputs, output_hidden_states=True)
        else:
            outputs = model(**inputs)

    hidden = None
    if hasattr(outputs, "hidden_states") and outputs.hidden_states:
        hidden = outputs.hidden_states[-1]
    elif hasattr(outputs, "last_hidden_state") and outputs.last_hidden_state is not None:
        hidden = outputs.last_hidden_state
    if hidden is None:
        raise RuntimeError(f"Model '{model_id}' did not return hidden states or last_hidden_state.")

    raw = hidden[0, 1 : seq_len + 1, :].detach().cpu().numpy().astype(np.float32)

    log_probs_20: np.ndarray | None = None
    if supports_mlm and hasattr(outputs, "logits") and outputs.logits is not None:
        aa_ids = _get_canonical_aa_token_ids(tokenizer)
        if aa_ids is not None:
            logits = outputs.logits[0, 1 : seq_len + 1, :].detach().cpu().numpy().astype(np.float32)
            if logits.shape[-1] > max(aa_ids):
                log_probs_20 = _log_softmax_20(logits[:, aa_ids]).astype(np.float32)

    return raw, log_probs_20


def extract_per_residue_embeddings_with_logits(
    seq: str,
    model_name: str = DEFAULT_PLM_MODEL,
    max_aa: int | None = None,
    stride: int = 512,
    *,
    trust_remote_code: bool | None = None,
    revision: str | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """Return (L2-norm per-residue emb (L,D), L2-norm mean-pooled (D,), WT-marginal log_probs_20 (L,20) | None)."""
    model_id = resolve_plm_model(model_name)
    cache_key = (seq, model_id)
    if cache_key in _EMB_CACHE:
        return _EMB_CACHE[cache_key]

    tokenizer, model, device, family, supports_mlm = get_plm_model(
        model_id, trust_remote_code=trust_remote_code, revision=revision
    )
    win_limit = max_aa if max_aa is not None else (2046 if family == "esmc" else 1022)
    seq_len = len(seq)

    if seq_len <= win_limit:
        raw_emb, log_probs_20 = _embed_single_window(seq, tokenizer, model, device, family, model_id, supports_mlm)
    else:
        eff_stride = min(stride, max(1, win_limit // 2))
        starts = list(range(0, max(1, seq_len - win_limit + 1), eff_stride))
        if starts[-1] + win_limit < seq_len:
            starts.append(seq_len - win_limit)
        emb_sum: np.ndarray | None = None
        lp_sum: np.ndarray | None = None
        weight_sum = np.zeros((seq_len, 1), dtype=np.float32)
        for st in starts:
            en = min(st + win_limit, seq_len)
            chunk, chunk_lp = _embed_single_window(
                seq[st:en], tokenizer, model, device, family, model_id, supports_mlm
            )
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
            if chunk_lp is not None:
                if lp_sum is None:
                    lp_sum = np.zeros((seq_len, len(CANONICAL_AAS)), dtype=np.float32)
                lp_sum[st:en] += chunk_lp * w[:, None]
            weight_sum[st:en] += w[:, None]
        assert emb_sum is not None
        raw_emb = emb_sum / np.clip(weight_sum, 1e-8, None)
        log_probs_20 = (
            _log_softmax_20(lp_sum / np.clip(weight_sum, 1e-8, None)).astype(np.float32)
            if lp_sum is not None
            else None
        )

    pool = np.mean(raw_emb, axis=0)
    pool_norm = pool / np.clip(np.linalg.norm(pool), 1e-12, None)

    norms = np.linalg.norm(raw_emb, axis=1, keepdims=True)
    emb_norm = raw_emb / np.clip(norms, 1e-12, None)

    _EMB_CACHE[cache_key] = (emb_norm, pool_norm, log_probs_20)
    return emb_norm, pool_norm, log_probs_20


def extract_per_residue_embeddings(
    seq: str,
    model_name: str = DEFAULT_PLM_MODEL,
    max_aa: int | None = None,
    stride: int = 512,
    *,
    trust_remote_code: bool | None = None,
    revision: str | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (L2-normalized per-residue embeddings (L, D), L2-normalized mean-pooled vector (D,))."""
    emb_norm, pool_norm, _ = extract_per_residue_embeddings_with_logits(
        seq,
        model_name=model_name,
        max_aa=max_aa,
        stride=stride,
        trust_remote_code=trust_remote_code,
        revision=revision,
    )
    return emb_norm, pool_norm


def _compute_masked_marginal_log_probs(
    seq: str,
    positions: list[int],
    model_id: str,
    batch_size: int = 16,
    *,
    trust_remote_code: bool | None = None,
    revision: str | None = None,
) -> dict[int, np.ndarray]:
    """Compute exact masked-marginal 20-AA log-probabilities at selected 0-based positions."""
    import torch

    tokenizer, model, device, family, supports_mlm = get_plm_model(
        model_id, trust_remote_code=trust_remote_code, revision=revision
    )
    if not supports_mlm:
        return {}
    aa_ids = _get_canonical_aa_token_ids(tokenizer)
    mask_id = getattr(tokenizer, "mask_token_id", None)
    if aa_ids is None or mask_id is None:
        return {}

    win_limit = 2046 if family == "esmc" else 1022
    seq_len = len(seq)
    results: dict[int, np.ndarray] = {}

    if seq_len <= win_limit:
        base_enc = tokenizer(seq, return_tensors="pt", add_special_tokens=True)
        base_ids = base_enc["input_ids"][0]  # (L+2,)
        base_mask = base_enc.get("attention_mask")

        for b_start in range(0, len(positions), batch_size):
            batch_pos = positions[b_start : b_start + batch_size]
            batch_ids = base_ids.unsqueeze(0).repeat(len(batch_pos), 1)
            for row_i, pos in enumerate(batch_pos):
                batch_ids[row_i, pos + 1] = mask_id
            inp: dict[str, Any] = {"input_ids": batch_ids.to(device)}
            if base_mask is not None:
                inp["attention_mask"] = base_mask.repeat(len(batch_pos), 1).to(device)
            with torch.no_grad():
                logits = model(**inp).logits.detach().cpu().numpy().astype(np.float32)
            for row_i, pos in enumerate(batch_pos):
                results[pos] = _log_softmax_20(logits[row_i, pos + 1, aa_ids])
    else:
        half = win_limit // 2
        for pos in positions:
            w_start = max(0, min(seq_len - win_limit, pos - half))
            w_end = min(seq_len, w_start + win_limit)
            local_pos = pos - w_start
            enc = tokenizer(seq[w_start:w_end], return_tensors="pt", add_special_tokens=True)
            enc["input_ids"][0, local_pos + 1] = mask_id
            enc = {k: v.to(device) for k, v in enc.items()}
            with torch.no_grad():
                logits = model(**enc).logits[0, local_pos + 1, :].detach().cpu().numpy().astype(np.float32)
            results[pos] = _log_softmax_20(logits[aa_ids])

    return results


def compute_zero_shot_substitutions(
    prot_a: dict[str, Any],
    prot_b: dict[str, Any],
    struct_res: dict[str, Any],
    *,
    seq_res: dict[str, Any] | None = None,
    log_probs_20_a: np.ndarray | None = None,
    model_name: str = DEFAULT_PLM_MODEL,
    zs_mode: ZeroShotMode = "wt-marginal",
    highlight_regions_a: set[int] | None = None,
    regions_label: str = "Highlighted Regions",
) -> dict[str, Any] | None:
    """Compute zero-shot per-residue substitution impact ΔLLR = log P(b_j|A) - log P(a_i|A) and site entropy."""
    if zs_mode == "off" or log_probs_20_a is None:
        return None

    seq_a = prot_a["seq"]
    seq_b = prot_b["seq"]
    la = min(len(seq_a), log_probs_20_a.shape[0])
    aa_to_idx = {aa: idx for idx, aa in enumerate(CANONICAL_AAS)}

    # Prefer 3D TM-align residue pairing; fall back to global sequence pairing where unaligned in 3D
    tm_pair_b = struct_res["aligned_pair_b"]
    seq_pair_b = seq_res["global_pair_b"] if seq_res is not None else None

    pair_b_1d = np.full(la, -1, dtype=int)
    pair_source_1d: list[str] = [""] * la
    sub_positions: list[int] = []

    for i in range(la):
        j = int(tm_pair_b[i]) if i < len(tm_pair_b) else -1
        src = "3D"
        if j < 0 and seq_pair_b is not None and i < len(seq_pair_b):
            j = int(seq_pair_b[i])
            src = "Seq"
        if 0 <= j < len(seq_b):
            pair_b_1d[i] = j
            pair_source_1d[i] = src
            if seq_a[i] != seq_b[j] and seq_a[i] in aa_to_idx and seq_b[j] in aa_to_idx:
                sub_positions.append(i)

    # Shannon entropy (bits) of WT-marginal AA distribution at each position
    probs_20 = np.exp(log_probs_20_a[:la])
    entropy_1d = -np.sum(probs_20 * np.log2(np.clip(probs_20, 1e-12, 1.0)), axis=1)

    masked_lps: dict[int, np.ndarray] = {}
    eff_mode = zs_mode
    if zs_mode == "masked-marginal" and sub_positions:
        model_id = resolve_plm_model(model_name)
        masked_lps = _compute_masked_marginal_log_probs(seq_a, sub_positions, model_id)
        if not masked_lps:
            eff_mode = "wt-marginal"

    dllr_1d = np.full(la, np.nan, dtype=float)
    sub_rows: list[dict[str, Any]] = []
    rsa_a = prot_a.get("rsa")
    dist_a = struct_res["aligned_dist_1d"]

    for i in range(la):
        j = int(pair_b_1d[i])
        if j < 0:
            continue
        aa_wt = seq_a[i]
        aa_mut = seq_b[j]
        if aa_wt == aa_mut:
            dllr_1d[i] = 0.0
            continue
        if aa_wt not in aa_to_idx or aa_mut not in aa_to_idx:
            continue
        lp_vec = masked_lps.get(i, log_probs_20_a[i])
        score = float(lp_vec[aa_to_idx[aa_mut]] - lp_vec[aa_to_idx[aa_wt]])
        dllr_1d[i] = score

        rn_a = int(prot_a["resnums"][i])
        rn_b = int(prot_b["resnums"][j])
        d_val = float(dist_a[i]) if (i < len(dist_a) and np.isfinite(dist_a[i])) else np.nan
        r_val = float(rsa_a[i]) if (rsa_a is not None and i < len(rsa_a) and np.isfinite(rsa_a[i])) else np.nan
        row: dict[str, Any] = {
            "Pos A": rn_a,
            "Substitution": f"{aa_wt}{rn_a}→{aa_mut}{rn_b}",
            "Pairing": pair_source_1d[i],
            "ΔLLR": round(score, 2),
            "Impact": "Strongly disruptive" if score <= -4.0 else ("Disruptive" if score <= -2.0 else ("Favorable" if score >= 1.0 else "Neutral")),
            "Site Entropy (bits)": round(float(entropy_1d[i]), 2),
            "3D Dist (Å)": round(d_val, 2) if np.isfinite(d_val) else np.nan,
            "RSA A (%)": round(r_val, 1) if np.isfinite(r_val) else np.nan,
        }
        if highlight_regions_a:
            row[f"In {regions_label}"] = rn_a in highlight_regions_a
        sub_rows.append(row)

    sub_scores = np.array([dllr_1d[i] for i in sub_positions if np.isfinite(dllr_1d[i])], dtype=float)
    n_sub = int(len(sub_scores))
    mean_dllr = float(np.mean(sub_scores)) if n_sub else np.nan
    n_disr_2 = int(np.sum(sub_scores <= -2.0)) if n_sub else 0
    n_disr_4 = int(np.sum(sub_scores <= -4.0)) if n_sub else 0
    frac_disr_2 = (100.0 * n_disr_2 / n_sub) if n_sub else 0.0

    region_mean_dllr = np.nan
    if highlight_regions_a and n_sub:
        reg_scores = [
            dllr_1d[i]
            for i in sub_positions
            if int(prot_a["resnums"][i]) in highlight_regions_a and np.isfinite(dllr_1d[i])
        ]
        if reg_scores:
            region_mean_dllr = float(np.mean(reg_scores))

    sub_rows.sort(key=lambda r: r["ΔLLR"])
    disruptive_df = pd.DataFrame(sub_rows[:10])

    return {
        "mode": eff_mode,
        "dllr_1d": dllr_1d,
        "entropy_1d": entropy_1d,
        "pair_b_1d": pair_b_1d,
        "pair_source_1d": pair_source_1d,
        "n_substituted": n_sub,
        "mean_dllr_substituted": mean_dllr,
        "n_disruptive_2": n_disr_2,
        "n_disruptive_4": n_disr_4,
        "frac_disruptive_2_pct": frac_disr_2,
        "region_mean_dllr": region_mean_dllr,
        "disruptive_df": disruptive_df,
    }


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
    trace = np.zeros((la + 1, lb + 1), dtype=np.int8)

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
    seq_res: dict[str, Any] | None = None,
    zs_mode: ZeroShotMode = "wt-marginal",
    *,
    trust_remote_code: bool | None = None,
    revision: str | None = None,
) -> dict[str, Any]:
    """Compute pLM embeddings (ESM-2 / ESM-C / ProstT5), EBA Z-score, local alignment, motifs, and ΔLLR."""
    model_id = resolve_plm_model(model_name)
    family = detect_plm_family(model_id)

    emb_a, pool_a, log_probs_a = extract_per_residue_embeddings_with_logits(
        prot_a["seq"], model_id, trust_remote_code=trust_remote_code, revision=revision
    )
    emb_b, pool_b, _ = extract_per_residue_embeddings_with_logits(
        prot_b["seq"], model_id, trust_remote_code=trust_remote_code, revision=revision
    )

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
    plm_pair_a = np.full(lb, -1, dtype=int)
    plm_eba_aligned_1d_b = np.full(lb, np.nan, dtype=float)
    plm_cos_aligned_1d_b = np.full(lb, np.nan, dtype=float)
    if p_pairs:
        plm_ident_pct = 100.0 * sum(1 for i, j in p_pairs if prot_a["seq"][i] == prot_b["seq"][j]) / len(p_pairs)
        plm_mean_cos = float(np.mean([cos_matrix[i, j] for i, j in p_pairs]))
        plm_mean_eba = float(np.mean([eba_matrix[i, j] for i, j in p_pairs]))
        for i, j in p_pairs:
            plm_pair_b[i] = j
            plm_eba_aligned_1d[i] = eba_matrix[i, j]
            plm_cos_aligned_1d[i] = cos_matrix[i, j]
            plm_pair_a[j] = i
            plm_eba_aligned_1d_b[j] = eba_matrix[i, j]
            plm_cos_aligned_1d_b[j] = cos_matrix[i, j]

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

    zero_shot = compute_zero_shot_substitutions(
        prot_a,
        prot_b,
        struct_res,
        seq_res=seq_res,
        log_probs_20_a=log_probs_a,
        model_name=model_id,
        zs_mode=zs_mode,
        highlight_regions_a=highlight_regions_a,
        regions_label=regions_label,
    )

    span_a = (int(prot_a["resnums"][p_pairs[0][0]]), int(prot_a["resnums"][p_pairs[-1][0]])) if p_pairs else None
    span_b = (int(prot_b["resnums"][p_pairs[0][1]]), int(prot_b["resnums"][p_pairs[-1][1]])) if p_pairs else None

    return {
        "model_name": model_id,
        "model_family": family,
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
        "plm_pair_a": plm_pair_a,
        "plm_eba_aligned_1d_b": plm_eba_aligned_1d_b,
        "plm_cos_aligned_1d_b": plm_cos_aligned_1d_b,
        "plm_ident_pct": plm_ident_pct,
        "plm_mean_cos": plm_mean_cos,
        "plm_mean_eba": plm_mean_eba,
        "corr_cos_struct": corr_cos_struct,
        "corr_eba_struct": corr_eba_struct,
        "motifs_df": motifs_df,
        "motifs_records": motifs_records,
        "zero_shot": zero_shot,
    }
