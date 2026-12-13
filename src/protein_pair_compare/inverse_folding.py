"""Opt-in 3D Inverse Folding Layer using ESM-IF1 (GVP-Transformer conditioned on 3D backbone coordinates).

Computes structure-conditioned sequence log-likelihoods, cross-threading compatibility (Protein B
residues threaded onto Protein A's 3D N-CA-C backbone and vice versa), per-residue 3D substitution
impact ΔLLR_IF1, and 512-dim GVP-Transformer structural encoder cosine similarity.

References:
- Hsu et al. (2022), Learning inverse folding from millions of predicted structures (ICML 2022)
- Skopintsev, Esain-Garcia, ..., Doudna (2026), Structure and evolution-guided design of minimal
  RNA-guided nucleases (Science, doi:10.1126/science.aed6123)
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from protein_pair_compare.plm import CANONICAL_AAS, _log_softmax_20

ESM_IF1_MODEL_NAME = "esm_if1_gvp4_t16_142M_UR50"

# Cache: model_name -> (model, alphabet, device)
_IF1_MODEL_CACHE: dict[str, tuple[Any, Any, str]] = {}
# Cache: (seq, coords_fingerprint) -> (ll_mean, log_probs_20 (L,20), enc_norm (L,D), pool_norm (D,))
_IF1_SCORE_CACHE: dict[tuple[str, bytes], tuple[float, np.ndarray, np.ndarray, np.ndarray]] = {}


def is_esm_if1_available() -> bool:
    """Return True if optional ESM-IF1 dependencies (torch, torch_geometric, biotite, esm) are installed."""
    try:
        import biotite.structure  # noqa: F401
        import esm  # noqa: F401
        import torch  # noqa: F401
        import torch_geometric  # noqa: F401
    except ImportError:
        return False
    return True


def clear_esm_if1_caches() -> None:
    """Clear in-memory ESM-IF1 model and backbone scoring caches."""
    _IF1_MODEL_CACHE.clear()
    _IF1_SCORE_CACHE.clear()


def get_esm_if1_model() -> tuple[Any, Any, str]:
    """Load and cache Meta's pretrained ESM-IF1 GVP-Transformer model (142M parameters)."""
    if ESM_IF1_MODEL_NAME not in _IF1_MODEL_CACHE:
        try:
            import esm
            import torch
        except ImportError as exc:
            raise ImportError(
                "ESM-IF1 inverse folding requires optional dependencies 'fair-esm', 'torch', "
                "'torch-geometric', 'biotite', and 'scipy'. "
                "Install them with: pip install 'protein-pair-compare[inverse-folding]'"
            ) from exc

        try:
            model, alphabet = esm.pretrained.esm_if1_gvp4_t16_142M_UR50()
        except ImportError as exc:
            raise ImportError(
                "ESM-IF1 failed to import its geometric graph dependencies ('torch-geometric', 'biotite', 'scipy'). "
                "Install them with: pip install 'protein-pair-compare[inverse-folding]'"
            ) from exc

        device = "cuda" if torch.cuda.is_available() else "cpu"
        model = model.to(device).eval()
        _IF1_MODEL_CACHE[ESM_IF1_MODEL_NAME] = (model, alphabet, device)
    return _IF1_MODEL_CACHE[ESM_IF1_MODEL_NAME]


def extract_backbone_n_ca_c(prot: dict[str, Any]) -> tuple[np.ndarray, int]:
    """Extract an (L, 3, 3) float32 array of [N, CA, C] backbone coordinates from a loaded protein dict.

    Missing N or C atoms (e.g. CA-only structures) are encoded as NaN, matching ESM-IF1's native masking.
    Returns (coords_n_ca_c, n_complete_residues).
    """
    seq_len = len(prot["seq"])
    coords = np.full((seq_len, 3, 3), np.nan, dtype=np.float32)
    atoms_per_res = prot.get("atoms_per_res") or []
    ca_fallback = prot["coords"]

    n_complete = 0
    for i in range(seq_len):
        if i < len(atoms_per_res) and atoms_per_res[i]:
            atom_map = {str(item[0]).strip().upper(): item[2] for item in atoms_per_res[i]}
            for a_idx, a_name in enumerate(("N", "CA", "C")):
                if a_name in atom_map:
                    coords[i, a_idx] = np.asarray(atom_map[a_name], dtype=np.float32)
        if not np.all(np.isfinite(coords[i, 1])) and i < len(ca_fallback):
            coords[i, 1] = np.asarray(ca_fallback[i], dtype=np.float32)
        if np.all(np.isfinite(coords[i])):
            n_complete += 1

    return coords, n_complete


def _get_canonical_alphabet_ids(alphabet: Any) -> list[int]:
    return [int(alphabet.get_idx(aa)) for aa in CANONICAL_AAS]


def score_backbone_with_esm_if1(
    coords_n_ca_c: np.ndarray,
    seq: str,
) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    """Run one ESM-IF1 forward pass on an (L, 3, 3) backbone + sequence.

    Returns:
        - ll_mean: mean per-residue log-likelihood of ``seq`` conditioned on the 3D backbone
        - log_probs_20: (L, 20) float32 log-probabilities over the 20 canonical amino acids
        - enc_norm: (L, D) L2-normalized GVP-Transformer 3D encoder embeddings
        - pool_norm: (D,) L2-normalized mean-pooled 3D structural representation
    """
    coords_f32 = np.asarray(coords_n_ca_c, dtype=np.float32)
    fp = coords_f32.tobytes()
    cache_key = (seq, fp)
    if cache_key in _IF1_SCORE_CACHE:
        return _IF1_SCORE_CACHE[cache_key]

    import torch
    from esm.inverse_folding.util import CoordBatchConverter

    model, alphabet, device = get_esm_if1_model()
    seq_len = len(seq)
    aa_ids = _get_canonical_alphabet_ids(alphabet)
    aa_to_idx = {aa: idx for idx, aa in enumerate(CANONICAL_AAS)}

    batch_converter = CoordBatchConverter(alphabet)
    batch = [(coords_f32, None, seq)]
    b_coords, confidence, _strs, tokens, padding_mask = batch_converter(batch, device=device)
    prev_output_tokens = tokens[:, :-1].to(device)

    with torch.no_grad():
        encoder_out = model.encoder.forward(
            b_coords, padding_mask, confidence, return_all_hiddens=False
        )
        # ESM-IF1 decoder returns logits of shape (B, V, L_out); slice first L residue predictions -> (L, V)
        logits, _ = model.decoder(prev_output_tokens, encoder_out=encoder_out)
        logits_lv = logits[0, :, :seq_len].transpose(0, 1).detach().cpu().numpy().astype(np.float32)

        # Encoder representation: (L + 2, B, D) -> strip BOS/EOS -> (L, D)
        enc_raw = encoder_out["encoder_out"][0][1 : seq_len + 1, 0].detach().cpu().numpy().astype(np.float32)

    log_probs_20 = _log_softmax_20(logits_lv[:, aa_ids]).astype(np.float32)

    # Mean log-likelihood over positions with valid coordinates and canonical amino acids
    coord_valid = np.all(np.isfinite(coords_f32), axis=(-1, -2))
    ll_vals = [
        float(log_probs_20[i, aa_to_idx[seq[i]]])
        for i in range(seq_len)
        if seq[i] in aa_to_idx and (coord_valid[i] or not np.any(coord_valid))
    ]
    ll_mean = float(np.mean(ll_vals)) if ll_vals else np.nan

    enc_norms = np.linalg.norm(enc_raw, axis=1, keepdims=True)
    enc_norm = enc_raw / np.clip(enc_norms, 1e-12, None)
    pool = np.mean(enc_raw, axis=0)
    pool_norm = pool / np.clip(np.linalg.norm(pool), 1e-12, None)

    result = (ll_mean, log_probs_20, enc_norm, pool_norm)
    _IF1_SCORE_CACHE[cache_key] = result
    return result


def _build_threaded_sequence(
    target_seq: str,
    donor_seq: str,
    pair_map: np.ndarray,
) -> tuple[str, int]:
    """Thread donor residues onto aligned positions of target_seq (retaining target_seq at gaps)."""
    chars = list(target_seq)
    n_replaced = 0
    for i in range(min(len(target_seq), len(pair_map))):
        j = int(pair_map[i])
        if 0 <= j < len(donor_seq):
            if donor_seq[j] != chars[i]:
                n_replaced += 1
            chars[i] = donor_seq[j]
    return "".join(chars), n_replaced


def compute_inverse_folding_layer(
    prot_a: dict[str, Any],
    prot_b: dict[str, Any],
    struct_res: dict[str, Any],
    *,
    seq_res: dict[str, Any] | None = None,
    highlight_regions_a: set[int] | None = None,
    regions_label: str = "Highlighted Regions",
) -> dict[str, Any]:
    """Evaluate 3D structure-conditioned sequence compatibility & per-residue ΔLLR using ESM-IF1."""
    seq_a = prot_a["seq"]
    seq_b = prot_b["seq"]
    la, lb = len(seq_a), len(seq_b)
    aa_to_idx = {aa: idx for idx, aa in enumerate(CANONICAL_AAS)}

    coords_a, complete_a = extract_backbone_n_ca_c(prot_a)
    coords_b, complete_b = extract_backbone_n_ca_c(prot_b)

    ll_native_a, lp_a, enc_a, pool_a = score_backbone_with_esm_if1(coords_a, seq_a)
    ll_native_b, _lp_b, enc_b, pool_b = score_backbone_with_esm_if1(coords_b, seq_b)

    encoder_global_cosine = float(np.dot(pool_a, pool_b))
    aligned_pairs = [(i, j) for i, j in struct_res["aligned_pairs"] if i < enc_a.shape[0] and j < enc_b.shape[0]]
    encoder_aligned_cosine = (
        float(np.mean([float(np.dot(enc_a[i], enc_b[j])) for i, j in aligned_pairs]))
        if aligned_pairs
        else np.nan
    )

    # Prefer 3D TM-align residue pairing; fall back to global sequence pairing at unaligned sites
    tm_pair_b = struct_res["aligned_pair_b"]
    seq_pair_b = seq_res["global_pair_b"] if seq_res is not None else None
    pair_b_1d = np.full(la, -1, dtype=int)
    pair_source_1d: list[str] = [""] * la
    for i in range(la):
        j = int(tm_pair_b[i]) if i < len(tm_pair_b) else -1
        src = "3D"
        if j < 0 and seq_pair_b is not None and i < len(seq_pair_b):
            j = int(seq_pair_b[i])
            src = "Seq"
        if 0 <= j < lb:
            pair_b_1d[i] = j
            pair_source_1d[i] = src

    # Cross-threading: thread Protein B's aligned residues onto Protein A's 3D backbone (and symmetrically A onto B)
    threaded_b_on_a, _ = _build_threaded_sequence(seq_a, seq_b, pair_b_1d)
    ll_threaded_b_on_a, _, _, _ = score_backbone_with_esm_if1(coords_a, threaded_b_on_a)
    delta_ll_b_on_a = (
        float(ll_threaded_b_on_a - ll_native_a)
        if np.isfinite(ll_threaded_b_on_a) and np.isfinite(ll_native_a)
        else np.nan
    )

    pair_a_from_b = np.full(lb, -1, dtype=int)
    for i, j in struct_res["aligned_pairs"]:
        if 0 <= i < la and 0 <= j < lb and pair_a_from_b[j] < 0:
            pair_a_from_b[j] = i
    threaded_a_on_b, _ = _build_threaded_sequence(seq_b, seq_a, pair_a_from_b)
    ll_threaded_a_on_b, _, _, _ = score_backbone_with_esm_if1(coords_b, threaded_a_on_b)
    delta_ll_a_on_b = (
        float(ll_threaded_a_on_b - ll_native_b)
        if np.isfinite(ll_threaded_a_on_b) and np.isfinite(ll_native_b)
        else np.nan
    )

    # Per-residue 3D-conditioned ΔLLR_IF1 and structural site entropy along Protein A
    probs_20 = np.exp(lp_a[:la])
    entropy_1d = -np.sum(probs_20 * np.log2(np.clip(probs_20, 1e-12, 1.0)), axis=1)

    dllr_1d = np.full(la, np.nan, dtype=float)
    sub_positions: list[int] = []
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
        score = float(lp_a[i, aa_to_idx[aa_mut]] - lp_a[i, aa_to_idx[aa_wt]])
        dllr_1d[i] = score
        sub_positions.append(i)

        rn_a = int(prot_a["resnums"][i])
        rn_b = int(prot_b["resnums"][j])
        d_val = float(dist_a[i]) if (i < len(dist_a) and np.isfinite(dist_a[i])) else np.nan
        r_val = float(rsa_a[i]) if (rsa_a is not None and i < len(rsa_a) and np.isfinite(rsa_a[i])) else np.nan
        row: dict[str, Any] = {
            "Pos A": rn_a,
            "Substitution": f"{aa_wt}{rn_a}→{aa_mut}{rn_b}",
            "Pairing": pair_source_1d[i],
            "ESM-IF1 ΔLLR": round(score, 2),
            "3D Impact": (
                "Strongly destabilizing"
                if score <= -4.0
                else ("Destabilizing" if score <= -2.0 else ("Stabilizing" if score >= 1.0 else "Neutral"))
            ),
            "3D Site Entropy (bits)": round(float(entropy_1d[i]), 2),
            "3D Dist (Å)": round(d_val, 2) if np.isfinite(d_val) else np.nan,
            "RSA A (%)": round(r_val, 1) if np.isfinite(r_val) else np.nan,
        }
        if highlight_regions_a:
            row[f"In {regions_label}"] = rn_a in highlight_regions_a
        sub_rows.append(row)

    sub_scores = np.array([dllr_1d[i] for i in sub_positions if np.isfinite(dllr_1d[i])], dtype=float)
    n_sub = int(len(sub_scores))
    mean_dllr = float(np.mean(sub_scores)) if n_sub else np.nan
    n_destab_2 = int(np.sum(sub_scores <= -2.0)) if n_sub else 0
    n_destab_4 = int(np.sum(sub_scores <= -4.0)) if n_sub else 0
    frac_destab_2 = (100.0 * n_destab_2 / n_sub) if n_sub else 0.0

    region_mean_dllr = np.nan
    if highlight_regions_a and n_sub:
        reg_scores = [
            dllr_1d[i]
            for i in sub_positions
            if int(prot_a["resnums"][i]) in highlight_regions_a and np.isfinite(dllr_1d[i])
        ]
        if reg_scores:
            region_mean_dllr = float(np.mean(reg_scores))

    sub_rows.sort(key=lambda r: r["ESM-IF1 ΔLLR"])
    destabilizing_df = pd.DataFrame(sub_rows[:10])

    return {
        "model_name": ESM_IF1_MODEL_NAME,
        "backbone_complete_a": complete_a,
        "backbone_complete_b": complete_b,
        "ll_native_a": ll_native_a,
        "perplexity_native_a": float(np.exp(-ll_native_a)) if np.isfinite(ll_native_a) else np.nan,
        "ll_threaded_b_on_a": ll_threaded_b_on_a,
        "delta_ll_b_on_a": delta_ll_b_on_a,
        "ll_native_b": ll_native_b,
        "ll_threaded_a_on_b": ll_threaded_a_on_b,
        "delta_ll_a_on_b": delta_ll_a_on_b,
        "encoder_global_cosine": encoder_global_cosine,
        "encoder_aligned_cosine": encoder_aligned_cosine,
        "if1_dllr_1d": dllr_1d,
        "if1_entropy_1d": entropy_1d,
        "n_substituted": n_sub,
        "mean_if1_dllr": mean_dllr,
        "n_destabilizing_2": n_destab_2,
        "n_destabilizing_4": n_destab_4,
        "frac_destabilizing_2_pct": frac_destab_2,
        "region_mean_if1_dllr": region_mean_dllr,
        "destabilizing_df": destabilizing_df,
    }
