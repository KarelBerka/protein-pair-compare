"""Opt-in Enzyme & Catalytic Similarity Layer: EC hierarchy, Rhea reactions, active-site 3D RMSD, and CREEP."""

from __future__ import annotations

import re
from typing import Any

import numpy as np

CREEP_HF_REPO = "jsunn-y/CARE_pretrained"
CREEP_HF_REVISION = "9b064838bd6cace90d08b08c05311ccb52cf3e03"
CREEP_BASE_PROTT5 = "Rostlab/prot_t5_xl_half_uniref50-enc"
CREEP_VALID_SPLITS = ("easy_split", "medium_split", "hard_split")

EC_TOP_CLASSES: dict[str, str] = {
    "1": "Oxidoreductases",
    "2": "Transferases",
    "3": "Hydrolases",
    "4": "Lyases",
    "5": "Isomerases",
    "6": "Ligases",
    "7": "Translocases",
}

_CREEP_MODEL_CACHE: dict[str, tuple[Any, Any, Any, str]] = {}
_CREEP_EMB_CACHE: dict[tuple[str, str], np.ndarray] = {}


def clear_creep_caches() -> None:
    """Clear in-memory CREEP model and embedding caches."""
    _CREEP_MODEL_CACHE.clear()
    _CREEP_EMB_CACHE.clear()


def _parse_ec_parts(ec: str) -> list[str]:
    parts = [p.strip() for p in ec.strip().split(".")]
    while len(parts) < 4:
        parts.append("-")
    return parts[:4]


def compare_ec_hierarchy(ec_list_a: list[str], ec_list_b: list[str]) -> dict[str, Any]:
    """Compare two lists of EC numbers and return the deepest hierarchical match level (0 to 4)."""
    if not ec_list_a or not ec_list_b:
        return {
            "ec_a": list(ec_list_a),
            "ec_b": list(ec_list_b),
            "max_match_level": None,
            "best_pair": None,
            "match_label": "Unannotated (EC missing for one or both proteins)",
        }

    best_level = -1
    best_pair: tuple[str, str] | None = None
    for ea in ec_list_a:
        pa = _parse_ec_parts(ea)
        for eb in ec_list_b:
            pb = _parse_ec_parts(eb)
            level = 0
            for ka, kb in zip(pa, pb, strict=True):
                if ka != "-" and kb != "-" and ka == kb:
                    level += 1
                else:
                    break
            if level > best_level:
                best_level = level
                best_pair = (ea, eb)

    level_names = {
        4: "Exact EC match (Level 4/4)",
        3: "Same sub-subclass (Level 3/4)",
        2: "Same subclass (Level 2/4)",
        1: "Same EC class (Level 1/4)",
        0: "Different EC class (Level 0/4)",
    }
    label = level_names.get(best_level, "Unknown")
    if best_level >= 1 and best_pair is not None:
        top_cls = EC_TOP_CLASSES.get(_parse_ec_parts(best_pair[0])[0])
        if top_cls:
            label = f"{label} — {top_cls}"

    return {
        "ec_a": list(ec_list_a),
        "ec_b": list(ec_list_b),
        "max_match_level": best_level,
        "best_pair": best_pair,
        "match_label": label,
    }


def _collect_rhea_ids(reactions: list[dict[str, Any]]) -> set[str]:
    out: set[str] = set()
    for rxn in reactions:
        for rid in rxn.get("rhea_ids", []):
            if rid:
                out.add(str(rid))
    return out


def _expand_site_resnums(sites: list[dict[str, Any]]) -> set[int]:
    out: set[int] = set()
    for s in sites:
        st = int(s["start"])
        en = int(s.get("end", st))
        out.update(range(st, en + 1))
    return out


def get_creep_model(split: str = "easy_split") -> tuple[Any, Any, Any, str]:
    """Load and cache Frances Arnold lab's pretrained CREEP enzyme encoder from jsunn-y/CARE_pretrained."""
    if split not in CREEP_VALID_SPLITS:
        raise ValueError(f"Unknown CREEP split '{split}'. Expected one of {CREEP_VALID_SPLITS}.")

    if split not in _CREEP_MODEL_CACHE:
        try:
            import torch
            import torch.nn as nn
            from huggingface_hub import hf_hub_download
            from transformers import T5EncoderModel, T5Tokenizer
        except ImportError as exc:
            raise ImportError(
                "CREEP enzyme embeddings require optional dependencies 'torch', 'transformers', 'huggingface_hub', "
                "and 'sentencepiece'. Install with: pip install 'protein-pair-compare[plm]'"
            ) from exc

        device = "cuda" if torch.cuda.is_available() else "cpu"
        prot_ckpt = hf_hub_download(
            repo_id=CREEP_HF_REPO,
            filename=f"task2_baselines/CREEP/output/{split}/protein_model.pth",
            revision=CREEP_HF_REVISION,
        )
        proj_ckpt = hf_hub_download(
            repo_id=CREEP_HF_REPO,
            filename=f"task2_baselines/CREEP/output/{split}/protein2latent_model.pth",
            revision=CREEP_HF_REVISION,
        )

        tokenizer = T5Tokenizer.from_pretrained(CREEP_BASE_PROTT5, do_lower_case=False)
        protein_model = T5EncoderModel.from_pretrained(CREEP_BASE_PROTT5)
        protein_model.load_state_dict(torch.load(prot_ckpt, map_location="cpu", weights_only=True))
        protein_model = protein_model.to(device).eval()

        proj_head = nn.Linear(1024, 256)
        proj_head.load_state_dict(torch.load(proj_ckpt, map_location="cpu", weights_only=True))
        proj_head = proj_head.to(device).eval()

        _CREEP_MODEL_CACHE[split] = (tokenizer, protein_model, proj_head, device)
    return _CREEP_MODEL_CACHE[split]


def extract_creep_embedding(seq: str, split: str = "easy_split", max_aa: int = 512) -> np.ndarray:
    """Compute the L2-normalized 256-dim CREEP contrastive enzyme-reaction embedding for a protein sequence."""
    cache_key = (seq, split)
    if cache_key in _CREEP_EMB_CACHE:
        return _CREEP_EMB_CACHE[cache_key]

    import torch

    tokenizer, protein_model, proj_head, device = get_creep_model(split)
    cleaned = re.sub(r"[UZOB]", "X", seq.upper())

    def _encode_chunk(chunk_seq: str) -> np.ndarray:
        spaced = " ".join(list(chunk_seq))
        enc = tokenizer(spaced, return_tensors="pt", add_special_tokens=True)
        enc = {k: v.to(device) for k, v in enc.items()}
        with torch.no_grad():
            hidden = protein_model(**enc).last_hidden_state  # (1, L+1, 1024)
            pooled = hidden[:, : len(chunk_seq), :].mean(dim=1)
            latent = proj_head(pooled)
        return latent[0].detach().cpu().numpy().astype(np.float32)

    if len(cleaned) <= max_aa:
        vec = _encode_chunk(cleaned)
    else:
        stride = max(1, max_aa // 2)
        starts = list(range(0, max(1, len(cleaned) - max_aa + 1), stride))
        if starts[-1] + max_aa < len(cleaned):
            starts.append(len(cleaned) - max_aa)
        vecs = [_encode_chunk(cleaned[st : st + max_aa]) for st in starts]
        vec = np.mean(vecs, axis=0)

    vec_norm = vec / np.clip(np.linalg.norm(vec), 1e-12, None)
    _CREEP_EMB_CACHE[cache_key] = vec_norm
    return vec_norm


def compute_creep_similarity(seq_a: str, seq_b: str, split: str = "easy_split") -> dict[str, Any]:
    """Compute CREEP contrastive reaction-enzyme cosine similarity (Yang et al., NeurIPS 2024 CARE)."""
    emb_a = extract_creep_embedding(seq_a, split=split)
    emb_b = extract_creep_embedding(seq_b, split=split)
    cosine = float(np.dot(emb_a, emb_b))
    return {
        "repo": CREEP_HF_REPO,
        "split": split,
        "embedding_dim": int(emb_a.shape[0]),
        "cosine_similarity": cosine,
    }


def compute_enzyme_layer(
    prot_a: dict[str, Any],
    prot_b: dict[str, Any],
    struct_res: dict[str, Any],
    *,
    run_creep: bool = False,
    creep_split: str = "easy_split",
) -> dict[str, Any]:
    """Evaluate catalytic/functional similarity via UniProt EC, Rhea reactions, active-site 3D RMSD, and optional CREEP."""
    ec_a = prot_a.get("ec_numbers") or []
    ec_b = prot_b.get("ec_numbers") or []
    ec_cmp = compare_ec_hierarchy(ec_a, ec_b)

    rxns_a = prot_a.get("reactions") or []
    rxns_b = prot_b.get("reactions") or []
    rhea_a = _collect_rhea_ids(rxns_a)
    rhea_b = _collect_rhea_ids(rxns_b)
    shared_rhea = sorted(rhea_a & rhea_b)

    active_sites_a = prot_a.get("active_sites") or []
    active_resnums_a = _expand_site_resnums(active_sites_a)
    active_site_stats = None
    if active_resnums_a:
        act_indices_a = [i for i, rn in enumerate(prot_a["resnums"]) if int(rn) in active_resnums_a]
        if act_indices_a:
            act_aligned = [
                (i, j) for i, j in struct_res["aligned_pairs"] if int(prot_a["resnums"][i]) in active_resnums_a
            ]
            if act_aligned:
                dists = np.array([struct_res["dist_matrix"][i, j] for i, j in act_aligned])
                act_rmsd = float(np.sqrt(np.mean(dists ** 2)))
                conserved_aa = sum(1 for i, j in act_aligned if prot_a["seq"][i] == prot_b["seq"][j])
                conserved_pct = 100.0 * conserved_aa / len(act_aligned)
            else:
                act_rmsd, conserved_aa, conserved_pct = np.nan, 0, 0.0
            active_site_stats = {
                "total_res": len(act_indices_a),
                "aligned_res": len(act_aligned),
                "conserved_aa": conserved_aa,
                "conserved_pct": conserved_pct,
                "rmsd_A": act_rmsd,
                "resnums_a": sorted(int(prot_a["resnums"][i]) for i in act_indices_a),
            }

    creep_res = (
        compute_creep_similarity(prot_a["seq"], prot_b["seq"], split=creep_split)
        if run_creep
        else None
    )

    return {
        "ec": ec_cmp,
        "rhea_a": sorted(rhea_a),
        "rhea_b": sorted(rhea_b),
        "shared_rhea": shared_rhea,
        "reactions_a": [r.get("name", "") for r in rxns_a if r.get("name")],
        "reactions_b": [r.get("name", "") for r in rxns_b if r.get("name")],
        "active_sites_a": active_sites_a,
        "active_site_stats": active_site_stats,
        "creep": creep_res,
    }
