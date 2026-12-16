"""Interactive PDBe-KB (ProtVista / Nightingale)-style sequence and feature track viewer."""

from __future__ import annotations

import json
import uuid
from typing import TYPE_CHECKING, Any, Literal

import numpy as np

if TYPE_CHECKING:
    from protein_pair_compare.pipeline import ComparisonResult


def _merge_contiguous_indices(indices: list[int]) -> list[tuple[int, int]]:
    if not indices:
        return []
    ordered = sorted(set(indices))
    spans: list[tuple[int, int]] = []
    start = prev = ordered[0]
    for idx in ordered[1:]:
        if idx == prev + 1:
            prev = idx
        else:
            spans.append((start, prev))
            start = prev = idx
    spans.append((start, prev))
    return spans


def _ss_runs(ss: str) -> list[dict[str, Any]]:
    runs: list[dict[str, Any]] = []
    n = len(ss)
    i = 0
    while i < n:
        ch = ss[i]
        j = i
        while j + 1 < n and ss[j + 1] == ch:
            j += 1
        if ch in {"H", "G", "E"}:
            runs.append({"type": ch, "start": i, "end": j})
        i = j + 1
    return runs


def _num_or_none(val: Any, ndigits: int = 3) -> float | None:
    if val is None or (isinstance(val, (float, np.floating)) and not np.isfinite(val)):
        return None
    return round(float(val), ndigits)


def build_pdbekb_payload(result: ComparisonResult, *, reference: Literal["A", "B"] = "A") -> dict[str, Any]:
    """Serialize a ComparisonResult into the compact JSON payload consumed by the PDBe-KB JS viewer."""
    if reference not in ("A", "B"):
        raise ValueError(f"reference must be 'A' or 'B', got {reference!r}")
    is_ref_a = reference == "A"
    axis_role = "A" if is_ref_a else "B"
    partner_role = "B" if is_ref_a else "A"

    prot_a = result.prot_a
    prot_b = result.prot_b
    ref_prot = prot_a if is_ref_a else prot_b
    partner_prot = prot_b if is_ref_a else prot_a

    seq_res = result.seq_res
    struct_res = result.struct_res
    plm_res = result.plm_res
    enzyme_res = result.enzyme_res
    zerop_res = result.zerop_res
    if1_res = result.if1_res
    conformal_res = result.conformal_res
    has_plm = plm_res is not None
    zs = plm_res.get("zero_shot") if (has_plm and is_ref_a) else None
    has_zero_shot = zs is not None
    has_enzyme = enzyme_res is not None
    has_creep = bool(enzyme_res and enzyme_res.get("creep") is not None)
    has_allergen = bool(result.include_allergenicity and seq_res.get("fao_80") and seq_res.get("kmers"))
    has_zerop = zerop_res is not None
    has_if1 = (if1_res is not None) and is_ref_a
    has_conformal = conformal_res is not None

    family_labels = {"esm2": "ESM-2", "esmc": "ESM-C", "prostt5": "ProstT5"}
    plm_family_label = family_labels.get(plm_res.get("model_family", "esm2"), "pLM") if has_plm else None

    n_ref = len(ref_prot["seq"])
    if has_plm:
        n_ref = min(n_ref, plm_res["eba_matrix"].shape[0 if is_ref_a else 1])

    resnums_ref = [int(x) for x in ref_prot["resnums"][:n_ref]]
    resnums_partner = [int(x) for x in partner_prot["resnums"]]
    seq_ref = ref_prot["seq"][:n_ref]
    seq_partner = partner_prot["seq"]

    if is_ref_a:
        blosum_global_1d = seq_res["global_blosum_1d"][:n_ref]
        blosum_local_1d = seq_res["local_blosum_1d"][:n_ref]
        win_ident_1d = seq_res["local_win_ident_1d"][:n_ref]
        blosum_row_max = np.max(seq_res["seq_matrix"][:n_ref], axis=1)
        dist_aligned_1d = struct_res["aligned_dist_1d"][:n_ref]
        dist_nearest_1d = struct_res["nearest_dist_1d"][:n_ref]
        tm_pair_arr = struct_res["aligned_pair_b"]
        seq_global_pair_arr = seq_res["global_pair_b"]
        seq_local_pair_arr = seq_res["local_pair_b"]
        zerop_pair_arr = zerop_res["pair_b_1d"] if has_zerop else None
        zerop_cos_aln_1d = zerop_res["cos_aligned_1d"][:n_ref] if has_zerop else None
        zerop_cos_max_1d = zerop_res["cos_max_1d"][:n_ref] if has_zerop else None
        plm_pair_arr = plm_res["plm_pair_b"] if has_plm else None
        plm_eba_aln_1d = plm_res["plm_eba_aligned_1d"][:n_ref] if has_plm else None
        plm_cos_aln_1d = plm_res["plm_cos_aligned_1d"][:n_ref] if has_plm else None
        eba_row_max = np.max(plm_res["eba_matrix"][:n_ref], axis=1) if has_plm else None
        cos_row_max = np.max(plm_res["cos_matrix"][:n_ref], axis=1) if has_plm else None
    else:
        blosum_global_1d = seq_res["global_blosum_1d_b"][:n_ref]
        blosum_local_1d = seq_res["local_blosum_1d_b"][:n_ref]
        win_ident_1d = seq_res["local_win_ident_1d_b"][:n_ref]
        blosum_row_max = np.max(seq_res["seq_matrix"][:, :n_ref], axis=0)
        dist_aligned_1d = struct_res["aligned_dist_1d_b"][:n_ref]
        dist_nearest_1d = struct_res["nearest_dist_1d_b"][:n_ref]
        tm_pair_arr = struct_res["aligned_pair_a"]
        seq_global_pair_arr = seq_res["global_pair_a"]
        seq_local_pair_arr = seq_res["local_pair_a"]
        zerop_pair_arr = zerop_res["pair_a_1d"] if has_zerop else None
        zerop_cos_aln_1d = zerop_res["cos_aligned_1d_b"][:n_ref] if has_zerop else None
        zerop_cos_max_1d = zerop_res["cos_max_1d_b"][:n_ref] if has_zerop else None
        plm_pair_arr = plm_res["plm_pair_a"] if has_plm else None
        plm_eba_aln_1d = plm_res["plm_eba_aligned_1d_b"][:n_ref] if has_plm else None
        plm_cos_aln_1d = plm_res["plm_cos_aligned_1d_b"][:n_ref] if has_plm else None
        eba_row_max = np.max(plm_res["eba_matrix"][:, :n_ref], axis=0) if has_plm else None
        cos_row_max = np.max(plm_res["cos_matrix"][:, :n_ref], axis=0) if has_plm else None

    struct_aligned_sim = 1.0 / (1.0 + (dist_aligned_1d / 5.0) ** 2)
    struct_nearest_sim = 1.0 / (1.0 + (dist_nearest_1d / 5.0) ** 2)

    seq_norm = np.clip((np.nan_to_num(blosum_global_1d, nan=-4.0) + 4.0) / 12.0, 0.0, 1.0)
    struct_norm = np.where(np.isfinite(struct_aligned_sim), struct_aligned_sim, struct_nearest_sim * 0.45)

    if has_plm and plm_eba_aln_1d is not None and eba_row_max is not None:
        eba_for_norm = np.where(np.isfinite(plm_eba_aln_1d), plm_eba_aln_1d, eba_row_max * 0.65)
        plm_norm = np.clip((eba_for_norm + 0.5) / 4.5, 0.0, 1.0)
    else:
        plm_norm = None

    def _pair_label(pair_arr: np.ndarray, idx: int) -> list[Any] | None:
        j = int(pair_arr[idx])
        if j < 0 or j >= len(seq_partner):
            return None
        b_score = float(seq_res["seq_matrix"][idx, j] if is_ref_a else seq_res["seq_matrix"][j, idx])
        return [seq_partner[j], resnums_partner[j], round(b_score, 1)]

    if is_ref_a:
        reg_set = result.highlight_regions_a
    elif result.highlight_regions_a:
        reg_set = {
            int(prot_b["resnums"][j])
            for i, j in struct_res["aligned_pairs"]
            if int(prot_a["resnums"][i]) in result.highlight_regions_a
        }
    else:
        reg_set = set()
    reg_indices = [i for i, rn in enumerate(resnums_ref) if reg_set and rn in reg_set]
    reg_spans = [
        {
            "start": s,
            "end": e,
            "resStart": resnums_ref[s],
            "resEnd": resnums_ref[e],
            "label": f"{resnums_ref[s]}–{resnums_ref[e]}" if s != e else f"{resnums_ref[s]}",
        }
        for s, e in _merge_contiguous_indices(reg_indices)
    ]

    active_site_spans: list[dict[str, Any]] = []
    if has_enzyme:
        for site in ref_prot.get("active_sites") or []:
            s_rn = int(site["start"])
            e_rn = int(site.get("end", s_rn))
            matched = [i for i, rn in enumerate(resnums_ref) if s_rn <= rn <= e_rn]
            if not matched:
                continue
            ms, me = matched[0], matched[-1]
            lbl = (
                f"{seq_ref[ms]}{resnums_ref[ms]}"
                if ms == me
                else f"{resnums_ref[ms]}–{resnums_ref[me]}"
            )
            active_site_spans.append({
                "start": ms,
                "end": me,
                "resStart": resnums_ref[ms],
                "resEnd": resnums_ref[me],
                "label": lbl,
                "desc": str(site.get("description") or "Active site"),
            })
    has_active_sites = len(active_site_spans) > 0

    tm_indices = [i for i in range(n_ref) if int(tm_pair_arr[i]) >= 0]
    tm_spans = [
        {"start": s, "end": e, "label": f"3D block {resnums_ref[s]}–{resnums_ref[e]}"}
        for s, e in _merge_contiguous_indices(tm_indices)
    ]

    kmer_spans = (
        [
            {
                "start": r["idx_a_start"] if is_ref_a else r["idx_b_start"],
                "end": r["idx_a_end"] if is_ref_a else r["idx_b_end"],
                "len": r["length"],
                "peptide": r["peptide"],
                "label": (
                    f"{r['peptide']} ({r['length']} AA, B:{r['pos_b']}–{r['pos_b_end']})"
                    if is_ref_a
                    else f"{r['peptide']} ({r['length']} AA, A:{r['pos_a']}–{r['pos_a_end']})"
                ),
            }
            for r in seq_res["kmers"]["exact_runs_6plus"]
        ]
        if has_allergen
        else []
    )

    motif_spans = (
        [
            {
                "rank": m["rank"],
                "start": m["idx_a_start"] if is_ref_a else m["idx_b_start"],
                "end": m["idx_a_end"] if is_ref_a else m["idx_b_end"],
                "resAStart": m["res_a"][0],
                "resAEnd": m["res_a"][-1],
                "resBStart": m["res_b"][0],
                "resBEnd": m["res_b"][-1],
                "seq_a": m["seq_a"],
                "seq_b": m["seq_b"],
                "res_a": f"{m['res_a'][0]}–{m['res_a'][-1]}",
                "res_b": f"{m['res_b'][0]}–{m['res_b'][-1]}",
                "eba": round(m["mean_eba"], 2),
                "cos": round(m["mean_cos"], 3),
                "dist": round(m["mean_dist_A"], 2),
                "ident": round(m["seq_ident_pct"], 1),
                "rsa": _num_or_none(m["mean_rsa_pct"], 0),
            }
            for m in plm_res["motifs_records"]
        ]
        if has_plm
        else []
    )

    fao_span = None
    if has_allergen and is_ref_a:
        fao_idx = seq_res["fao_80"].get("best_window_idx_a")
        if fao_idx is not None:
            fao_span = {
                "start": int(fao_idx[0]),
                "end": int(fao_idx[1]),
                "pct": round(float(seq_res["fao_80"]["max_80aa_identity_pct"]), 1),
            }

    has_rsa = bool(np.any(np.isfinite(ref_prot["rsa"][:n_ref])))
    has_ss = any(c in {"H", "G", "E"} for c in ref_prot["ss"][:n_ref])

    pairs_map: dict[str, Any] = {
        "tm": [_pair_label(tm_pair_arr, i) for i in range(n_ref)],
        "seqGlobal": [_pair_label(seq_global_pair_arr, i) for i in range(n_ref)],
        "seqLocal": [_pair_label(seq_local_pair_arr, i) for i in range(n_ref)],
    }
    if has_zerop and zerop_pair_arr is not None:
        pairs_map["zerop"] = [_pair_label(zerop_pair_arr, i) for i in range(n_ref)]
    if has_plm and plm_pair_arr is not None:
        pairs_map["plm"] = [_pair_label(plm_pair_arr, i) for i in range(n_ref)]

    return {
        "axisRole": axis_role,
        "partnerRole": partner_role,
        "protA": {
            "id": ref_prot["id"],
            "label": ref_prot["label"],
            "organism": ref_prot["organism"],
            "isAlphaFold": bool(ref_prot.get("is_alphafold", False)),
            "length": n_ref,
            "seq": seq_ref,
            "resnums": resnums_ref,
            "ss": ref_prot["ss"][:n_ref],
            "plddt": [_num_or_none(x, 1) for x in ref_prot["plddt"][:n_ref]],
            "rsa": [_num_or_none(x, 1) for x in ref_prot["rsa"][:n_ref]],
        },
        "protB": {
            "id": partner_prot["id"],
            "label": partner_prot["label"],
            "organism": partner_prot["organism"],
            "length": len(seq_partner),
        },
        "regionsLabel": result.regions_label if is_ref_a else f"{result.regions_label} (mapped A→B)",
        "summary": {
            "seqIdent": round(float(seq_res["global_identity_minlen_pct"]), 1),
            "fao80": round(float(seq_res["fao_80"]["max_80aa_identity_pct"]), 1) if has_allergen else None,
            "faoPos": bool(seq_res["fao_80"]["fao_who_80aa_positive"]) if has_allergen else False,
            "tmMax": round(float(struct_res["tm_max"]), 3),
            "rmsd": round(float(struct_res["rmsd_A"]), 2),
            "plmFamily": plm_family_label,
            "ebaMean": round(float(plm_res["plm_mean_eba"]), 2) if has_plm else None,
            "plmNorm": round(float(plm_res["plm_aln"]["norm_score"]), 3) if has_plm else None,
            "zsMode": zs["mode"] if has_zero_shot else None,
            "zsMeanDllr": _num_or_none(zs["mean_dllr_substituted"], 2) if has_zero_shot else None,
            "zsDisruptivePct": _num_or_none(zs["frac_disruptive_2_pct"], 1) if has_zero_shot else None,
            "ecLevel": enzyme_res["ec"]["max_match_level"] if has_enzyme else None,
            "ecLabel": enzyme_res["ec"]["match_label"] if has_enzyme else None,
            "sharedRheaCount": len(enzyme_res["shared_rhea"]) if has_enzyme else None,
            "creepCos": _num_or_none(enzyme_res["creep"]["cosine_similarity"], 3) if has_creep else None,
            "zeropSwrev3d": _num_or_none(zerop_res["swrev3d"], 1) if has_zerop else None,
            "zeropLddt": _num_or_none(zerop_res["lddt"], 3) if has_zerop else None,
            "zeropTmPath": _num_or_none(zerop_res["tm_path"], 3) if has_zerop else None,
            "zeropFoldP": _num_or_none(zerop_res["sva"]["fold_p"], 3) if has_zerop else None,
            "zeropSfamP": _num_or_none(zerop_res["sva"]["sfam_p"], 3) if has_zerop else None,
            "zeropFamP": _num_or_none(zerop_res["sva"]["fam_p"], 3) if has_zerop else None,
            "zeropCrcSfam": bool(zerop_res["passes_crc_sfam"]) if has_zerop else False,
            "if1DeltaLl": _num_or_none(if1_res["delta_ll_b_on_a"], 3) if has_if1 else None,
            "if1MeanDllr": _num_or_none(if1_res["mean_if1_dllr"], 2) if has_if1 else None,
            "if1EncCos": _num_or_none(if1_res["encoder_global_cosine"], 3) if has_if1 else None,
            "cprMetric": conformal_res["metric"] if has_conformal else None,
            "cprProb": _num_or_none(conformal_res["p_calibrated"], 3) if has_conformal else None,
            "cprP0": _num_or_none(conformal_res["p0"], 3) if has_conformal else None,
            "cprP1": _num_or_none(conformal_res["p1"], 3) if has_conformal else None,
            "cprPval": _num_or_none(conformal_res["p_value"], 4) if has_conformal else None,
            "cprFdr": bool(conformal_res["passes_fdr"]) if has_conformal else False,
            "cprFnr": bool(conformal_res["passes_fnr"]) if has_conformal else False,
        },
        "flags": {
            "hasPlm": has_plm,
            "hasZeroShot": has_zero_shot,
            "hasEnzyme": has_enzyme,
            "hasActiveSites": has_active_sites,
            "hasCreep": has_creep,
            "hasAllergen": has_allergen,
            "hasZerop": has_zerop,
            "hasIf1": has_if1,
            "hasConformal": has_conformal,
            "hasRsa": has_rsa,
            "hasSs": has_ss,
            "hasRegions": len(reg_spans) > 0,
            "hasKmers": len(kmer_spans) > 0,
            "hasMotifs": len(motif_spans) > 0,
        },
        "tracks": {
            "ssRuns": _ss_runs(ref_prot["ss"][:n_ref]),
            "regions": reg_spans,
            "activeSites": active_site_spans,
            "tmSpans": tm_spans,
            "kmers": kmer_spans,
            "motifs": motif_spans,
            "faoWindow": fao_span,
            "blosumGlobal": [_num_or_none(x, 1) for x in blosum_global_1d],
            "blosumLocal": [_num_or_none(x, 1) for x in blosum_local_1d],
            "blosumMax": [_num_or_none(x, 1) for x in blosum_row_max],
            "winIdent": [_num_or_none(x, 1) for x in win_ident_1d],
            "distAligned": [_num_or_none(x, 2) for x in dist_aligned_1d],
            "distNearest": [_num_or_none(x, 2) for x in dist_nearest_1d],
            "simAligned": [_num_or_none(x, 3) for x in struct_aligned_sim],
            "simNearest": [_num_or_none(x, 3) for x in struct_nearest_sim],
            "ebaAligned": [_num_or_none(x, 2) for x in plm_eba_aln_1d] if plm_eba_aln_1d is not None else None,
            "ebaMax": [_num_or_none(x, 2) for x in eba_row_max] if eba_row_max is not None else None,
            "cosAligned": [_num_or_none(x, 3) for x in plm_cos_aln_1d] if plm_cos_aln_1d is not None else None,
            "cosMax": [_num_or_none(x, 3) for x in cos_row_max] if cos_row_max is not None else None,
            "zsDllr": [_num_or_none(x, 2) for x in zs["dllr_1d"][:n_ref]] if has_zero_shot else None,
            "zsEntropy": [_num_or_none(x, 2) for x in zs["entropy_1d"][:n_ref]] if has_zero_shot else None,
            "zeropCosAligned": [_num_or_none(x, 3) for x in zerop_cos_aln_1d] if zerop_cos_aln_1d is not None else None,
            "zeropCosMax": [_num_or_none(x, 3) for x in zerop_cos_max_1d] if zerop_cos_max_1d is not None else None,
            "if1Dllr": [_num_or_none(x, 2) for x in if1_res["if1_dllr_1d"][:n_ref]] if has_if1 else None,
            "if1Entropy": [_num_or_none(x, 2) for x in if1_res["if1_entropy_1d"][:n_ref]] if has_if1 else None,
            "consSeq": [_num_or_none(x, 3) for x in seq_norm],
            "consStruct": [_num_or_none(x, 3) for x in struct_norm],
            "consPlm": [_num_or_none(x, 3) for x in plm_norm] if plm_norm is not None else None,
        },
        "pairs": pairs_map,
    }


def build_pdbekb_widget_html(
    result: ComparisonResult,
    *,
    standalone: bool = False,
    widget_id: str | None = None,
    hide_header: bool = False,
    reference: Literal["A", "B"] = "A",
) -> str:
    """Build a self-contained interactive PDBe-KB (ProtVista/Nightingale)-style HTML/SVG/JS widget."""
    payload = build_pdbekb_payload(result, reference=reference)
    uid = widget_id or ("pdbekb_" + uuid.uuid4().hex[:10])
    data_json = json.dumps(payload, ensure_ascii=False).replace("</", "<\\/")
    header_display = "display:none;" if hide_header else ""
    partner_role = payload["partnerRole"]
    plm_fam = payload["summary"].get("plmFamily") or "pLM"
    zerop_option = '<option value="zerop">0p (Cα geometry)</option>' if payload["flags"]["hasZerop"] else ""
    plm_option = f'<option value="plm">pLM ({plm_fam} EBA)</option>' if payload["flags"]["hasPlm"] else ""
    if1_legend = (
        '<span><i class="pk-swatch" style="background:#b91c1c;"></i>ESM-IF1 3D ΔLLR (≤−2)</span>'
        if payload["flags"]["hasIf1"]
        else ""
    )
    zs_legend = (
        '<span><i class="pk-swatch" style="background:#dc2626;"></i>ΔLLR disruptive (≤−2)</span>'
        if payload["flags"]["hasZeroShot"]
        else ""
    )
    act_legend = (
        '<span><i class="pk-swatch" style="background:#f59e0b;"></i>Active site (UniProt)</span>'
        if payload["flags"]["hasActiveSites"]
        else ""
    )
    reg_lbl_esc = (
        result.regions_label.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    )
    reg_legend = (
        f'<span><i class="pk-swatch" style="background:#dc2626;"></i>{reg_lbl_esc}</span>'
        if payload["flags"]["hasRegions"]
        else ""
    )

    fragment = f"""<div id="{uid}" tabindex="0">
<style>
  #{uid} {{
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
    color: #1e293b;
    background: #ffffff;
    border: 1px solid #cbd5e1;
    border-radius: 10px;
    box-shadow: 0 2px 10px rgba(15, 23, 42, 0.06);
    overflow: hidden;
    position: relative;
    user-select: none;
    max-width: 1280px;
    margin: 0 auto;
    outline: none;
  }}
  #{uid} * {{ box-sizing: border-box; }}
  #{uid} .pk-header {{
    background: linear-gradient(135deg, #0b5d78 0%, #117a8b 100%);
    color: #ffffff;
    padding: 12px 16px;
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: space-between;
    gap: 10px;
    {header_display}
  }}
  #{uid} .pk-title {{ font-size: 15px; font-weight: 700; letter-spacing: 0.01em; }}
  #{uid} .pk-subtitle {{ font-size: 12px; opacity: 0.9; margin-top: 2px; }}
  #{uid} .pk-badges {{ display: flex; flex-wrap: wrap; gap: 6px; }}
  #{uid} .pk-badge {{
    background: rgba(255,255,255,0.16);
    border: 1px solid rgba(255,255,255,0.28);
    border-radius: 999px;
    padding: 3px 9px;
    font-size: 11.5px;
    font-weight: 600;
    white-space: nowrap;
  }}
  #{uid} .pk-badge.pos, #{uid} .pk-badge.warn {{ background: rgba(245, 158, 11, 0.34); border-color: rgba(253, 224, 71, 0.72); }}
  #{uid} .pk-badge.good {{ background: rgba(16, 185, 129, 0.30); border-color: rgba(110, 231, 183, 0.72); }}
  #{uid} .pk-badge.low {{ background: rgba(239, 68, 68, 0.30); border-color: rgba(252, 165, 165, 0.72); }}
  #{uid} .pk-toolbar {{
    background: #f8fafc;
    border-bottom: 1px solid #e2e8f0;
    padding: 8px 14px;
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 8px;
    font-size: 12px;
  }}
  #{uid} .pk-btn {{
    background: #ffffff;
    border: 1px solid #cbd5e1;
    border-radius: 6px;
    padding: 4px 9px;
    font-size: 12px;
    color: #1e293b;
    cursor: pointer;
    font-weight: 500;
    transition: background 0.12s, border-color 0.12s;
  }}
  #{uid} .pk-btn:hover {{ background: #e0f2fe; border-color: #0284c7; color: #0369a1; }}
  #{uid} .pk-btn.active {{ background: #0b5d78; border-color: #0b5d78; color: #ffffff; }}
  #{uid} .pk-select, #{uid} .pk-input {{
    border: 1px solid #cbd5e1;
    border-radius: 6px;
    padding: 4px 8px;
    font-size: 12px;
    background: #ffffff;
    color: #1e293b;
  }}
  #{uid} .pk-input {{ width: 195px; }}
  #{uid} .pk-sep {{ width: 1px; height: 20px; background: #cbd5e1; margin: 0 2px; }}
  #{uid} .pk-range-pill {{
    margin-left: auto;
    font-size: 11.5px;
    color: #475569;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
    background: #eef2f6;
    padding: 3px 8px;
    border-radius: 6px;
  }}
  #{uid} .pk-body {{ position: relative; background: #ffffff; }}
  #{uid} .pk-row {{ display: flex; align-items: stretch; border-bottom: 1px solid #edf2f7; }}
  #{uid} .pk-row.pk-nav-row {{ background: #f8fafc; border-bottom: 1px solid #cbd5e1; }}
  #{uid} .pk-row.pk-seq-row {{ background: #fcfdff; border-bottom: 2px solid #cbd5e1; }}
  #{uid} .pk-cat-row {{
    display: flex;
    align-items: center;
    background: #eef6f9;
    border-bottom: 1px solid #d5e5ec;
    padding: 5px 12px;
    cursor: pointer;
    font-size: 12px;
    font-weight: 700;
    color: #0b5d78;
    gap: 6px;
  }}
  #{uid} .pk-cat-row:hover {{ background: #e1f0f5; }}
  #{uid} .pk-cat-arrow {{ display: inline-block; width: 14px; text-align: center; transition: transform 0.15s; }}
  #{uid} .pk-cat-row.collapsed .pk-cat-arrow {{ transform: rotate(-90deg); }}
  #{uid} .pk-label-col {{
    width: 225px;
    min-width: 225px;
    padding: 4px 10px 4px 14px;
    border-right: 1px solid #e2e8f0;
    background: #f8fafc;
    display: flex;
    flex-direction: column;
    justify-content: center;
  }}
  #{uid} .pk-track-name {{ font-size: 11.8px; font-weight: 600; color: #1e293b; line-height: 1.25; }}
  #{uid} .pk-track-meta {{ font-size: 10.2px; color: #64748b; margin-top: 1px; }}
  #{uid} .pk-canvas-col {{ flex: 1; min-width: 320px; position: relative; overflow: hidden; }}
  #{uid} svg.pk-svg {{ display: block; width: 100%; }}
  #{uid} .pk-nav-svg {{ cursor: ew-resize; }}
  #{uid} .pk-track-svg {{ cursor: crosshair; }}
  #{uid} .pk-tooltip {{
    position: absolute;
    pointer-events: none;
    z-index: 40;
    background: rgba(15, 23, 42, 0.95);
    color: #f8fafc;
    border-radius: 8px;
    padding: 9px 11px;
    font-size: 11.5px;
    line-height: 1.42;
    box-shadow: 0 8px 24px rgba(15, 23, 42, 0.28);
    min-width: 250px;
    max-width: 330px;
    display: none;
  }}
  #{uid} .pk-tt-head {{
    font-weight: 700;
    font-size: 12.5px;
    border-bottom: 1px solid rgba(255,255,255,0.16);
    padding-bottom: 4px;
    margin-bottom: 5px;
    display: flex;
    justify-content: space-between;
    gap: 8px;
  }}
  #{uid} .pk-tt-grid {{ display: grid; grid-template-columns: auto 1fr; gap: 2px 10px; }}
  #{uid} .pk-tt-k {{ color: #94a3b8; }}
  #{uid} .pk-tt-v {{ color: #f8fafc; font-weight: 500; text-align: right; }}
  #{uid} .pk-inspector {{
    background: #f1f5f9;
    border-top: 1px solid #cbd5e1;
    padding: 8px 14px;
    font-size: 12px;
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: space-between;
    gap: 8px;
  }}
  #{uid} .pk-insp-items {{ display: flex; flex-wrap: wrap; gap: 10px; align-items: center; }}
  #{uid} .pk-insp-pill {{
    background: #ffffff;
    border: 1px solid #cbd5e1;
    border-radius: 6px;
    padding: 2px 8px;
    font-size: 11.5px;
  }}
  #{uid} .pk-legend-bar {{
    background: #ffffff;
    border-top: 1px solid #e2e8f0;
    padding: 6px 14px;
    font-size: 11px;
    color: #475569;
    display: flex;
    flex-wrap: wrap;
    gap: 12px;
    align-items: center;
  }}
  #{uid} .pk-swatch {{
    display: inline-block;
    width: 10px;
    height: 10px;
    border-radius: 2px;
    margin-right: 4px;
    vertical-align: -1px;
  }}
</style>
  <div class="pk-header">
    <div>
      <div class="pk-title" data-role="title"></div>
      <div class="pk-subtitle" data-role="subtitle"></div>
    </div>
    <div class="pk-badges" data-role="badges"></div>
  </div>
  <div class="pk-toolbar">
    <button class="pk-btn" data-action="reset">100%</button>
    <button class="pk-btn" data-action="zoom-in">Zoom +</button>
    <button class="pk-btn" data-action="zoom-out">Zoom −</button>
    <button class="pk-btn" data-action="zoom-reg" style="display:none;">{reg_lbl_esc}</button>
    <button class="pk-btn" data-action="zoom-active" style="display:none;">Active Sites</button>
    <button class="pk-btn" data-action="zoom-motif" style="display:none;">Motif #1</button>
    <div class="pk-sep"></div>
    <label style="color:#475569;">Pairing {partner_role}:</label>
    <select class="pk-select" data-role="pair-mode">
      <option value="tm">TM-align (3D)</option>
      {zerop_option}
      {plm_option}
      <option value="seqGlobal">Sequence (global)</option>
      <option value="seqLocal">Sequence (local SW)</option>
    </select>
    <button class="pk-btn active" data-action="toggle-aacolor">AA Colors</button>
    <div class="pk-sep"></div>
    <input class="pk-input" type="text" data-role="search" placeholder="Position (64) / motif (HGVT)" />
    <button class="pk-btn" data-action="export-svg">Export SVG</button>
    <span class="pk-range-pill" data-role="range-pill"></span>
  </div>
  <div class="pk-body" data-role="body">
    <div class="pk-tooltip" data-role="tooltip"></div>
  </div>
  <div class="pk-inspector" data-role="inspector">
    <span style="color:#64748b;">Hover over any track for residue details; click to pin a residue (step with ◀ ▶ keys). Scroll to zoom, drag to pan.</span>
  </div>
  <div class="pk-legend-bar">
    <span><i class="pk-swatch" style="background:#e11d48;"></i>α-helix (H)</span>
    <span><i class="pk-swatch" style="background:#f472b6;"></i>3₁₀-helix (G)</span>
    <span><i class="pk-swatch" style="background:#eab308;"></i>β-strand (E)</span>
    {reg_legend}
    {act_legend}
    <span><i class="pk-swatch" style="background:#0d9488;"></i>RSA exposed (≥20%)</span>
    <span><i class="pk-swatch" style="background:#0053d6;"></i>pLDDT &gt;90</span>
    <span><i class="pk-swatch" style="background:#65cbf3;"></i>70–90</span>
    <span><i class="pk-swatch" style="background:#ffdb13;"></i>50–70</span>
    <span><i class="pk-swatch" style="background:#ff7d45;"></i>&lt;50</span>
    <span><i class="pk-swatch" style="background:#059669;"></i>High (above threshold)</span>
    <span><i class="pk-swatch" style="background:#d97706;"></i>Moderate / twilight</span>
    <span><i class="pk-swatch" style="background:#dc2626;"></i>Low (below threshold)</span>
    {if1_legend}
    {zs_legend}
  </div>

<script>
(function() {{
  const DATA = {data_json};
  const root = document.getElementById("{uid}");
  if (!root) return;

  const NS = "http://www.w3.org/2000/svg";
  const N = DATA.protA.length;
  const AA3 = {{
    A:"Ala", R:"Arg", N:"Asn", D:"Asp", C:"Cys", Q:"Gln", E:"Glu", G:"Gly", H:"His", I:"Ile",
    L:"Leu", K:"Lys", M:"Met", F:"Phe", P:"Pro", S:"Ser", T:"Thr", W:"Trp", Y:"Tyr", V:"Val", X:"Xaa"
  }};
  const AA_COLOR = {{
    A:"#dbeafe", V:"#dbeafe", I:"#dbeafe", L:"#dbeafe", M:"#dbeafe", F:"#bfdbfe", W:"#bfdbfe", Y:"#c7d2fe",
    K:"#fecaca", R:"#fecaca", H:"#fde2e2",
    D:"#e9d5ff", E:"#e9d5ff",
    S:"#bbf7d0", T:"#bbf7d0", N:"#bbf7d0", Q:"#bbf7d0",
    C:"#fef08a", G:"#fed7aa", P:"#fde68a"
  }};
  const SS_NAME = {{ H:"α-helix (H)", G:"3₁₀-helix (G)", E:"β-strand (E)", C:"Loop / coil (C)" }};
  const MOTIF_COLORS = ["#ea580c", "#d97706", "#c026d3", "#7c3aed", "#2563eb"];

  const state = {{
    viewStart: 0,
    viewEnd: Math.max(0, N - 1),
    pairMode: "tm",
    colorAA: true,
    hoverIdx: -1,
    pinnedIdx: -1,
    searchHits: new Set(),
    collapsed: {{}},
    plotW: 820,
  }};

  const AXIS_ROLE = DATA.axisRole || "A";
  const PARTNER_ROLE = DATA.partnerRole || "B";

  // Header & metric badges (colored by similarity thresholds: good=high, warn=moderate, low=low)
  root.querySelector('[data-role="title"]').textContent =
    `${{DATA.protA.id}} (${{DATA.protA.label}})  vs.  ${{DATA.protB.id}} (${{DATA.protB.label}})`;
  root.querySelector('[data-role="subtitle"]').textContent =
    `Reference axis: Protein ${{AXIS_ROLE}} (${{N}} AA, ${{DATA.protA.organism}})  •  Compared vs. Protein ${{PARTNER_ROLE}} (${{DATA.protB.length}} AA, ${{DATA.protB.organism}})`;

  const badgesEl = root.querySelector('[data-role="badges"]');
  const s = DATA.summary;
  const badgeDefs = [
    {{ txt: `Seq. identity: ${{s.seqIdent}}%`, cls: s.seqIdent >= 35 ? "good" : (s.seqIdent >= 20 ? "warn" : "low") }},
    ...(DATA.flags.hasAllergen ? [{{ txt: `FAO/WHO 80-AA: ${{s.fao80}}%`, cls: s.faoPos ? "good" : ((s.fao80 ?? 0) >= 25 ? "warn" : "low") }}] : []),
    {{ txt: `TM-score: ${{s.tmMax}} (RMSD ${{s.rmsd}} Å)`, cls: s.tmMax >= 0.5 ? "good" : (s.tmMax >= 0.17 ? "warn" : "low") }},
    ...(DATA.flags.hasZerop && s.zeropFoldP !== null ? [{{ txt: `0p P(Fold): ${{s.zeropFoldP}} (Sfam: ${{s.zeropSfamP}})`, cls: s.zeropFoldP >= 0.8 ? "good" : (s.zeropFoldP >= 0.5 ? "warn" : "low") }}] : []),
    ...(DATA.flags.hasIf1 && s.if1DeltaLl !== null ? [{{ txt: `ESM-IF1 ΔLL: ${{s.if1DeltaLl}}`, cls: s.if1DeltaLl <= -0.5 ? "low" : (s.if1DeltaLl <= -0.2 ? "warn" : "good") }}] : []),
    ...(DATA.flags.hasConformal && s.cprProb !== null ? [{{ txt: `CPR P: ${{s.cprProb}} [${{s.cprP0}}–${{s.cprP1}}]`, cls: (s.cprFdr || s.cprProb >= 0.8) ? "good" : ((s.cprFnr || s.cprProb >= 0.5) ? "warn" : "low") }}] : []),
    ...(DATA.flags.hasPlm ? [{{ txt: `${{s.plmFamily || "pLM"}} EBA Z: ${{s.ebaMean}}`, cls: (s.ebaMean ?? 0) >= 2.0 ? "good" : ((s.ebaMean ?? 0) >= 1.0 ? "warn" : "low") }}] : []),
    ...(DATA.flags.hasZeroShot && s.zsMeanDllr !== null ? [{{ txt: `Mean ΔLLR: ${{s.zsMeanDllr}}`, cls: s.zsMeanDllr <= -2.0 ? "low" : (s.zsMeanDllr < -0.5 ? "warn" : "good") }}] : []),
    ...(DATA.flags.hasEnzyme && s.ecLevel !== null ? [{{ txt: `EC match: L${{s.ecLevel}}/4`, cls: s.ecLevel >= 3 ? "good" : (s.ecLevel >= 1 ? "warn" : "low") }}] : []),
    ...(DATA.flags.hasCreep && s.creepCos !== null ? [{{ txt: `CREEP cos: ${{s.creepCos}}`, cls: s.creepCos >= 0.7 ? "good" : (s.creepCos >= 0.4 ? "warn" : "low") }}] : []),
  ];
  badgeDefs.forEach(b => {{
    const span = document.createElement("span");
    span.className = "pk-badge " + b.cls;
    span.textContent = b.txt;
    badgesEl.appendChild(span);
  }});

  if (DATA.flags.hasRegions) root.querySelector('[data-action="zoom-reg"]').style.display = "";
  if (DATA.flags.hasActiveSites) root.querySelector('[data-action="zoom-active"]').style.display = "";
  if (DATA.flags.hasMotifs) root.querySelector('[data-action="zoom-motif"]').style.display = "";

  const bodyEl = root.querySelector('[data-role="body"]');
  const tooltipEl = root.querySelector('[data-role="tooltip"]');
  const inspectorEl = root.querySelector('[data-role="inspector"]');
  const rangePillEl = root.querySelector('[data-role="range-pill"]');

  function emit(eventName, detail) {{
    root.dispatchEvent(new CustomEvent(eventName, {{ detail, bubbles: true }}));
  }}

  function currentPair(idx) {{
    if (idx < 0 || idx >= N) return null;
    const arr = DATA.pairs[state.pairMode] || DATA.pairs.tm;
    return arr ? arr[idx] : null;
  }}

  function elSvg(tag, attrs, parent) {{
    const el = document.createElementNS(NS, tag);
    if (attrs) {{
      for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, String(v));
    }}
    if (parent) parent.appendChild(el);
    return el;
  }}

  function plddtColor(v) {{
    if (v === null || v === undefined) return "#cbd5e1";
    if (!DATA.protA.isAlphaFold) {{
      const t = Math.max(0, Math.min(1, (v - 10) / 70));
      return `rgb(${{Math.round(37 + 190*t)}}, ${{Math.round(99 + 90*(1-t))}}, ${{Math.round(235 - 150*t)}})`;
    }}
    if (v >= 90) return "#0053d6";
    if (v >= 70) return "#65cbf3";
    if (v >= 50) return "#ffdb13";
    return "#ff7d45";
  }}

  function distColor(d) {{
    if (d === null || d === undefined) return "#e2e8f0";
    if (d <= 1.5) return "#0f766e";
    if (d <= 2.5) return "#16a34a";
    if (d <= 4.0) return "#84cc16";
    if (d <= 6.0) return "#facc15";
    if (d <= 8.5) return "#fb923c";
    return "#f87171";
  }}

  function magmaColor(t) {{
    const x = Math.max(0, Math.min(1, t));
    const stops = [
      [15, 11, 40], [81, 18, 124], [183, 55, 121], [251, 136, 97], [252, 253, 191]
    ];
    const scaled = x * (stops.length - 1);
    const lo = Math.floor(scaled);
    const hi = Math.min(stops.length - 1, lo + 1);
    const f = scaled - lo;
    const c = [0, 1, 2].map(k => Math.round(stops[lo][k] + f * (stops[hi][k] - stops[lo][k])));
    return `rgb(${{c[0]}},${{c[1]}},${{c[2]}})`;
  }}

  function heatTeal(t) {{
    const x = Math.max(0, Math.min(1, t));
    const r = Math.round(241 - x * 228);
    const g = Math.round(245 - x * 97);
    const b = Math.round(249 - x * 113);
    return `rgb(${{r}},${{g}},${{b}})`;
  }}

  const SECTIONS = [
    {{
      id: "sec_struct_a",
      title: `Structure & Surface (Protein ${{AXIS_ROLE}})`,
      tracks: [
        ...(DATA.flags.hasSs ? [{{ id: "ss", name: "Secondary Structure", meta: "DSSP H-bonds (H, G, E, C)", h: 28 }}] : []),
        ...(DATA.flags.hasRsa ? [{{ id: "rsa", name: "Solvent Accessibility (RSA)", meta: "Shrake-Rupley (0–100%, 20% cutoff)", h: 42 }}] : []),
        {{ id: "plddt", name: DATA.protA.isAlphaFold ? "Confidence (pLDDT)" : "B-factor", meta: DATA.protA.isAlphaFold ? "AlphaFold DB (0–100)" : "Experimental B-factor (Å²)", h: 22 }},
        ...(DATA.flags.hasRegions ? [{{ id: "regions", name: `${{DATA.regionsLabel}} (${{AXIS_ROLE}})`, meta: `${{DATA.tracks.regions.length}} segments`, h: 26 }}] : []),
        ...(DATA.flags.hasActiveSites ? [{{ id: "active_sites", name: "Active Sites (UniProt)", meta: `${{DATA.tracks.activeSites.length}} catalytic sites in ${{AXIS_ROLE}} (click to focus)`, h: 26 }}] : []),
      ],
    }},
    {{
      id: "sec_seq",
      title: DATA.flags.hasAllergen ? "1. Sequence Similarity (BLOSUM62 & FAO/WHO)" : "1. Sequence Similarity (BLOSUM62)",
      tracks: [
        {{ id: "blosum", name: "BLOSUM62 (aligned)", meta: "Bars = global, line = local SW", h: 46 }},
        {{ id: "win_ident", name: "Local Identity (11-AA)", meta: DATA.flags.hasAllergen ? "0–100% + FAO/WHO 80-AA window (35%)" : "Centered 11-AA sliding identity (0–100%)", h: 44 }},
        ...(DATA.flags.hasKmers ? [{{ id: "kmers", name: "Exact Matches (≥ 6 AA)", meta: `${{DATA.tracks.kmers.length}} maximal runs (FAO/WHO)`, h: 26 }}] : []),
      ],
    }},
    {{
      id: "sec_3d",
      title: `2. 3D Structural Similarity (${{["TM-align", ...(DATA.flags.hasZerop ? ["0p Cα"] : []), ...(DATA.flags.hasIf1 ? ["ESM-IF1"] : [])].join(" / ")}})`,
      tracks: [
        {{ id: "sim3d", name: "3D Cα Proximity", meta: "1 / (1 + (d/5)²)  •  dashed = nearest Cα", h: 46 }},
        {{ id: "dist3d", name: "Cα Distance (Å)", meta: "Heatmap strip (≤2 Å teal → >8 Å coral)", h: 22 }},
        {{ id: "tm_blocks", name: "TM-align Aligned Blocks", meta: `${{DATA.tracks.tmSpans.length}} structural blocks`, h: 24 }},
        ...(DATA.flags.hasZerop ? [{{ id: "zerop_cos", name: "0p Cα Descriptor Cosine", meta: `55D ca_reflect (bars = 0p pair, line = max in ${{PARTNER_ROLE}})`, h: 42 }}] : []),
        ...(DATA.flags.hasIf1 ? [{{ id: "if1_dllr", name: "3D Inverse Folding (ESM-IF1 ΔLLR)", meta: "Backbone-conditioned substitution impact (dashed = −2)", h: 48 }}] : []),
      ],
    }},
    ...(DATA.flags.hasPlm ? [{{
      id: "sec_plm",
      title: `3. pLM Similarity (${{DATA.summary.plmFamily || "pLM"}} & EBA Z-Score)`,
      tracks: [
        {{ id: "eba", name: "pLM EBA Z-Score", meta: `Bars = local pLM, line = max in ${{PARTNER_ROLE}} (Z=2)`, h: 50 }},
        {{ id: "cos", name: "pLM Cosine Similarity", meta: `Per-residue cosine (aligned / max in ${{PARTNER_ROLE}})`, h: 22 }},
        ...(DATA.flags.hasZeroShot ? [{{ id: "zs_dllr", name: "Zero-Shot Impact (ΔLLR)", meta: `Substitutions in ${{PARTNER_ROLE}} vs ${{AXIS_ROLE}} (${{DATA.summary.zsMode}}, dashed = −2)`, h: 50 }}] : []),
        ...(DATA.flags.hasMotifs ? [{{ id: "motifs", name: "Top 5 pLM Motifs", meta: "Click a block to zoom in", h: 34 }}] : []),
      ],
    }}] : []),
    {{
      id: "sec_cons",
      title: "Cross-Layer Consensus Overview",
      tracks: [
        {{
          id: "consensus",
          name: DATA.flags.hasPlm ? "Consensus (Seq / 3D / pLM)" : "Consensus (Seq / 3D)",
          meta: DATA.flags.hasPlm ? "3 aligned normalized heatmaps (0 to 1)" : "2 aligned normalized heatmaps (0 to 1)",
          h: DATA.flags.hasPlm ? 46 : 34,
        }},
      ],
    }},
  ];

  const svgMap = {{}};
  const crosshairEls = [];

  function makeRow(labelName, labelMeta, height, rowClass, trackId) {{
    const row = document.createElement("div");
    row.className = "pk-row " + (rowClass || "");
    const lcol = document.createElement("div");
    lcol.className = "pk-label-col";
    const tn = document.createElement("div");
    tn.className = "pk-track-name";
    tn.textContent = labelName;
    lcol.appendChild(tn);
    if (labelMeta) {{
      const tm = document.createElement("div");
      tm.className = "pk-track-meta";
      tm.textContent = labelMeta;
      lcol.appendChild(tm);
    }}
    const ccol = document.createElement("div");
    ccol.className = "pk-canvas-col";
    const svg = elSvg("svg", {{ class: "pk-svg " + (trackId === "nav" ? "pk-nav-svg" : "pk-track-svg"), height: height }});
    ccol.appendChild(svg);
    row.appendChild(lcol);
    row.appendChild(ccol);
    bodyEl.appendChild(row);
    svgMap[trackId] = {{ svg, h: height, row, ccol, lcol }};
    return row;
  }}

  makeRow("Navigation Overview", `Full chain ${{AXIS_ROLE}} (${{DATA.protA.resnums[0]}}–${{DATA.protA.resnums[N-1]}})`, 46, "pk-nav-row", "nav");
  makeRow(`Sequence ${{AXIS_ROLE}} / Paired ${{PARTNER_ROLE}}`, "Residue axis + letters on zoom", 60, "pk-seq-row", "seq");

  SECTIONS.forEach(sec => {{
    const cat = document.createElement("div");
    cat.className = "pk-cat-row";
    cat.innerHTML = `<span class="pk-cat-arrow">▾</span><span>${{sec.title}}</span>`;
    bodyEl.appendChild(cat);
    const rows = [];
    sec.tracks.forEach(t => {{
      rows.push(makeRow(t.name, t.meta, t.h, "", t.id));
    }});
    cat.addEventListener("click", () => {{
      const isCol = cat.classList.toggle("collapsed");
      state.collapsed[sec.id] = isCol;
      rows.forEach(r => r.style.display = isCol ? "none" : "flex");
    }});
  }});

  function visibleCount() {{ return Math.max(1, state.viewEnd - state.viewStart + 1); }}
  function idxToX(idx) {{ return ((idx - state.viewStart) / visibleCount()) * state.plotW; }}
  function resWidth() {{ return state.plotW / visibleCount(); }}
  function xToIdx(x) {{
    const frac = Math.max(0, Math.min(0.999999, x / Math.max(1, state.plotW)));
    return Math.min(N - 1, Math.max(0, Math.floor(state.viewStart + frac * visibleCount())));
  }}

  function setView(sIdx, eIdx) {{
    let s = Math.max(0, Math.min(N - 1, Math.round(sIdx)));
    let e = Math.max(0, Math.min(N - 1, Math.round(eIdx)));
    if (e < s) {{ const tmp = s; s = e; e = tmp; }}
    const minWin = Math.min(N, 12);
    if (e - s + 1 < minWin) {{
      const mid = 0.5 * (s + e);
      s = Math.max(0, Math.round(mid - minWin / 2));
      e = Math.min(N - 1, s + minWin - 1);
      s = Math.max(0, e - minWin + 1);
    }}
    state.viewStart = s;
    state.viewEnd = e;
    renderAll();
  }}

  function renderNav() {{
    const {{ svg, h }} = svgMap["nav"];
    svg.innerHTML = "";
    const W = state.plotW;
    svg.setAttribute("viewBox", `0 0 ${{W}} ${{h}}`);

    const sparkArr = DATA.flags.hasPlm ? DATA.tracks.ebaMax : DATA.tracks.simNearest;
    const maxVal = DATA.flags.hasPlm ? Math.max(3.5, ...sparkArr.map(v => v ?? 0)) : 1.0;
    const sparkFill = DATA.flags.hasPlm ? "rgba(147, 51, 234, 0.16)" : "rgba(22, 163, 74, 0.18)";
    const sparkStroke = DATA.flags.hasPlm ? "#9333ea" : "#16a34a";

    let pts = `0,${{h-6}} `;
    for (let i = 0; i < N; i++) {{
      const x = ((i + 0.5) / N) * W;
      const v = Math.max(0, (sparkArr[i] ?? 0) / maxVal);
      const y = (h - 8) - v * (h - 20);
      pts += `${{x.toFixed(1)}},${{y.toFixed(1)}} `;
    }}
    pts += `${{W}},${{h-6}}`;
    elSvg("polygon", {{ points: pts, fill: sparkFill, stroke: sparkStroke, "stroke-width": 1 }}, svg);

    DATA.tracks.regions.forEach(reg => {{
      const x = (reg.start / N) * W;
      const w = Math.max(2, ((reg.end - reg.start + 1) / N) * W);
      elSvg("rect", {{ x, y: h - 7, width: w, height: 5, fill: "#dc2626", opacity: 0.85, rx: 1 }}, svg);
    }});
    (DATA.tracks.activeSites || []).forEach(site => {{
      const x = ((site.start + 0.5) / N) * W;
      elSvg("circle", {{ cx: x, cy: h - 11, r: 3, fill: "#f59e0b", stroke: "#0f766e", "stroke-width": 0.9 }}, svg);
    }});

    const bx = (state.viewStart / N) * W;
    const bw = Math.max(8, ((state.viewEnd - state.viewStart + 1) / N) * W);
    elSvg("rect", {{ x: 0, y: 0, width: bx, height: h, fill: "rgba(15,23,42,0.12)" }}, svg);
    elSvg("rect", {{ x: bx + bw, y: 0, width: Math.max(0, W - bx - bw), height: h, fill: "rgba(15,23,42,0.12)" }}, svg);
    elSvg("rect", {{ x: bx, y: 2, width: bw, height: h - 4, fill: "rgba(14, 165, 233, 0.16)", stroke: "#0284c7", "stroke-width": 1.6, rx: 3 }}, svg);
    elSvg("rect", {{ x: Math.max(0, bx - 3), y: 10, width: 6, height: h - 20, fill: "#0284c7", rx: 2 }}, svg);
    elSvg("rect", {{ x: Math.min(W - 6, bx + bw - 3), y: 10, width: 6, height: h - 20, fill: "#0284c7", rx: 2 }}, svg);

    const tL = elSvg("text", {{ x: 4, y: 12, "font-size": 10, fill: "#475569" }}, svg);
    tL.textContent = String(DATA.protA.resnums[0]);
    const tR = elSvg("text", {{ x: W - 4, y: 12, "font-size": 10, fill: "#475569", "text-anchor": "end" }}, svg);
    tR.textContent = String(DATA.protA.resnums[N - 1]);
  }}

  function renderSeq() {{
    const {{ svg, h }} = svgMap["seq"];
    svg.innerHTML = "";
    const W = state.plotW;
    svg.setAttribute("viewBox", `0 0 ${{W}} ${{h}}`);
    const rw = resWidth();
    const s = state.viewStart, e = state.viewEnd;

    const targetTicks = Math.max(4, Math.floor(W / 75));
    const rawStep = visibleCount() / targetTicks;
    const niceSteps = [1, 2, 5, 10, 20, 25, 50, 100, 200, 500];
    const step = niceSteps.find(st => st >= rawStep) || 500;
    elSvg("line", {{ x1: 0, y1: 18, x2: W, y2: 18, stroke: "#cbd5e1", "stroke-width": 1 }}, svg);
    for (let i = s; i <= e; i++) {{
      const rn = DATA.protA.resnums[i];
      if (Math.abs(rn) % step === 0 || i === s || i === e) {{
        const x = idxToX(i) + rw * 0.5;
        elSvg("line", {{ x1: x, y1: 13, x2: x, y2: 18, stroke: "#64748b", "stroke-width": 1 }}, svg);
        if (x > 16 && x < W - 16) {{
          const tx = elSvg("text", {{ x, y: 11, "font-size": 10, fill: "#475569", "text-anchor": "middle" }}, svg);
          tx.textContent = String(rn);
        }}
      }}
    }}

    const pairArr = DATA.pairs[state.pairMode] || DATA.pairs.tm;
    const showLetters = rw >= 9.5;
    const yA = 21, hA = 16, yB = 40, hB = 16;

    for (let i = s; i <= e; i++) {{
      const x = idxToX(i);
      const aaA = DATA.protA.seq[i];
      const isHit = state.searchHits.has(i);
      const fillA = isHit ? "#fde047" : (state.colorAA ? (AA_COLOR[aaA] || "#f1f5f9") : "#f1f5f9");
      elSvg("rect", {{ x, y: yA, width: Math.max(0.8, rw - (showLetters ? 0.6 : 0)), height: hA, fill: fillA, stroke: isHit ? "#ca8a04" : "none", "stroke-width": isHit ? 1 : 0 }}, svg);
      if (showLetters) {{
        const t = elSvg("text", {{
          x: x + rw * 0.5, y: yA + 12, "font-size": Math.min(11.5, rw * 0.72),
          "font-family": "ui-monospace, SFMono-Regular, Menlo, Consolas, monospace",
          "font-weight": 700, fill: "#0f172a", "text-anchor": "middle"
        }}, svg);
        t.textContent = aaA;
      }}

      const pB = pairArr[i];
      if (pB) {{
        const aaB = pB[0];
        const bScore = pB[2];
        const isIdent = aaB === aaA;
        const fillB = isIdent ? "#bbf7d0" : (bScore > 0 ? "#e0f2fe" : "#f1f5f9");
        elSvg("rect", {{ x, y: yB, width: Math.max(0.8, rw - (showLetters ? 0.6 : 0)), height: hB, fill: fillB }}, svg);
        if (showLetters) {{
          const tb = elSvg("text", {{
            x: x + rw * 0.5, y: yB + 12, "font-size": Math.min(11, rw * 0.7),
            "font-family": "ui-monospace, SFMono-Regular, Menlo, Consolas, monospace",
            "font-weight": isIdent ? 700 : 500,
            fill: isIdent ? "#166534" : (bScore > 0 ? "#0369a1" : "#64748b"),
            "text-anchor": "middle"
          }}, svg);
          tb.textContent = aaB;
        }}
      }} else {{
        elSvg("rect", {{ x, y: yB + 6, width: Math.max(0.8, rw), height: 3, fill: "#e2e8f0" }}, svg);
      }}
    }}
    addOverlayGuides(svg, h);
  }}

  function addOverlayGuides(svg, h) {{
    if (state.pinnedIdx >= state.viewStart && state.pinnedIdx <= state.viewEnd) {{
      const x = idxToX(state.pinnedIdx);
      elSvg("rect", {{ x, y: 0, width: Math.max(2, resWidth()), height: h, fill: "rgba(234, 88, 12, 0.22)", stroke: "#ea580c", "stroke-width": 1 }}, svg);
    }}
    const g = elSvg("g", {{ "data-role": "crosshair", visibility: "hidden" }}, svg);
    elSvg("rect", {{ x: 0, y: 0, width: 2, height: h, fill: "rgba(2, 132, 199, 0.22)", stroke: "#0284c7", "stroke-width": 0.9 }}, g);
    crosshairEls.push({{ g, h }});
  }}

  function renderTrack(tid) {{
    const entry = svgMap[tid];
    if (!entry) return;
    const {{ svg, h }} = entry;
    svg.innerHTML = "";
    const W = state.plotW;
    svg.setAttribute("viewBox", `0 0 ${{W}} ${{h}}`);
    const rw = resWidth();
    const s = state.viewStart, e = state.viewEnd;

    if (["rsa", "blosum", "win_ident", "sim3d", "zerop_cos", "if1_dllr", "eba", "zs_dllr"].includes(tid)) {{
      DATA.tracks.regions.forEach(reg => {{
        const es = Math.max(s, reg.start), ee = Math.min(e, reg.end);
        if (es <= ee) {{
          elSvg("rect", {{ x: idxToX(es), y: 0, width: (ee - es + 1) * rw, height: h, fill: "rgba(250, 204, 21, 0.14)" }}, svg);
        }}
      }});
    }}

    if (tid === "ss") {{
      elSvg("line", {{ x1: 0, y1: h / 2, x2: W, y2: h / 2, stroke: "#cbd5e1", "stroke-width": 2 }}, svg);
      DATA.tracks.ssRuns.forEach(r => {{
        const rs = Math.max(s, r.start), re = Math.min(e, r.end);
        if (rs > re) return;
        const x = idxToX(rs), w = Math.max(2.5, (re - rs + 1) * rw);
        if (r.type === "H" || r.type === "G") {{
          const col = r.type === "H" ? "#e11d48" : "#f472b6";
          elSvg("rect", {{ x, y: 6, width: w, height: h - 12, rx: 6, fill: col, opacity: 0.9 }}, svg);
          if (w > 22) {{
            const t = elSvg("text", {{ x: x + w / 2, y: h / 2 + 3.5, "font-size": 9.5, fill: "#fff", "font-weight": 700, "text-anchor": "middle" }}, svg);
            t.textContent = r.type === "H" ? "α" : "3₁₀";
          }}
        }} else if (r.type === "E") {{
          const tip = Math.min(8, w * 0.35);
          const pts = `${{x}},7 ${{x + w - tip}},7 ${{x + w}},${{h/2}} ${{x + w - tip}},${{h-7}} ${{x}},${{h-7}}`;
          elSvg("polygon", {{ points: pts, fill: "#eab308", stroke: "#ca8a04", "stroke-width": 0.7 }}, svg);
        }}
      }});
    }}
    else if (tid === "rsa") {{
      const y20 = h - 4 - (20 / 100) * (h - 8);
      elSvg("line", {{ x1: 0, y1: y20, x2: W, y2: y20, stroke: "#94a3b8", "stroke-dasharray": "3,3", "stroke-width": 1 }}, svg);
      for (let i = s; i <= e; i++) {{
        const v = DATA.protA.rsa[i];
        if (v === null || v === undefined) continue;
        const bh = (v / 100) * (h - 8);
        const col = v >= 20 ? "#0d9488" : "#94a3b8";
        elSvg("rect", {{ x: idxToX(i), y: h - 4 - bh, width: Math.max(0.9, rw - 0.3), height: bh, fill: col, opacity: 0.88 }}, svg);
      }}
    }}
    else if (tid === "plddt") {{
      for (let i = s; i <= e; i++) {{
        elSvg("rect", {{ x: idxToX(i), y: 4, width: Math.max(0.9, rw + 0.15), height: h - 8, fill: plddtColor(DATA.protA.plddt[i]) }}, svg);
      }}
    }}
    else if (tid === "regions") {{
      DATA.tracks.regions.forEach(reg => {{
        const es = Math.max(s, reg.start), ee = Math.min(e, reg.end);
        if (es > ee) return;
        const x = idxToX(es), w = Math.max(3, (ee - es + 1) * rw);
        const rect = elSvg("rect", {{ x, y: 5, width: w, height: h - 10, rx: 4, fill: "#dc2626", opacity: 0.9, style: "cursor:pointer;" }}, svg);
        rect.addEventListener("click", (ev) => {{
          ev.stopPropagation();
          setView(reg.start - 5, reg.end + 5);
          emit("ppc:range-select", {{ kind: "region", resAStart: reg.resStart, resAEnd: reg.resEnd, label: reg.label }});
        }});
        if (w > reg.label.length * 6.2 + 6) {{
          const t = elSvg("text", {{ x: x + w / 2, y: h / 2 + 3.5, "font-size": 9.5, fill: "#fff", "font-weight": 600, "text-anchor": "middle", "pointer-events": "none" }}, svg);
          t.textContent = reg.label;
        }}
      }});
    }}
    else if (tid === "active_sites" && DATA.flags.hasActiveSites) {{
      elSvg("line", {{ x1: 0, y1: h / 2, x2: W, y2: h / 2, stroke: "#e2e8f0", "stroke-width": 1.5 }}, svg);
      DATA.tracks.activeSites.forEach(site => {{
        const ss = Math.max(s, site.start), se = Math.min(e, site.end);
        if (ss > se) return;
        const cx = idxToX(ss) + Math.max(2, (se - ss + 1) * rw) / 2;
        const cy = h / 2;
        const r = 7;
        const pts = `${{cx}},${{cy - r}} ${{cx + r}},${{cy}} ${{cx}},${{cy + r}} ${{cx - r}},${{cy}}`;
        const poly = elSvg("polygon", {{ points: pts, fill: "#f59e0b", stroke: "#0f766e", "stroke-width": 1.4, style: "cursor:pointer;" }}, svg);
        poly.addEventListener("click", (ev) => {{
          ev.stopPropagation();
          setView(site.start - 10, site.end + 10);
          emit("ppc:range-select", {{ kind: "active-site", resAStart: site.resStart, resAEnd: site.resEnd, label: site.label }});
        }});
        if (rw >= 6) {{
          const t = elSvg("text", {{ x: cx + r + 3, y: cy + 3.5, "font-size": 9.2, fill: "#0f766e", "font-weight": 700, "pointer-events": "none" }}, svg);
          t.textContent = site.label;
        }}
      }});
    }}
    else if (tid === "blosum") {{
      const yZero = h * 0.66;
      const yFour = yZero - (4 / 9) * (yZero - 4);
      elSvg("line", {{ x1: 0, y1: yZero, x2: W, y2: yZero, stroke: "#d97706", "stroke-dasharray": "3,3", "stroke-width": 1 }}, svg);
      elSvg("line", {{ x1: 0, y1: yFour, x2: W, y2: yFour, stroke: "#059669", "stroke-dasharray": "3,3", "stroke-width": 0.9 }}, svg);
      for (let i = s; i <= e; i++) {{
        const v = DATA.tracks.blosumGlobal[i];
        if (v === null || v === undefined) continue;
        const clamped = Math.max(-4, Math.min(9, v));
        const px = (clamped / 9) * (yZero - 4);
        if (clamped >= 0) {{
          const col = clamped >= 4 ? "#059669" : "#d97706";
          elSvg("rect", {{ x: idxToX(i), y: yZero - px, width: Math.max(0.9, rw - 0.3), height: px, fill: col, opacity: 0.82 }}, svg);
        }} else {{
          const nh = (-clamped / 4) * (h - yZero - 3);
          elSvg("rect", {{ x: idxToX(i), y: yZero, width: Math.max(0.9, rw - 0.3), height: nh, fill: "#dc2626", opacity: 0.78 }}, svg);
        }}
      }}
      let pathD = "";
      let open = false;
      for (let i = s; i <= e; i++) {{
        const v = DATA.tracks.blosumLocal[i];
        if (v === null || v === undefined) {{ open = false; continue; }}
        const x = idxToX(i) + rw * 0.5;
        const clamped = Math.max(-4, Math.min(9, v));
        const y = clamped >= 0 ? yZero - (clamped / 9) * (yZero - 4) : yZero + (-clamped / 4) * (h - yZero - 3);
        pathD += (open ? "L" : "M") + `${{x.toFixed(1)}},${{y.toFixed(1)}} `;
        open = true;
      }}
      if (pathD) elSvg("path", {{ d: pathD, fill: "none", stroke: "#0f172a", "stroke-width": 1.3 }}, svg);
    }}
    else if (tid === "win_ident") {{
      if (DATA.flags.hasAllergen) {{
        const fw = DATA.tracks.faoWindow;
        if (fw) {{
          const fs = Math.max(s, fw.start), fe = Math.min(e, fw.end);
          if (fs <= fe) {{
            elSvg("rect", {{ x: idxToX(fs), y: 2, width: (fe - fs + 1) * rw, height: h - 4, fill: "rgba(245, 158, 11, 0.16)", stroke: "#f59e0b", "stroke-dasharray": "3,2", "stroke-width": 1 }}, svg);
          }}
        }}
      }}
      const y20 = h - 4 - 0.20 * (h - 8);
      const y35 = h - 4 - 0.35 * (h - 8);
      elSvg("line", {{ x1: 0, y1: y20, x2: W, y2: y20, stroke: "#d97706", "stroke-dasharray": "3,3", "stroke-width": 0.9 }}, svg);
      elSvg("line", {{ x1: 0, y1: y35, x2: W, y2: y35, stroke: "#059669", "stroke-dasharray": "4,3", "stroke-width": 1.0 }}, svg);
      for (let i = s; i <= e; i++) {{
        const v = DATA.tracks.winIdent[i] ?? 0;
        const bh = (v / 100) * (h - 8);
        const col = v >= 35 ? "#059669" : (v >= 20 ? "#d97706" : "#dc2626");
        elSvg("rect", {{ x: idxToX(i), y: h - 4 - bh, width: Math.max(0.9, rw - 0.25), height: bh, fill: col, opacity: 0.78 }}, svg);
      }}
    }}
    else if (tid === "kmers") {{
      DATA.tracks.kmers.forEach(km => {{
        const ks = Math.max(s, km.start), ke = Math.min(e, km.end);
        if (ks > ke) return;
        const x = idxToX(ks), w = Math.max(3, (ke - ks + 1) * rw);
        const col = km.len >= 8 ? "#b91c1c" : "#d97706";
        elSvg("rect", {{ x, y: 5, width: w, height: h - 10, rx: 4, fill: col, opacity: 0.9 }}, svg);
        if (w > km.peptide.length * 6.2 + 6) {{
          const t = elSvg("text", {{ x: x + w / 2, y: h / 2 + 3.5, "font-size": 9.5, fill: "#fff", "font-weight": 700, "text-anchor": "middle" }}, svg);
          t.textContent = km.peptide;
        }}
      }});
    }}
    else if (tid === "sim3d") {{
      const y05 = h - 4 - 0.5 * (h - 8);
      const y0735 = h - 4 - 0.735 * (h - 8);
      elSvg("line", {{ x1: 0, y1: y05, x2: W, y2: y05, stroke: "#d97706", "stroke-dasharray": "3,3", "stroke-width": 0.95 }}, svg);
      elSvg("line", {{ x1: 0, y1: y0735, x2: W, y2: y0735, stroke: "#059669", "stroke-dasharray": "3,3", "stroke-width": 0.95 }}, svg);
      let nearD = "";
      for (let i = s; i <= e; i++) {{
        const v = DATA.tracks.simNearest[i] ?? 0;
        const x = idxToX(i) + rw * 0.5;
        const y = h - 4 - v * (h - 8);
        nearD += (i === s ? "M" : "L") + `${{x.toFixed(1)}},${{y.toFixed(1)}} `;
      }}
      elSvg("path", {{ d: nearD, fill: "none", stroke: "#64748b", "stroke-width": 1.2, "stroke-dasharray": "3,2", opacity: 0.65 }}, svg);
      for (let i = s; i <= e; i++) {{
        const v = DATA.tracks.simAligned[i];
        if (v === null || v === undefined) continue;
        const bh = v * (h - 8);
        const col = v >= 0.735 ? "#059669" : (v >= 0.5 ? "#d97706" : "#dc2626");
        elSvg("rect", {{ x: idxToX(i), y: h - 4 - bh, width: Math.max(0.9, rw - 0.25), height: bh, fill: col, opacity: 0.84 }}, svg);
      }}
    }}
    else if (tid === "dist3d") {{
      for (let i = s; i <= e; i++) {{
        elSvg("rect", {{ x: idxToX(i), y: 4, width: Math.max(0.9, rw + 0.15), height: h - 8, fill: distColor(DATA.tracks.distAligned[i]) }}, svg);
      }}
    }}
    else if (tid === "tm_blocks") {{
      elSvg("line", {{ x1: 0, y1: h / 2, x2: W, y2: h / 2, stroke: "#e2e8f0", "stroke-width": 2 }}, svg);
      DATA.tracks.tmSpans.forEach(sp => {{
        const ss = Math.max(s, sp.start), se = Math.min(e, sp.end);
        if (ss > se) return;
        const x = idxToX(ss), w = Math.max(2.5, (se - ss + 1) * rw);
        elSvg("rect", {{ x, y: 6, width: w, height: h - 12, rx: 3, fill: "#15803d", opacity: 0.85 }}, svg);
      }});
    }}
    else if (tid === "zerop_cos" && DATA.flags.hasZerop) {{
      const zMax = DATA.tracks.zeropCosMax;
      const zAln = DATA.tracks.zeropCosAligned;
      const yMin = -0.2, yMax = 1.0;
      const mapY = (val) => h - 4 - ((Math.max(yMin, Math.min(yMax, val)) - yMin) / (yMax - yMin)) * (h - 8);
      const y0 = mapY(0.0);
      elSvg("line", {{ x1: 0, y1: y0, x2: W, y2: y0, stroke: "#cbd5e1", "stroke-width": 0.9 }}, svg);
      elSvg("line", {{ x1: 0, y1: mapY(0.2), x2: W, y2: mapY(0.2), stroke: "#d97706", "stroke-dasharray": "3,3", "stroke-width": 0.9 }}, svg);
      elSvg("line", {{ x1: 0, y1: mapY(0.5), x2: W, y2: mapY(0.5), stroke: "#059669", "stroke-dasharray": "3,3", "stroke-width": 0.95 }}, svg);
      let maxD = "";
      for (let i = s; i <= e; i++) {{
        const x = idxToX(i) + rw * 0.5;
        const y = mapY(zMax[i] ?? 0);
        maxD += (i === s ? "M" : "L") + `${{x.toFixed(1)}},${{y.toFixed(1)}} `;
      }}
      elSvg("path", {{ d: maxD, fill: "none", stroke: "#64748b", "stroke-width": 1.15, opacity: 0.55 }}, svg);
      for (let i = s; i <= e; i++) {{
        const v = zAln[i];
        if (v === null || v === undefined) continue;
        const yv = mapY(v);
        const col = v >= 0.5 ? "#059669" : (v >= 0.2 ? "#d97706" : "#dc2626");
        if (v >= 0) {{
          elSvg("rect", {{ x: idxToX(i), y: yv, width: Math.max(0.9, rw - 0.25), height: Math.max(1, y0 - yv), fill: col, opacity: 0.84 }}, svg);
        }} else {{
          elSvg("rect", {{ x: idxToX(i), y: y0, width: Math.max(0.9, rw - 0.25), height: Math.max(1, yv - y0), fill: "#dc2626", opacity: 0.78 }}, svg);
        }}
      }}
    }}
    else if (tid === "if1_dllr" && DATA.flags.hasIf1) {{
      const dllrArr = DATA.tracks.if1Dllr;
      const yMin = -8.0, yMax = 4.0;
      const mapY = (val) => h - 4 - ((Math.max(yMin, Math.min(yMax, val)) - yMin) / (yMax - yMin)) * (h - 8);
      const y0 = mapY(0.0);
      elSvg("line", {{ x1: 0, y1: y0, x2: W, y2: y0, stroke: "#94a3b8", "stroke-width": 1 }}, svg);
      elSvg("line", {{ x1: 0, y1: mapY(-2.0), x2: W, y2: mapY(-2.0), stroke: "#ef4444", "stroke-dasharray": "4,3", "stroke-width": 1 }}, svg);
      elSvg("line", {{ x1: 0, y1: mapY(-4.0), x2: W, y2: mapY(-4.0), stroke: "#b91c1c", "stroke-dasharray": "2,3", "stroke-width": 0.8, opacity: 0.7 }}, svg);
      for (let i = s; i <= e; i++) {{
        const v = dllrArr[i];
        if (v === null || v === undefined) continue;
        const x = idxToX(i);
        const bw = Math.max(1.0, rw - 0.25);
        if (v === 0) {{
          elSvg("rect", {{ x, y: y0 - 0.8, width: bw, height: 1.6, fill: "#cbd5e1" }}, svg);
        }} else if (v < 0) {{
          const yv = mapY(v);
          const col = v <= -4.0 ? "#b91c1c" : (v <= -2.0 ? "#ef4444" : "#fca5a5");
          elSvg("rect", {{ x, y: y0, width: bw, height: Math.max(1.2, yv - y0), fill: col, opacity: 0.9 }}, svg);
        }} else {{
          const yv = mapY(v);
          const col = v >= 1.0 ? "#16a34a" : "#86efac";
          elSvg("rect", {{ x, y: yv, width: bw, height: Math.max(1.2, y0 - yv), fill: col, opacity: 0.88 }}, svg);
        }}
      }}
    }}
    else if (tid === "eba" && DATA.flags.hasPlm) {{
      const eMaxArr = DATA.tracks.ebaMax;
      const eAlnArr = DATA.tracks.ebaAligned;
      const yMin = -1.0, yMax = Math.max(4.5, ...eMaxArr.map(v => v ?? 0));
      const mapY = (val) => h - 4 - ((Math.max(yMin, Math.min(yMax, val)) - yMin) / (yMax - yMin)) * (h - 8);

      elSvg("line", {{ x1: 0, y1: mapY(1.0), x2: W, y2: mapY(1.0), stroke: "#d97706", "stroke-dasharray": "3,3", "stroke-width": 0.9 }}, svg);
      elSvg("line", {{ x1: 0, y1: mapY(2.0), x2: W, y2: mapY(2.0), stroke: "#059669", "stroke-dasharray": "4,3", "stroke-width": 1 }}, svg);
      const y0 = mapY(0.0);
      elSvg("line", {{ x1: 0, y1: y0, x2: W, y2: y0, stroke: "#cbd5e1", "stroke-width": 0.9 }}, svg);

      let maxD = "";
      for (let i = s; i <= e; i++) {{
        const x = idxToX(i) + rw * 0.5;
        const y = mapY(eMaxArr[i] ?? 0);
        maxD += (i === s ? "M" : "L") + `${{x.toFixed(1)}},${{y.toFixed(1)}} `;
      }}
      elSvg("path", {{ d: maxD, fill: "none", stroke: "#64748b", "stroke-width": 1.15, opacity: 0.55 }}, svg);

      for (let i = s; i <= e; i++) {{
        const v = eAlnArr[i];
        if (v === null || v === undefined) continue;
        const yv = mapY(v);
        const col = v >= 2.0 ? "#059669" : (v >= 1.0 ? "#d97706" : "#dc2626");
        if (v >= 0) {{
          elSvg("rect", {{ x: idxToX(i), y: yv, width: Math.max(0.9, rw - 0.25), height: Math.max(1, y0 - yv), fill: col, opacity: 0.84 }}, svg);
        }} else {{
          elSvg("rect", {{ x: idxToX(i), y: y0, width: Math.max(0.9, rw - 0.25), height: Math.max(1, yv - y0), fill: "#dc2626", opacity: 0.78 }}, svg);
        }}
      }}
    }}
    else if (tid === "cos" && DATA.flags.hasPlm) {{
      for (let i = s; i <= e; i++) {{
        const v = DATA.tracks.cosAligned[i] ?? DATA.tracks.cosMax[i] ?? 0;
        const t = (v - 0.55) / 0.45;
        elSvg("rect", {{ x: idxToX(i), y: 4, width: Math.max(0.9, rw + 0.15), height: h - 8, fill: magmaColor(t) }}, svg);
      }}
    }}
    else if (tid === "zs_dllr" && DATA.flags.hasZeroShot) {{
      const dllrArr = DATA.tracks.zsDllr;
      const yMin = -8.0, yMax = 4.0;
      const mapY = (val) => h - 4 - ((Math.max(yMin, Math.min(yMax, val)) - yMin) / (yMax - yMin)) * (h - 8);
      const y0 = mapY(0.0);
      elSvg("line", {{ x1: 0, y1: y0, x2: W, y2: y0, stroke: "#94a3b8", "stroke-width": 1 }}, svg);
      elSvg("line", {{ x1: 0, y1: mapY(-2.0), x2: W, y2: mapY(-2.0), stroke: "#ef4444", "stroke-dasharray": "4,3", "stroke-width": 1 }}, svg);
      elSvg("line", {{ x1: 0, y1: mapY(-4.0), x2: W, y2: mapY(-4.0), stroke: "#b91c1c", "stroke-dasharray": "2,3", "stroke-width": 0.8, opacity: 0.7 }}, svg);

      for (let i = s; i <= e; i++) {{
        const v = dllrArr[i];
        if (v === null || v === undefined) continue;
        const x = idxToX(i);
        const bw = Math.max(1.0, rw - 0.25);
        if (v === 0) {{
          elSvg("rect", {{ x, y: y0 - 0.8, width: bw, height: 1.6, fill: "#cbd5e1" }}, svg);
        }} else if (v < 0) {{
          const yv = mapY(v);
          const col = v <= -4.0 ? "#b91c1c" : (v <= -2.0 ? "#ef4444" : "#fca5a5");
          elSvg("rect", {{ x, y: y0, width: bw, height: Math.max(1.2, yv - y0), fill: col, opacity: 0.9 }}, svg);
        }} else {{
          const yv = mapY(v);
          const col = v >= 1.0 ? "#16a34a" : "#86efac";
          elSvg("rect", {{ x, y: yv, width: bw, height: Math.max(1.2, y0 - yv), fill: col, opacity: 0.88 }}, svg);
        }}
      }}
    }}
    else if (tid === "motifs" && DATA.flags.hasPlm) {{
      DATA.tracks.motifs.forEach((m, idx) => {{
        const ms = Math.max(s, m.start), me = Math.min(e, m.end);
        if (ms > me) return;
        const x = idxToX(ms), w = Math.max(4, (me - ms + 1) * rw);
        const col = MOTIF_COLORS[idx % MOTIF_COLORS.length];
        const yOff = (idx % 2 === 0) ? 4 : 17;
        const rect = elSvg("rect", {{ x, y: yOff, width: w, height: 12, rx: 3, fill: col, opacity: 0.92, style: "cursor:pointer;" }}, svg);
        rect.addEventListener("click", (ev) => {{
          ev.stopPropagation();
          setView(m.start - 6, m.end + 6);
          emit("ppc:range-select", {{
            kind: "motif",
            rank: m.rank,
            resAStart: m.resAStart,
            resAEnd: m.resAEnd,
            resBStart: m.resBStart,
            resBEnd: m.resBEnd,
          }});
        }});
        if (w > 22) {{
          const t = elSvg("text", {{ x: x + w / 2, y: yOff + 9.5, "font-size": 9, fill: "#fff", "font-weight": 700, "text-anchor": "middle", "pointer-events": "none" }}, svg);
          t.textContent = `#${{m.rank}}`;
        }}
      }});
    }}
    else if (tid === "consensus") {{
      const lanes = [
        {{ arr: DATA.tracks.consSeq, y: 4, lbl: "Seq" }},
        {{ arr: DATA.tracks.consStruct, y: 18, lbl: "3D" }},
        ...(DATA.flags.hasPlm ? [{{ arr: DATA.tracks.consPlm, y: 32, lbl: "pLM" }}] : []),
      ];
      lanes.forEach(ln => {{
        for (let i = s; i <= e; i++) {{
          elSvg("rect", {{ x: idxToX(i), y: ln.y, width: Math.max(0.9, rw + 0.15), height: 11, fill: heatTeal(ln.arr[i] ?? 0) }}, svg);
        }}
        elSvg("rect", {{ x: 2, y: ln.y + 0.5, width: 24, height: 10, rx: 2, fill: "rgba(255,255,255,0.84)" }}, svg);
        const t = elSvg("text", {{ x: 4.5, y: ln.y + 8.5, "font-size": 8.2, fill: "#0f172a", "font-weight": 700 }}, svg);
        t.textContent = ln.lbl;
      }});
    }}

    addOverlayGuides(svg, h);
  }}

  function renderAll() {{
    const ccol = svgMap["nav"].ccol;
    state.plotW = Math.max(320, Math.floor(ccol.clientWidth || 820));
    crosshairEls.length = 0;

    renderNav();
    renderSeq();
    SECTIONS.forEach(sec => sec.tracks.forEach(t => renderTrack(t.id)));

    const rnS = DATA.protA.resnums[state.viewStart];
    const rnE = DATA.protA.resnums[state.viewEnd];
    const zoomPct = Math.round((N / visibleCount()) * 100);
    rangePillEl.textContent = `Residues ${{rnS}}–${{rnE}} (${{visibleCount()}}/${{N}} AA • ${{zoomPct}}%)`;
    updateCrosshair(state.hoverIdx, false);
  }}

  function formatPairShort(p) {{
    if (!p) return "—";
    return `${{AA3[p[0]] || p[0]}} ${{p[1]}} (${{PARTNER_ROLE}})`;
  }}

  function renderTooltipContent(idx) {{
    const aa = DATA.protA.seq[idx];
    const rn = DATA.protA.resnums[idx];
    const ss = DATA.protA.ss[idx];
    const rsa = DATA.protA.rsa[idx];
    const plddt = DATA.protA.plddt[idx];
    const isReg = DATA.tracks.regions.some(reg => idx >= reg.start && idx <= reg.end);
    const hitActive = DATA.flags.hasActiveSites
      ? DATA.tracks.activeSites.find(site => idx >= site.start && idx <= site.end)
      : null;
    const hitMotifs = DATA.flags.hasPlm
      ? DATA.tracks.motifs.filter(m => idx >= m.start && idx <= m.end).map(m => `#${{m.rank}}`).join(", ")
      : "";
    const hitKmer = DATA.flags.hasAllergen ? DATA.tracks.kmers.find(k => idx >= k.start && idx <= k.end) : null;

    const pTm = DATA.pairs.tm[idx];
    const pZerop = DATA.flags.hasZerop ? DATA.pairs.zerop[idx] : null;
    const pPlm = DATA.flags.hasPlm ? DATA.pairs.plm[idx] : null;
    const pSeq = DATA.pairs.seqGlobal[idx];

    const dist = DATA.tracks.distAligned[idx];
    const distN = DATA.tracks.distNearest[idx];
    const bG = DATA.tracks.blosumGlobal[idx];
    const winI = DATA.tracks.winIdent[idx];

    let structExtraRows = "";
    if (DATA.flags.hasZerop) {{
      const zCosA = DATA.tracks.zeropCosAligned[idx];
      const zCosM = DATA.tracks.zeropCosMax[idx];
      structExtraRows += `
        <span class="pk-tt-k">0p Cα pair:</span><span class="pk-tt-v">${{formatPairShort(pZerop)}}</span>
        <span class="pk-tt-k">0p Cα cosine:</span><span class="pk-tt-v">${{zCosA !== null ? zCosA : "—"}} (max in B: ${{zCosM}})</span>
      `;
    }}
    if (DATA.flags.hasIf1) {{
      const if1D = DATA.tracks.if1Dllr[idx];
      const if1E = DATA.tracks.if1Entropy[idx];
      const if1Tag = if1D === null ? "unaligned" : (if1D === 0 ? "0.00 (identical)" : (if1D <= -4 ? `${{if1D}} (strongly destabilizing)` : (if1D <= -2 ? `${{if1D}} (destabilizing)` : (if1D >= 1 ? `+${{if1D}} (stabilizing)` : String(if1D)))));
      structExtraRows += `
        <span class="pk-tt-k">ESM-IF1 3D ΔLLR:</span><span class="pk-tt-v">${{if1Tag}}</span>
        <span class="pk-tt-k">3D site entropy:</span><span class="pk-tt-v">${{if1E !== null ? if1E + " bits" : "—"}}</span>
      `;
    }}

    let plmRows = "";
    if (DATA.flags.hasPlm) {{
      const ebaA = DATA.tracks.ebaAligned[idx];
      const ebaM = DATA.tracks.ebaMax[idx];
      const cosA = DATA.tracks.cosAligned[idx];
      const cosM = DATA.tracks.cosMax[idx];
      plmRows = `
        <span class="pk-tt-k">pLM pair (${{DATA.summary.plmFamily || "pLM"}}):</span><span class="pk-tt-v">${{formatPairShort(pPlm)}}</span>
        <span class="pk-tt-k">pLM EBA Z-score:</span><span class="pk-tt-v">${{ebaA !== null ? ebaA : "—"}} (max in B: ${{ebaM}})</span>
        <span class="pk-tt-k">pLM cosine:</span><span class="pk-tt-v">${{cosA !== null ? cosA : "—"}} (max in B: ${{cosM}})</span>
      `;
      if (DATA.flags.hasZeroShot) {{
        const dllr = DATA.tracks.zsDllr[idx];
        const ent = DATA.tracks.zsEntropy[idx];
        const dllrTag = dllr === null ? "unaligned" : (dllr === 0 ? "0.00 (identical)" : (dllr <= -4 ? `${{dllr}} (strongly disruptive)` : (dllr <= -2 ? `${{dllr}} (disruptive)` : (dllr >= 1 ? `+${{dllr}} (favorable)` : String(dllr)))));
        plmRows += `
          <span class="pk-tt-k">Zero-shot ΔLLR:</span><span class="pk-tt-v">${{dllrTag}}</span>
          <span class="pk-tt-k">Site entropy:</span><span class="pk-tt-v">${{ent !== null ? ent + " bits" : "—"}}</span>
        `;
      }}
    }}

    return `
      <div class="pk-tt-head">
        <span>${{AA3[aa] || aa}} ${{rn}} (${{aa}})</span>
        <span>${{hitActive ? "⚡ Active site" : (isReg ? "🔴 " + DATA.regionsLabel : (SS_NAME[ss] || ss))}}</span>
      </div>
      <div class="pk-tt-grid">
        <span class="pk-tt-k">Secondary struct.:</span><span class="pk-tt-v">${{SS_NAME[ss] || ss}}</span>
        ${{hitActive ? `<span class="pk-tt-k">Catalytic role:</span><span class="pk-tt-v">${{hitActive.desc}}</span>` : ""}}
        ${{rsa !== null ? `<span class="pk-tt-k">Surface (RSA):</span><span class="pk-tt-v">${{rsa}}% (${{rsa >= 20 ? "exposed" : "buried"}})</span>` : ""}}
        <span class="pk-tt-k">${{DATA.protA.isAlphaFold ? "AlphaFold pLDDT:" : "B-factor:"}}</span><span class="pk-tt-v">${{plddt ?? "N/A"}}</span>
        <span class="pk-tt-k">Seq. pair (global):</span><span class="pk-tt-v">${{formatPairShort(pSeq)}} • BLOSUM ${{bG ?? "—"}}</span>
        <span class="pk-tt-k">Local identity (11 AA):</span><span class="pk-tt-v">${{winI ?? 0}}%</span>
        <span class="pk-tt-k">3D pair (TM-align):</span><span class="pk-tt-v">${{formatPairShort(pTm)}}</span>
        <span class="pk-tt-k">3D Cα distance:</span><span class="pk-tt-v">${{dist !== null ? dist + " Å" : "unaligned"}} (nearest ${{distN}} Å)</span>
        ${{structExtraRows}}
        ${{plmRows}}
        ${{hitMotifs ? `<span class="pk-tt-k">Top pLM motif:</span><span class="pk-tt-v">${{hitMotifs}}</span>` : ""}}
        ${{hitKmer ? `<span class="pk-tt-k">Exact peptide:</span><span class="pk-tt-v">${{hitKmer.peptide}} (${{hitKmer.len}} AA)</span>` : ""}}
      </div>
    `;
  }}

  function updateCrosshair(idx, notify) {{
    const changed = idx !== state.hoverIdx;
    state.hoverIdx = idx;
    const vis = idx >= state.viewStart && idx <= state.viewEnd;
    const x = vis ? idxToX(idx) : 0;
    const w = Math.max(1.8, resWidth());
    crosshairEls.forEach(item => {{
      if (!vis) {{
        item.g.setAttribute("visibility", "hidden");
      }} else {{
        item.g.setAttribute("visibility", "visible");
        const rect = item.g.firstChild;
        rect.setAttribute("x", x.toFixed(1));
        rect.setAttribute("width", w.toFixed(1));
      }}
    }});
    if (notify && changed) {{
      emit("ppc:hover", {{
        idx,
        resnumA: idx >= 0 ? DATA.protA.resnums[idx] : null,
        aaA: idx >= 0 ? DATA.protA.seq[idx] : null,
        pairB: currentPair(idx),
        pairMode: state.pairMode,
      }});
    }}
  }}

  function setPinned(idx, notify, ensureVisible) {{
    state.pinnedIdx = idx;
    if (ensureVisible && idx >= 0 && (idx < state.viewStart || idx > state.viewEnd)) {{
      const half = Math.max(8, Math.floor(visibleCount() / 2));
      setView(idx - half, idx + half);
    }} else {{
      renderAll();
    }}
    updateInspector();
    if (notify) {{
      emit("ppc:pin", {{
        idx,
        resnumA: idx >= 0 ? DATA.protA.resnums[idx] : null,
        aaA: idx >= 0 ? DATA.protA.seq[idx] : null,
        pairB: currentPair(idx),
        pairMode: state.pairMode,
      }});
    }}
  }}

  function updateInspector() {{
    const idx = state.pinnedIdx;
    if (idx < 0 || idx >= N) {{
      inspectorEl.innerHTML = `<span style="color:#64748b;">Hover over any track for residue details; click to pin a residue (step with ◀ ▶ keys). Scroll to zoom, drag to pan.</span>`;
      return;
    }}
    const aa = DATA.protA.seq[idx];
    const rn = DATA.protA.resnums[idx];
    const rsa = DATA.protA.rsa[idx];
    const dist = DATA.tracks.distAligned[idx];
    const bG = DATA.tracks.blosumGlobal[idx];
    const pTm = DATA.pairs.tm[idx];
    const zeropPill = DATA.flags.hasZerop
      ? `<span class="pk-insp-pill">0p Cα: ${{DATA.pairs.zerop[idx] ? formatPairShort(DATA.pairs.zerop[idx]) : "—"}} • cos=${{DATA.tracks.zeropCosAligned[idx] ?? DATA.tracks.zeropCosMax[idx]}}</span>`
      : "";
    const if1Pill = DATA.flags.hasIf1
      ? `<span class="pk-insp-pill">ESM-IF1 ΔLLR: ${{DATA.tracks.if1Dllr[idx] !== null ? DATA.tracks.if1Dllr[idx] : "—"}}</span>`
      : "";
    const plmPill = DATA.flags.hasPlm
      ? `<span class="pk-insp-pill">pLM: ${{DATA.pairs.plm[idx] ? formatPairShort(DATA.pairs.plm[idx]) : "—"}} • EBA Z=${{DATA.tracks.ebaAligned[idx] ?? DATA.tracks.ebaMax[idx]}}</span>`
      : "";
    const zsPill = DATA.flags.hasZeroShot
      ? `<span class="pk-insp-pill">ΔLLR: ${{DATA.tracks.zsDllr[idx] !== null ? DATA.tracks.zsDllr[idx] : "—"}} (H=${{DATA.tracks.zsEntropy[idx]}} b)</span>`
      : "";

    inspectorEl.innerHTML = `
      <div class="pk-insp-items">
        <strong>Pinned residue: ${{AA3[aa] || aa}} ${{rn}} (${{aa}})</strong>
        <span class="pk-insp-pill">SS: ${{DATA.protA.ss[idx]}}</span>
        ${{rsa !== null ? `<span class="pk-insp-pill">RSA: ${{rsa}}%</span>` : ""}}
        <span class="pk-insp-pill">BLOSUM62: ${{bG ?? "—"}}</span>
        <span class="pk-insp-pill">3D: ${{pTm ? formatPairShort(pTm) + " (" + dist + " Å)" : "unaligned"}}</span>
        ${{zeropPill}}
        ${{if1Pill}}
        ${{plmPill}}
        ${{zsPill}}
      </div>
      <div style="display:flex;gap:6px;">
        <button class="pk-btn" data-insp="prev">◀</button>
        <button class="pk-btn" data-insp="next">▶</button>
        <button class="pk-btn" data-insp="clear">Clear</button>
      </div>
    `;
    inspectorEl.querySelector('[data-insp="prev"]').onclick = () => {{
      setPinned(Math.max(0, state.pinnedIdx - 1), true, true);
    }};
    inspectorEl.querySelector('[data-insp="next"]').onclick = () => {{
      setPinned(Math.min(N - 1, state.pinnedIdx + 1), true, true);
    }};
    inspectorEl.querySelector('[data-insp="clear"]').onclick = () => {{
      setPinned(-1, true, false);
    }};
  }}

  let panState = null;
  let justPanned = false;
  Object.entries(svgMap).forEach(([tid, entry]) => {{
    if (tid === "nav") return;
    const svg = entry.svg;

    svg.addEventListener("mousemove", (ev) => {{
      const rect = svg.getBoundingClientRect();
      const x = ev.clientX - rect.left;
      if (panState) {{
        const dx = ev.clientX - panState.startX;
        const shift = -Math.round((dx / Math.max(1, state.plotW)) * panState.span);
        let ns = panState.origStart + shift;
        let ne = panState.origEnd + shift;
        if (ns < 0) {{ ne -= ns; ns = 0; }}
        if (ne > N - 1) {{ ns -= (ne - (N - 1)); ne = N - 1; }}
        if (Math.abs(dx) > 4) panState.moved = true;
        setView(ns, ne);
        return;
      }}
      const idx = xToIdx(x);
      updateCrosshair(idx, true);
      tooltipEl.innerHTML = renderTooltipContent(idx);
      tooltipEl.style.display = "block";
      const bodyRect = bodyEl.getBoundingClientRect();
      let left = ev.clientX - bodyRect.left + 16;
      if (left + 305 > bodyRect.width) left = Math.max(8, ev.clientX - bodyRect.left - 310);
      let top = ev.clientY - bodyRect.top + 12;
      if (top + 230 > bodyRect.height) top = Math.max(8, ev.clientY - bodyRect.top - 220);
      tooltipEl.style.left = left + "px";
      tooltipEl.style.top = top + "px";
    }});

    svg.addEventListener("mouseleave", () => {{
      tooltipEl.style.display = "none";
      updateCrosshair(-1, true);
    }});

    svg.addEventListener("mousedown", (ev) => {{
      if (ev.button !== 0) return;
      justPanned = false;
      panState = {{
        startX: ev.clientX,
        origStart: state.viewStart,
        origEnd: state.viewEnd,
        span: visibleCount(),
        moved: false,
      }};
    }});

    svg.addEventListener("click", (ev) => {{
      if (justPanned) {{ justPanned = false; return; }}
      const rect = svg.getBoundingClientRect();
      const idx = xToIdx(ev.clientX - rect.left);
      root.focus({{ preventScroll: true }});
      setPinned(idx, true, false);
    }});

    svg.addEventListener("wheel", (ev) => {{
      ev.preventDefault();
      const rect = svg.getBoundingClientRect();
      const frac = Math.max(0, Math.min(1, (ev.clientX - rect.left) / Math.max(1, rect.width)));
      const anchor = state.viewStart + frac * visibleCount();
      const factor = ev.deltaY < 0 ? 0.72 : 1.38;
      const newSpan = Math.max(Math.min(N, 12), Math.min(N, Math.round(visibleCount() * factor)));
      const ns = Math.round(anchor - frac * newSpan);
      const ne = ns + newSpan - 1;
      setView(Math.max(0, ns), Math.min(N - 1, ne));
    }}, {{ passive: false }});
  }});

  window.addEventListener("mouseup", () => {{
    if (panState && panState.moved) justPanned = true;
    panState = null;
    navDrag = null;
  }});

  root.addEventListener("keydown", (ev) => {{
    if (ev.target && ev.target.tagName === "INPUT") return;
    if (state.pinnedIdx < 0) return;
    if (ev.key === "ArrowLeft") {{
      ev.preventDefault();
      setPinned(Math.max(0, state.pinnedIdx - 1), true, true);
    }} else if (ev.key === "ArrowRight") {{
      ev.preventDefault();
      setPinned(Math.min(N - 1, state.pinnedIdx + 1), true, true);
    }} else if (ev.key === "Escape") {{
      setPinned(-1, true, false);
    }}
  }});

  let navDrag = null;
  const navSvg = svgMap["nav"].svg;
  navSvg.addEventListener("mousedown", (ev) => {{
    const rect = navSvg.getBoundingClientRect();
    const x = ev.clientX - rect.left;
    const W = Math.max(1, rect.width);
    const bx = (state.viewStart / N) * W;
    const bw = ((state.viewEnd - state.viewStart + 1) / N) * W;
    let mode = "new";
    if (Math.abs(x - bx) <= 8) mode = "left";
    else if (Math.abs(x - (bx + bw)) <= 8) mode = "right";
    else if (x > bx && x < bx + bw) mode = "move";
    navDrag = {{ mode, startX: x, origStart: state.viewStart, origEnd: state.viewEnd, W }};
    if (mode === "new") {{
      const center = Math.floor((x / W) * N);
      const half = Math.floor(visibleCount() / 2);
      setView(center - half, center + half);
    }}
  }});
  window.addEventListener("mousemove", (ev) => {{
    if (!navDrag) return;
    const rect = navSvg.getBoundingClientRect();
    const x = Math.max(0, Math.min(navDrag.W, ev.clientX - rect.left));
    const dIdx = Math.round(((x - navDrag.startX) / navDrag.W) * N);
    if (navDrag.mode === "move") {{
      let ns = navDrag.origStart + dIdx, ne = navDrag.origEnd + dIdx;
      if (ns < 0) {{ ne -= ns; ns = 0; }}
      if (ne > N - 1) {{ ns -= (ne - (N - 1)); ne = N - 1; }}
      setView(ns, ne);
    }} else if (navDrag.mode === "left") {{
      setView(Math.min(navDrag.origEnd - 11, navDrag.origStart + dIdx), navDrag.origEnd);
    }} else if (navDrag.mode === "right") {{
      setView(navDrag.origStart, Math.max(navDrag.origStart + 11, navDrag.origEnd + dIdx));
    }}
  }});

  root.querySelector('[data-action="reset"]').onclick = () => setView(0, N - 1);
  root.querySelector('[data-action="zoom-in"]').onclick = () => {{
    const mid = 0.5 * (state.viewStart + state.viewEnd);
    const half = Math.max(6, Math.round(visibleCount() * 0.32));
    setView(mid - half, mid + half);
  }};
  root.querySelector('[data-action="zoom-out"]').onclick = () => {{
    const mid = 0.5 * (state.viewStart + state.viewEnd);
    const half = Math.min(N, Math.round(visibleCount() * 0.78));
    setView(mid - half, mid + half);
  }};
  root.querySelector('[data-action="zoom-reg"]').onclick = () => {{
    if (!DATA.tracks.regions.length) return;
    const s = Math.min(...DATA.tracks.regions.map(r => r.start));
    const e = Math.max(...DATA.tracks.regions.map(r => r.end));
    setView(s - 3, e + 3);
    emit("ppc:range-select", {{ kind: "all-regions" }});
  }};
  root.querySelector('[data-action="zoom-active"]').onclick = () => {{
    if (!DATA.tracks.activeSites.length) return;
    const s = Math.min(...DATA.tracks.activeSites.map(r => r.start));
    const e = Math.max(...DATA.tracks.activeSites.map(r => r.end));
    setView(s - 6, e + 6);
    emit("ppc:range-select", {{ kind: "all-active-sites" }});
  }};
  root.querySelector('[data-action="zoom-motif"]').onclick = () => {{
    if (!DATA.tracks.motifs.length) return;
    const m = DATA.tracks.motifs[0];
    setView(m.start - 8, m.end + 8);
    emit("ppc:range-select", {{
      kind: "motif",
      rank: m.rank,
      resAStart: m.resAStart,
      resAEnd: m.resAEnd,
      resBStart: m.resBStart,
      resBEnd: m.resBEnd,
    }});
  }};
  root.querySelector('[data-role="pair-mode"]').onchange = (ev) => {{
    state.pairMode = ev.target.value;
    renderSeq();
    emit("ppc:pairmode", {{ pairMode: state.pairMode }});
  }};
  const aaBtn = root.querySelector('[data-action="toggle-aacolor"]');
  aaBtn.onclick = () => {{
    state.colorAA = !state.colorAA;
    aaBtn.classList.toggle("active", state.colorAA);
    renderSeq();
  }};

  const searchEl = root.querySelector('[data-role="search"]');
  searchEl.addEventListener("input", () => {{
    const q = searchEl.value.trim().toUpperCase();
    state.searchHits.clear();
    if (!q) {{ renderSeq(); return; }}
    if (/^-?\\d+$/.test(q)) {{
      const targetRn = parseInt(q, 10);
      const idx = DATA.protA.resnums.indexOf(targetRn);
      if (idx >= 0) {{
        state.searchHits.add(idx);
        setPinned(idx, true, false);
        setView(idx - 15, idx + 15);
        return;
      }}
    }} else if (/^[A-Z]+$/.test(q)) {{
      let pos = DATA.protA.seq.indexOf(q, 0);
      let first = -1;
      while (pos !== -1) {{
        if (first === -1) first = pos;
        for (let k = 0; k < q.length; k++) state.searchHits.add(pos + k);
        pos = DATA.protA.seq.indexOf(q, pos + 1);
      }}
      if (first >= 0) {{
        setView(first - 8, first + q.length + 8);
        return;
      }}
    }}
    renderSeq();
  }});

  function escXml(str) {{
    return String(str).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }}
  root.querySelector('[data-action="export-svg"]').onclick = () => {{
    const labelW = 225;
    const totalW = labelW + state.plotW;
    let yCur = 34;
    const rowsToExport = [
      {{ id: "seq", name: "Sequence A / B" }},
      ...SECTIONS.flatMap(sec => state.collapsed[sec.id] ? [] : sec.tracks.map(t => ({{ id: t.id, name: t.name }})))
    ];
    const totalH = yCur + rowsToExport.reduce((acc, r) => acc + svgMap[r.id].h + 4, 16);
    let parts = [
      `<svg xmlns="http://www.w3.org/2000/svg" width="${{totalW}}" height="${{totalH}}" viewBox="0 0 ${{totalW}} ${{totalH}}" font-family="Arial, sans-serif">`,
      `<rect width="${{totalW}}" height="${{totalH}}" fill="#ffffff"/>`,
      `<text x="12" y="22" font-size="13" font-weight="700" fill="#0b5d78">${{escXml(DATA.protA.id)}} vs ${{escXml(DATA.protB.id)}} — residues ${{DATA.protA.resnums[state.viewStart]}}–${{DATA.protA.resnums[state.viewEnd]}}</text>`
    ];
    rowsToExport.forEach(r => {{
      const entry = svgMap[r.id];
      parts.push(`<rect x="0" y="${{yCur}}" width="${{labelW}}" height="${{entry.h}}" fill="#f8fafc" stroke="#e2e8f0"/>`);
      parts.push(`<text x="10" y="${{yCur + entry.h / 2 + 4}}" font-size="11" font-weight="600" fill="#1e293b">${{escXml(r.name)}}</text>`);
      parts.push(`<g transform="translate(${{labelW}},${{yCur}})">${{entry.svg.innerHTML}}</g>`);
      parts.push(`<line x1="0" y1="${{yCur + entry.h}}" x2="${{totalW}}" y2="${{yCur + entry.h}}" stroke="#e2e8f0"/>`);
      yCur += entry.h + 4;
    }});
    parts.push("</svg>");
    const blob = new Blob([parts.join("\\n")], {{ type: "image/svg+xml;charset=utf-8" }});
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = `pdbe_kb_${{DATA.protA.id}}_vs_${{DATA.protB.id}}.svg`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }};

  // Imperative API exposed for bi-directional synchronization with 3D viewers (e.g. PDBe Mol*)
  root._ppcApi = {{
    data: DATA,
    pinResidue(idx, ensureVisible) {{
      if (idx >= 0 && idx < N) setPinned(idx, false, Boolean(ensureVisible));
      else setPinned(-1, false, false);
    }},
    hoverResidue(idx) {{
      if (idx >= 0 && idx < N) updateCrosshair(idx, false);
      else updateCrosshair(-1, false);
    }},
    getPairMode() {{ return state.pairMode; }},
    findIdxByResnumA(rn) {{ return DATA.protA.resnums.indexOf(rn); }},
    findIdxByResnumB(rn) {{
      const modes = [state.pairMode, "tm", "zerop", "seqGlobal"];
      for (const m of modes) {{
        const arr = DATA.pairs[m];
        if (!arr) continue;
        for (let i = 0; i < arr.length; i++) {{
          if (arr[i] && arr[i][1] === rn) return i;
        }}
      }}
      return -1;
    }},
  }};

  renderAll();
  if (typeof ResizeObserver !== "undefined") {{
    new ResizeObserver(() => renderAll()).observe(root);
  }}
}})();
</script>
</div>"""

    if not standalone:
        return fragment
    safe_title = (
        f"PDBe-KB Sequence Viewer: {result.prot_a['id']} vs {result.prot_b['id']}"
        .replace("<", "&lt;")
        .replace(">", "&gt;")
    )
    return (
        '<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8" />\n'
        f"<title>{safe_title}</title>\n</head>\n"
        '<body style="margin:16px;background:#f8fafc;">\n'
        f"{fragment}\n</body>\n</html>\n"
    )
