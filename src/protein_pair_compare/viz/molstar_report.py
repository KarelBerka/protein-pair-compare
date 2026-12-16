"""Unified interactive HTML report synchronizing PDBe Mol* 3D viewer with the PDBe-KB sequence viewer."""

from __future__ import annotations

import json
import uuid
from typing import TYPE_CHECKING, Any

from protein_pair_compare.references import format_references_html, get_references_for_result
from protein_pair_compare.structures import build_combined_superposed_pdb
from protein_pair_compare.viz.pdbekb import build_pdbekb_payload, build_pdbekb_widget_html

if TYPE_CHECKING:
    from protein_pair_compare.pipeline import ComparisonResult

PDBE_MOLSTAR_VERSION = "3.14.0"
PDBE_MOLSTAR_CSS = f"https://cdn.jsdelivr.net/npm/pdbe-molstar@{PDBE_MOLSTAR_VERSION}/build/pdbe-molstar-light.css"
PDBE_MOLSTAR_JS = f"https://cdn.jsdelivr.net/npm/pdbe-molstar@{PDBE_MOLSTAR_VERSION}/build/pdbe-molstar-plugin.js"


def _esc_html(text: str) -> str:
    return (
        str(text)
        .replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def _dllr_bucket(val: float | None) -> tuple[str, bool]:
    """Map a per-residue ΔLLR value to (hex_color, show_sidechain)."""
    if val is None:
        return "#cbd5e1", False
    if val <= -4.0:
        return "#b91c1c", True
    if val <= -2.0:
        return "#ef4444", True
    if val < -0.5:
        return "#fca5a5", False
    if val >= 1.0:
        return "#16a34a", True
    return "#e2e8f0", False


def _build_zs_molstar_spans(resnums: list[int], dllr_vals: list[float | None]) -> list[dict[str, Any]]:
    """Group consecutive Chain A residues with the same ΔLLR color bucket into compact Mol* spans."""
    if not resnums or not dllr_vals:
        return []
    spans: list[dict[str, Any]] = []
    cur_start = resnums[0]
    cur_end = resnums[0]
    cur_col, cur_sc = _dllr_bucket(dllr_vals[0])
    for rn, val in zip(resnums[1:], dllr_vals[1:], strict=True):
        col, sc = _dllr_bucket(val)
        if col == cur_col and sc == cur_sc and rn == cur_end + 1:
            cur_end = rn
        else:
            spans.append({"start": cur_start, "end": cur_end, "color": cur_col, "sideChain": cur_sc})
            cur_start = cur_end = rn
            cur_col, cur_sc = col, sc
    spans.append({"start": cur_start, "end": cur_end, "color": cur_col, "sideChain": cur_sc})
    return spans


def build_molstar_report_html(result: ComparisonResult) -> str:
    """Build a standalone HTML report pairing PDBe Mol* (3D) with the PDBe-KB sequence viewer (bi-directional sync)."""
    uid = "ppc_rep_" + uuid.uuid4().hex[:8]
    seq_widget_id = f"{uid}_seq"
    seq_b_widget_id = f"{uid}_seq_b"

    payload = build_pdbekb_payload(result, reference="A")
    seq_fragment = build_pdbekb_widget_html(
        result,
        standalone=False,
        widget_id=seq_widget_id,
        hide_header=True,
        reference="A",
    )
    seq_b_fragment = build_pdbekb_widget_html(
        result,
        standalone=False,
        widget_id=seq_b_widget_id,
        hide_header=True,
        reference="B",
    )
    combined_pdb = build_combined_superposed_pdb(result.prot_a, result.prot_b, result.struct_res)
    pdb_json = json.dumps(combined_pdb).replace("</", "<\\/")

    zs_spans = (
        _build_zs_molstar_spans(payload["protA"]["resnums"], payload["tracks"]["zsDllr"])
        if payload["flags"]["hasZeroShot"] and payload["tracks"].get("zsDllr")
        else []
    )
    if1_spans = (
        _build_zs_molstar_spans(payload["protA"]["resnums"], payload["tracks"]["if1Dllr"])
        if payload["flags"]["hasIf1"] and payload["tracks"].get("if1Dllr")
        else []
    )

    # Build initial Mol* selection specs (Chain A blue, Chain B translucent gray, regions crimson, Top-1 motif orange/magenta)
    mol_meta: dict[str, Any] = {
        "protAId": result.prot_a["id"],
        "protALabel": result.prot_a["label"],
        "protBId": result.prot_b["id"],
        "protBLabel": result.prot_b["label"],
        "hasFullAtomsA": bool(result.prot_a.get("has_full_atoms", False)),
        "hasFullAtomsB": bool(result.prot_b.get("has_full_atoms", False)),
        "regionsLabel": result.regions_label,
        "regions": [
            {"start": r["resStart"], "end": r["resEnd"]}
            for r in payload["tracks"]["regions"]
        ],
        "activeSites": [
            {"start": s["resStart"], "end": s["resEnd"], "label": s["label"]}
            for s in payload["tracks"].get("activeSites", [])
        ],
        "zsSpans": zs_spans,
        "if1Spans": if1_spans,
        "topMotif": (
            {
                "resAStart": payload["tracks"]["motifs"][0]["resAStart"],
                "resAEnd": payload["tracks"]["motifs"][0]["resAEnd"],
                "resBStart": payload["tracks"]["motifs"][0]["resBStart"],
                "resBEnd": payload["tracks"]["motifs"][0]["resBEnd"],
            }
            if payload["tracks"]["motifs"]
            else None
        ),
    }
    mol_meta_json = json.dumps(mol_meta, ensure_ascii=False).replace("</", "<\\/")

    summary = payload["summary"]
    seq_cls = "ppc-badge good" if summary["seqIdent"] >= 35 else ("ppc-badge warn" if summary["seqIdent"] >= 20 else "ppc-badge low")
    badges_html = [
        f'<span class="{seq_cls}">Seq. identity: {summary["seqIdent"]}%</span>',
    ]
    if payload["flags"]["hasAllergen"]:
        fao_v = summary["fao80"] or 0
        cls = "ppc-badge good" if summary["faoPos"] else ("ppc-badge warn" if fao_v >= 25 else "ppc-badge low")
        badges_html.append(f'<span class="{cls}">FAO/WHO 80-AA: {summary["fao80"]}%</span>')
    tm_cls = "ppc-badge good" if summary["tmMax"] >= 0.5 else ("ppc-badge warn" if summary["tmMax"] >= 0.17 else "ppc-badge low")
    badges_html.append(f'<span class="{tm_cls}">TM-score: {summary["tmMax"]} (RMSD {summary["rmsd"]} Å)</span>')
    if payload["flags"]["hasZerop"] and summary.get("zeropFoldP") is not None:
        zfp = summary["zeropFoldP"]
        zp_cls = "ppc-badge good" if zfp >= 0.8 else ("ppc-badge warn" if zfp >= 0.5 else "ppc-badge low")
        badges_html.append(
            f'<span class="{zp_cls}">0p P(Fold): {summary["zeropFoldP"]} (Sfam: {summary["zeropSfamP"]})</span>'
        )
    if payload["flags"]["hasIf1"] and summary.get("if1DeltaLl") is not None:
        if1_v = summary["if1DeltaLl"]
        if1_cls = "ppc-badge low" if if1_v <= -0.5 else ("ppc-badge warn" if if1_v <= -0.2 else "ppc-badge good")
        badges_html.append(f'<span class="{if1_cls}">ESM-IF1 ΔLL: {summary["if1DeltaLl"]}</span>')
    if payload["flags"]["hasConformal"] and summary.get("cprProb") is not None:
        cpr_cls = (
            "ppc-badge good"
            if (summary.get("cprFdr") or summary["cprProb"] >= 0.8)
            else ("ppc-badge warn" if (summary.get("cprFnr") or summary["cprProb"] >= 0.5) else "ppc-badge low")
        )
        badges_html.append(
            f'<span class="{cpr_cls}">CPR P: {summary["cprProb"]} [{summary["cprP0"]}–{summary["cprP1"]}]</span>'
        )
    if payload["flags"]["hasPlm"]:
        fam_lbl = _esc_html(summary.get("plmFamily") or "pLM")
        eba_v = summary["ebaMean"] or 0
        eba_cls = "ppc-badge good" if eba_v >= 2.0 else ("ppc-badge warn" if eba_v >= 1.0 else "ppc-badge low")
        badges_html.append(f'<span class="{eba_cls}">{fam_lbl} EBA Z: {summary["ebaMean"]}</span>')
    if payload["flags"]["hasZeroShot"] and summary.get("zsMeanDllr") is not None:
        zs_v = summary["zsMeanDllr"]
        zs_cls = "ppc-badge low" if zs_v <= -2.0 else ("ppc-badge warn" if zs_v < -0.5 else "ppc-badge good")
        badges_html.append(f'<span class="{zs_cls}">Mean ΔLLR: {summary["zsMeanDllr"]}</span>')
    if payload["flags"]["hasEnzyme"] and summary.get("ecLevel") is not None:
        ec_cls = "ppc-badge good" if summary["ecLevel"] >= 3 else ("ppc-badge warn" if summary["ecLevel"] >= 1 else "ppc-badge low")
        badges_html.append(f'<span class="{ec_cls}">EC match: L{summary["ecLevel"]}/4</span>')
    if payload["flags"]["hasCreep"] and summary.get("creepCos") is not None:
        cr_v = summary["creepCos"]
        cr_cls = "ppc-badge good" if cr_v >= 0.7 else ("ppc-badge warn" if cr_v >= 0.4 else "ppc-badge low")
        badges_html.append(f'<span class="{cr_cls}">CREEP cos: {summary["creepCos"]}</span>')

    reg_btn = (
        f'<button class="ppc-btn" id="{uid}_btn_regions">Focus {_esc_html(result.regions_label)}</button>'
        if mol_meta["regions"]
        else ""
    )
    active_btn = (
        f'<button class="ppc-btn" id="{uid}_btn_active">Focus Active Sites</button>'
        if mol_meta["activeSites"]
        else ""
    )
    motif_btn = (
        f'<button class="ppc-btn" id="{uid}_btn_motif">Focus Motif #1</button>'
        if mol_meta["topMotif"]
        else ""
    )
    dllr_btn = (
        f'<button class="ppc-btn" id="{uid}_btn_dllr">Color by ΔLLR</button>'
        if mol_meta["zsSpans"]
        else ""
    )
    if1_btn = (
        f'<button class="ppc-btn" id="{uid}_btn_if1">Color by ESM-IF1</button>'
        if mol_meta["if1Spans"]
        else ""
    )
    surface_btn = (
        f'<button class="ppc-btn" id="{uid}_btn_surface">Surface A</button>'
        if mol_meta["hasFullAtomsA"]
        else ""
    )
    reg_legend = (
        f'<span><i class="ppc-dot" style="background:#dc2626;"></i>{_esc_html(result.regions_label)} (A)</span>'
        if mol_meta["regions"]
        else ""
    )
    active_legend = (
        '<span><i class="ppc-dot" style="background:#f59e0b;"></i>Active Sites (UniProt, A)</span>'
        if mol_meta["activeSites"]
        else ""
    )
    motif_legend = (
        '<span><i class="ppc-dot" style="background:#dd6b20;"></i>Top-1 pLM Motif (A)</span>'
        '<span><i class="ppc-dot" style="background:#b83280;"></i>Top-1 pLM Motif (B)</span>'
        if mol_meta["topMotif"]
        else ""
    )
    dllr_legend = (
        f'<span id="{uid}_dllr_legend" style="display:none;margin-left:8px;">'
        '<strong>ΔLLR:</strong> '
        '<i class="ppc-dot" style="background:#b91c1c;"></i>≤−4 '
        '<i class="ppc-dot" style="background:#ef4444;margin-left:6px;"></i>−4..−2 '
        '<i class="ppc-dot" style="background:#fca5a5;margin-left:6px;"></i>−2..−0.5 '
        '<i class="ppc-dot" style="background:#e2e8f0;margin-left:6px;border:1px solid #cbd5e1;"></i>neutral '
        '<i class="ppc-dot" style="background:#16a34a;margin-left:6px;"></i>≥+1'
        '</span>'
        if mol_meta["zsSpans"]
        else ""
    )
    if1_legend = (
        f'<span id="{uid}_if1_legend" style="display:none;margin-left:8px;">'
        '<strong>ESM-IF1 3D ΔLLR:</strong> '
        '<i class="ppc-dot" style="background:#b91c1c;"></i>≤−4 '
        '<i class="ppc-dot" style="background:#ef4444;margin-left:6px;"></i>−4..−2 '
        '<i class="ppc-dot" style="background:#fca5a5;margin-left:6px;"></i>−2..−0.5 '
        '<i class="ppc-dot" style="background:#e2e8f0;margin-left:6px;border:1px solid #cbd5e1;"></i>neutral '
        '<i class="ppc-dot" style="background:#16a34a;margin-left:6px;"></i>≥+1'
        '</span>'
        if mol_meta["if1Spans"]
        else ""
    )

    title_str = _esc_html(f"Protein Pair Report: {result.prot_a['id']} vs {result.prot_b['id']}")
    interp_str = _esc_html(result.interpretation())
    active_refs = get_references_for_result(result)
    refs_html = format_references_html(active_refs)

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>{title_str}</title>
<link rel="stylesheet" href="{PDBE_MOLSTAR_CSS}" />
<script src="{PDBE_MOLSTAR_JS}"></script>
<style>
  body {{
    margin: 0;
    padding: 16px;
    background: #f1f5f9;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
    color: #1e293b;
  }}
  .ppc-shell {{
    max-width: 1280px;
    margin: 0 auto;
    display: flex;
    flex-direction: column;
    gap: 12px;
  }}
  .ppc-top-header {{
    background: linear-gradient(135deg, #0b5d78 0%, #117a8b 100%);
    color: #ffffff;
    border-radius: 10px;
    padding: 14px 18px;
    box-shadow: 0 2px 10px rgba(15, 23, 42, 0.08);
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: space-between;
    gap: 10px;
  }}
  .ppc-top-title {{ font-size: 17px; font-weight: 700; }}
  .ppc-top-sub {{ font-size: 12.5px; opacity: 0.92; margin-top: 2px; }}
  .ppc-top-interp {{
    width: 100%;
    margin-top: 6px;
    padding-top: 8px;
    border-top: 1px solid rgba(255,255,255,0.2);
    font-size: 12.2px;
    opacity: 0.95;
  }}
  .ppc-badges {{ display: flex; flex-wrap: wrap; gap: 6px; }}
  .ppc-badge {{
    background: rgba(255,255,255,0.16);
    border: 1px solid rgba(255,255,255,0.28);
    border-radius: 999px;
    padding: 3px 10px;
    font-size: 12px;
    font-weight: 600;
    white-space: nowrap;
  }}
  .ppc-badge.pos, .ppc-badge.warn {{ background: rgba(245, 158, 11, 0.34); border-color: rgba(253, 224, 71, 0.72); }}
  .ppc-badge.good {{ background: rgba(16, 185, 129, 0.30); border-color: rgba(110, 231, 183, 0.72); }}
  .ppc-badge.low {{ background: rgba(239, 68, 68, 0.30); border-color: rgba(252, 165, 165, 0.72); }}
  .ppc-mol-card {{
    background: #ffffff;
    border: 1px solid #cbd5e1;
    border-radius: 10px;
    box-shadow: 0 2px 10px rgba(15, 23, 42, 0.06);
    overflow: hidden;
  }}
  .ppc-mol-bar {{
    background: #f8fafc;
    border-bottom: 1px solid #e2e8f0;
    padding: 8px 14px;
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 8px;
    font-size: 12px;
  }}
  .ppc-mol-title {{ font-weight: 700; color: #0b5d78; margin-right: 4px; }}
  .ppc-btn {{
    background: #ffffff;
    border: 1px solid #cbd5e1;
    border-radius: 6px;
    padding: 4px 9px;
    font-size: 12px;
    color: #1e293b;
    cursor: pointer;
    font-weight: 500;
  }}
  .ppc-btn:hover {{ background: #e0f2fe; border-color: #0284c7; color: #0369a1; }}
  .ppc-btn.active {{ background: #0b5d78; border-color: #0b5d78; color: #ffffff; }}
  .ppc-sync-pill {{
    margin-left: auto;
    font-size: 11.5px;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
    background: #e0f2fe;
    color: #0369a1;
    padding: 3px 9px;
    border-radius: 999px;
  }}
  .ppc-mol-canvas {{
    position: relative;
    width: 100%;
    height: 430px;
    background: #ffffff;
  }}
  .ppc-mol-offline {{
    padding: 28px;
    text-align: center;
    color: #475569;
    font-size: 13px;
  }}
  .ppc-mol-legend {{
    background: #f8fafc;
    border-top: 1px solid #e2e8f0;
    padding: 6px 14px;
    font-size: 11.5px;
    color: #475569;
    display: flex;
    flex-wrap: wrap;
    gap: 14px;
    align-items: center;
  }}
  .ppc-dot {{
    display: inline-block;
    width: 10px;
    height: 10px;
    border-radius: 50%;
    margin-right: 5px;
    vertical-align: -1px;
  }}
  .ppc-refs-card {{
    background: #ffffff;
    border: 1px solid #cbd5e1;
    border-radius: 10px;
    box-shadow: 0 2px 10px rgba(15, 23, 42, 0.05);
    overflow: hidden;
  }}
  .ppc-refs-card summary {{
    background: #f8fafc;
    padding: 10px 14px;
    font-size: 12.8px;
    font-weight: 700;
    color: #0b5d78;
    cursor: pointer;
    list-style: none;
    display: flex;
    align-items: center;
    justify-content: space-between;
  }}
  .ppc-refs-card summary::-webkit-details-marker {{ display: none; }}
  .ppc-refs-card summary::after {{ content: "▾"; font-size: 13px; color: #64748b; }}
  .ppc-refs-card[open] summary {{ border-bottom: 1px solid #e2e8f0; }}
  .ppc-refs-card[open] summary::after {{ content: "▴"; }}
  .ppc-refs-body {{
    padding: 12px 16px 14px;
    font-size: 11.8px;
    line-height: 1.5;
    color: #334155;
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(340px, 1fr));
    gap: 12px 22px;
  }}
  .ppc-ref-group h4 {{
    margin: 0 0 5px;
    font-size: 12px;
    color: #0b5d78;
    border-bottom: 1px solid #e2e8f0;
    padding-bottom: 3px;
  }}
  .ppc-ref-group ul {{ margin: 0; padding-left: 16px; }}
  .ppc-ref-group li {{ margin-bottom: 4px; }}
  .ppc-ref-group a {{ color: #0369a1; text-decoration: none; }}
  .ppc-ref-group a:hover {{ text-decoration: underline; }}
</style>
</head>
<body>
<div class="ppc-shell">
  <div class="ppc-top-header">
    <div>
      <div class="ppc-top-title">{_esc_html(result.prot_a["id"])} ({_esc_html(result.prot_a["label"])}) vs. {_esc_html(result.prot_b["id"])} ({_esc_html(result.prot_b["label"])})</div>
      <div class="ppc-top-sub">Protein A ({len(result.prot_a["seq"])} AA, {_esc_html(result.prot_a["organism"])}) • Protein B ({len(result.prot_b["seq"])} AA, {_esc_html(result.prot_b["organism"])})</div>
    </div>
    <div class="ppc-badges">{"".join(badges_html)}</div>
    <div class="ppc-top-interp">{interp_str}</div>
  </div>

  <div class="ppc-mol-card">
    <div class="ppc-mol-bar">
      <span class="ppc-mol-title">3D Superposition (PDBe Mol*)</span>
      <button class="ppc-btn" id="{uid}_btn_reset">Reset Camera</button>
      {surface_btn}
      {dllr_btn}
      {if1_btn}
      <button class="ppc-btn" id="{uid}_btn_spin">Spin</button>
      {reg_btn}
      {active_btn}
      {motif_btn}
      <span class="ppc-sync-pill" id="{uid}_sync_pill">Bi-directional sync ready (click or hover residues)</span>
    </div>
    <div class="ppc-mol-canvas" id="{uid}_molstar"></div>
    <div class="ppc-mol-legend">
      <span><i class="ppc-dot" style="background:#2b6cb0;"></i>Chain A: {_esc_html(result.prot_a["id"])} (superposed)</span>
      <span><i class="ppc-dot" style="background:#94a3b8;"></i>Chain B: {_esc_html(result.prot_b["id"])} (reference)</span>
      {reg_legend}
      {active_legend}
      {motif_legend}
      {dllr_legend}
      {if1_legend}
    </div>
  </div>

  <div>
    {seq_fragment}
  </div>

  <details class="ppc-refs-card" open>
    <summary>Comparison Along Protein B ({_esc_html(result.prot_b["id"])} vs. {_esc_html(result.prot_a["id"])})</summary>
    <div style="padding:10px 12px 12px;">
      {seq_b_fragment}
    </div>
  </details>

  <details class="ppc-refs-card">
    <summary>Methods &amp; References ({len(active_refs)} citations used in this report)</summary>
    <div class="ppc-refs-body">
      {refs_html}
    </div>
  </details>
</div>

<script>
(function() {{
  const PDB_TEXT = {pdb_json};
  const META = {mol_meta_json};
  const seqRoot = document.getElementById("{seq_widget_id}");
  const seqRootB = document.getElementById("{seq_b_widget_id}");
  const molContainer = document.getElementById("{uid}_molstar");
  const syncPill = document.getElementById("{uid}_sync_pill");

  if (!molContainer || typeof PDBeMolstarPlugin === "undefined") {{
    if (molContainer) {{
      molContainer.style.height = "auto";
      molContainer.innerHTML =
        '<div class="ppc-mol-offline"><strong>PDBe Mol* 3D viewer requires internet access</strong> to load <code>pdbe-molstar@{PDBE_MOLSTAR_VERSION}</code> from jsDelivr CDN.<br/>The PDBe-KB sequence &amp; feature viewer below remains fully interactive offline.</div>';
    }}
    if (syncPill) syncPill.textContent = "Offline mode (sequence viewer active)";
    return;
  }}

  const pdbBlob = new Blob([PDB_TEXT], {{ type: "text/plain" }});
  const pdbUrl = URL.createObjectURL(pdbBlob);

  const viewer = new PDBeMolstarPlugin();
  let isReady = false;
  let surfaceOn = false;
  let dllrMode = false;
  let if1Mode = false;
  let spinOn = false;
  let syncingFrom3D = false;

  function baseSelectData() {{
    const items = [];
    const activeSpans = (dllrMode && META.zsSpans && META.zsSpans.length)
      ? META.zsSpans
      : ((if1Mode && META.if1Spans && META.if1Spans.length) ? META.if1Spans : null);
    if (activeSpans) {{
      items.push({{ auth_asym_id: "B", color: "#94a3b8", opacity: 0.55 }});
      activeSpans.forEach(sp => {{
        items.push({{
          auth_asym_id: "A",
          beg_auth_seq_id: sp.start,
          end_auth_seq_id: sp.end,
          color: sp.color,
          opacity: 1.0,
          sideChain: Boolean(sp.sideChain && META.hasFullAtomsA),
        }});
      }});
    }} else {{
      items.push(
        {{ auth_asym_id: "A", color: "#2b6cb0", opacity: 1.0 }},
        {{ auth_asym_id: "B", color: "#94a3b8", opacity: 0.72 }},
      );
      META.regions.forEach(r => {{
        items.push({{
          auth_asym_id: "A",
          beg_auth_seq_id: r.start,
          end_auth_seq_id: r.end,
          color: "#dc2626",
          sideChain: META.hasFullAtomsA,
        }});
      }});
      if (META.topMotif) {{
        items.push({{
          auth_asym_id: "A",
          beg_auth_seq_id: META.topMotif.resAStart,
          end_auth_seq_id: META.topMotif.resAEnd,
          color: "#dd6b20",
          sideChain: META.hasFullAtomsA,
        }});
        items.push({{
          auth_asym_id: "B",
          beg_auth_seq_id: META.topMotif.resBStart,
          end_auth_seq_id: META.topMotif.resBEnd,
          color: "#b83280",
          sideChain: META.hasFullAtomsB,
        }});
      }}
    }}
    (META.activeSites || []).forEach(s => {{
      items.push({{
        auth_asym_id: "A",
        beg_auth_seq_id: s.start,
        end_auth_seq_id: s.end,
        color: "#f59e0b",
        sideChain: META.hasFullAtomsA,
      }});
    }});
    if (surfaceOn && META.hasFullAtomsA) {{
      items.push({{
        auth_asym_id: "A",
        representation: "molecular-surface",
        representationColor: "#cbd5e1",
        representationOpacity: 0.28,
      }});
    }}
    return items;
  }}

  async function applyBaseStyle() {{
    if (!isReady) return;
    try {{
      await viewer.visual.select({{ data: baseSelectData() }});
      await viewer.visual.tooltips({{
        data: [
          {{ auth_asym_id: "A", tooltip: `Protein A: ${{META.protAId}} (${{META.protALabel}})` }},
          {{ auth_asym_id: "B", tooltip: `Protein B: ${{META.protBId}} (${{META.protBLabel}})` }},
        ],
      }});
    }} catch (err) {{
      console.warn("Mol* style update warning:", err);
    }}
  }}

  viewer.events.loadComplete.subscribe(() => {{
    isReady = true;
    applyBaseStyle();
  }});

  // 3D -> Sequence: click in Mol* pins the corresponding residue in PDBe-KB viewer
  viewer.events.click.subscribe((ev) => {{
    if (!ev || !seqRoot || !seqRoot._ppcApi) return;
    const chain = ev.auth_asym_id || ev.label_asym_id || ev.asym_id;
    const rn = ev.auth_seq_id ?? ev.seq_id;
    if (rn === undefined || rn === null) return;
    const api = seqRoot._ppcApi;
    const idx = chain === "B" ? api.findIdxByResnumB(rn) : api.findIdxByResnumA(rn);
    if (idx >= 0) {{
      syncingFrom3D = true;
      api.pinResidue(idx, true);
      syncingFrom3D = false;
      const rnA = api.data.protA.resnums[idx];
      const aaA = api.data.protA.seq[idx];
      if (syncPill) syncPill.textContent = `Pinned from 3D: ${{aaA}}${{rnA}} (Chain ${{chain}} ${{rn}})`;
    }}
  }});

  // 3D -> Sequence: hover in Mol* moves crosshair in PDBe-KB viewer
  viewer.events.hover.subscribe((ev) => {{
    if (!seqRoot || !seqRoot._ppcApi) return;
    const api = seqRoot._ppcApi;
    if (!ev) {{
      api.hoverResidue(-1);
      return;
    }}
    const chain = ev.auth_asym_id || ev.label_asym_id || ev.asym_id;
    const rn = ev.auth_seq_id ?? ev.seq_id;
    if (rn === undefined || rn === null) return;
    const idx = chain === "B" ? api.findIdxByResnumB(rn) : api.findIdxByResnumA(rn);
    api.hoverResidue(idx);
  }});

  // Sequence -> 3D: hover highlights residue pair in Mol*
  if (seqRoot) {{
    seqRoot.addEventListener("ppc:hover", (ev) => {{
      if (!isReady || syncingFrom3D) return;
      const d = ev.detail || {{}};
      if (d.idx < 0 || d.resnumA === null) {{
        viewer.visual.clearHighlight();
        return;
      }}
      const q = [{{ auth_asym_id: "A", auth_seq_id: d.resnumA }}];
      if (d.pairB) q.push({{ auth_asym_id: "B", auth_seq_id: d.pairB[1] }});
      viewer.visual.highlight({{ data: q, color: "#0284c7" }});
    }});

    // Sequence -> 3D: click/pin focuses Mol* camera on residue pair
    seqRoot.addEventListener("ppc:pin", (ev) => {{
      if (!isReady || syncingFrom3D) return;
      const d = ev.detail || {{}};
      if (d.idx < 0 || d.resnumA === null) {{
        viewer.visual.clearHighlight();
        viewer.visual.reset({{ camera: true }});
        if (syncPill) syncPill.textContent = "Bi-directional sync ready";
        return;
      }}
      const q = [{{ auth_asym_id: "A", auth_seq_id: d.resnumA }}];
      if (d.pairB) q.push({{ auth_asym_id: "B", auth_seq_id: d.pairB[1] }});
      viewer.visual.highlight({{ data: q, color: "#ea580c" }});
      viewer.visual.focus(q);
      if (syncPill) {{
        syncPill.textContent = d.pairB
          ? `Focused: ${{d.aaA}}${{d.resnumA}} (A) ↔ ${{d.pairB[0]}}${{d.pairB[1]}} (B)`
          : `Focused: ${{d.aaA}}${{d.resnumA}} (A)`;
      }}
    }});

    // Sequence -> 3D: clicking a region or motif block zooms Mol* directly onto that segment
    seqRoot.addEventListener("ppc:range-select", (ev) => {{
      if (!isReady) return;
      const d = ev.detail || {{}};
      let q = [];
      if (d.kind === "region" || d.kind === "active-site") {{
        q = [{{ auth_asym_id: "A", beg_auth_seq_id: d.resAStart, end_auth_seq_id: d.resAEnd }}];
      }} else if (d.kind === "all-regions" && META.regions.length) {{
        q = META.regions.map(r => ({{ auth_asym_id: "A", beg_auth_seq_id: r.start, end_auth_seq_id: r.end }}));
      }} else if (d.kind === "all-active-sites" && META.activeSites && META.activeSites.length) {{
        q = META.activeSites.map(s => ({{ auth_asym_id: "A", beg_auth_seq_id: s.start, end_auth_seq_id: s.end }}));
      }} else if (d.kind === "motif") {{
        q = [
          {{ auth_asym_id: "A", beg_auth_seq_id: d.resAStart, end_auth_seq_id: d.resAEnd }},
          {{ auth_asym_id: "B", beg_auth_seq_id: d.resBStart, end_auth_seq_id: d.resBEnd }},
        ];
      }}
      if (q.length) {{
        viewer.visual.focus(q);
        viewer.visual.highlight({{ data: q, color: "#f59e0b" }});
      }}
    }});
  }}

  if (seqRootB) {{
    seqRootB.addEventListener("ppc:hover", (ev) => {{
      if (!isReady || syncingFrom3D) return;
      const d = ev.detail || {{}};
      if (d.idx < 0 || d.resnumA === null) {{
        viewer.visual.clearHighlight();
        return;
      }}
      const q = [{{ auth_asym_id: "B", auth_seq_id: d.resnumA }}];
      if (d.pairB) q.push({{ auth_asym_id: "A", auth_seq_id: d.pairB[1] }});
      viewer.visual.highlight({{ data: q, color: "#0284c7" }});
    }});
    seqRootB.addEventListener("ppc:pin", (ev) => {{
      if (!isReady || syncingFrom3D) return;
      const d = ev.detail || {{}};
      if (d.idx < 0 || d.resnumA === null) {{
        viewer.visual.clearHighlight();
        viewer.visual.reset({{ camera: true }});
        if (syncPill) syncPill.textContent = "Bi-directional sync ready";
        return;
      }}
      const q = [{{ auth_asym_id: "B", auth_seq_id: d.resnumA }}];
      if (d.pairB) q.push({{ auth_asym_id: "A", auth_seq_id: d.pairB[1] }});
      viewer.visual.highlight({{ data: q, color: "#ea580c" }});
      viewer.visual.focus(q);
      if (syncPill) {{
        syncPill.textContent = d.pairB
          ? `Focused: ${{d.aaA}}${{d.resnumA}} (B) ↔ ${{d.pairB[0]}}${{d.pairB[1]}} (A)`
          : `Focused: ${{d.aaA}}${{d.resnumA}} (B)`;
      }}
    }});
  }}

  // 3D toolbar buttons
  const btnReset = document.getElementById("{uid}_btn_reset");
  if (btnReset) btnReset.onclick = () => {{
    if (!isReady) return;
    viewer.visual.clearHighlight();
    viewer.visual.reset({{ camera: true }});
  }};

  const btnSurface = document.getElementById("{uid}_btn_surface");
  if (btnSurface) btnSurface.onclick = () => {{
    if (!isReady) return;
    surfaceOn = !surfaceOn;
    btnSurface.classList.toggle("active", surfaceOn);
    applyBaseStyle();
  }};

  const btnDllr = document.getElementById("{uid}_btn_dllr");
  const dllrLegendEl = document.getElementById("{uid}_dllr_legend");
  const btnIf1 = document.getElementById("{uid}_btn_if1");
  const if1LegendEl = document.getElementById("{uid}_if1_legend");
  if (btnDllr) btnDllr.onclick = () => {{
    if (!isReady || !META.zsSpans || !META.zsSpans.length) return;
    dllrMode = !dllrMode;
    if (dllrMode && if1Mode) {{
      if1Mode = false;
      if (btnIf1) btnIf1.classList.remove("active");
      if (if1LegendEl) if1LegendEl.style.display = "none";
    }}
    btnDllr.classList.toggle("active", dllrMode);
    if (dllrLegendEl) dllrLegendEl.style.display = dllrMode ? "" : "none";
    applyBaseStyle();
  }};
  if (btnIf1) btnIf1.onclick = () => {{
    if (!isReady || !META.if1Spans || !META.if1Spans.length) return;
    if1Mode = !if1Mode;
    if (if1Mode && dllrMode) {{
      dllrMode = false;
      if (btnDllr) btnDllr.classList.remove("active");
      if (dllrLegendEl) dllrLegendEl.style.display = "none";
    }}
    btnIf1.classList.toggle("active", if1Mode);
    if (if1LegendEl) if1LegendEl.style.display = if1Mode ? "" : "none";
    applyBaseStyle();
  }};

  const btnSpin = document.getElementById("{uid}_btn_spin");
  if (btnSpin) btnSpin.onclick = () => {{
    if (!isReady) return;
    spinOn = !spinOn;
    btnSpin.classList.toggle("active", spinOn);
    viewer.visual.toggleSpin(spinOn);
  }};

  const btnReg = document.getElementById("{uid}_btn_regions");
  if (btnReg) btnReg.onclick = () => {{
    if (!isReady || !META.regions.length) return;
    const q = META.regions.map(r => ({{ auth_asym_id: "A", beg_auth_seq_id: r.start, end_auth_seq_id: r.end }}));
    viewer.visual.focus(q);
  }};

  const btnActive = document.getElementById("{uid}_btn_active");
  if (btnActive) btnActive.onclick = () => {{
    if (!isReady || !META.activeSites || !META.activeSites.length) return;
    const q = META.activeSites.map(s => ({{ auth_asym_id: "A", beg_auth_seq_id: s.start, end_auth_seq_id: s.end }}));
    viewer.visual.focus(q);
    viewer.visual.highlight({{ data: q, color: "#f59e0b" }});
  }};

  const btnMotif = document.getElementById("{uid}_btn_motif");
  if (btnMotif) btnMotif.onclick = () => {{
    if (!isReady || !META.topMotif) return;
    const m = META.topMotif;
    viewer.visual.focus([
      {{ auth_asym_id: "A", beg_auth_seq_id: m.resAStart, end_auth_seq_id: m.resAEnd }},
      {{ auth_asym_id: "B", beg_auth_seq_id: m.resBStart, end_auth_seq_id: m.resBEnd }},
    ]);
  }};

  viewer.render(molContainer, {{
    customData: {{ url: pdbUrl, format: "pdb", binary: false }},
    hideControls: true,
    hideCanvasControls: ["expand", "animation"],
    bgColor: {{ r: 255, g: 255, b: 255 }},
    landscape: true,
  }});
}})();
</script>
</body>
</html>
"""
