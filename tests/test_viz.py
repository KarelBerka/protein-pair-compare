"""Tests for PDBe-KB widget, unified PDBe Mol* HTML report, JS syntax, static plots, and notebook syntax."""

from __future__ import annotations

import ast
import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from protein_pair_compare.pipeline import compare_loaded_proteins, compare_proteins
from protein_pair_compare.structures import load_protein
from protein_pair_compare.viz.molstar_report import PDBE_MOLSTAR_VERSION, build_molstar_report_html
from protein_pair_compare.viz.pdbekb import build_pdbekb_widget_html


def _validate_html_scripts_with_node(html: str, tmp_path: Path, prefix: str) -> None:
    node_bin = shutil.which("node")
    if not node_bin:
        pytest.skip("Node.js not installed; skipping JS syntax check")
    scripts = re.findall(r"<script>(.*?)</script>", html, flags=re.S)
    assert len(scripts) >= 1, "Expected inline <script> blocks in HTML"
    for idx, js in enumerate(scripts):
        js_file = tmp_path / f"{prefix}_{idx}.js"
        js_file.write_text(js, encoding="utf-8")
        proc = subprocess.run([node_bin, "--check", str(js_file)], capture_output=True, text=True)
        assert proc.returncode == 0, f"JS syntax error in {prefix}_{idx}.js:\n{proc.stderr}"


def test_pdbekb_widget_no_plm_and_balanced_dom(helix_pair_pdbs, tmp_path: Path):
    path_a, path_b = helix_pair_pdbs
    res = compare_proteins(str(path_a), str(path_b), run_plm=False, highlight_regions_a="4-8", regions_label="Pocket")

    inline_html = build_pdbekb_widget_html(res, standalone=False)
    assert not inline_html.lstrip().startswith("<!DOCTYPE")
    assert inline_html.count("<div") == inline_html.count("</div>")
    assert "Pocket" in inline_html
    assert '"hasAllergen": false' in inline_html
    assert '"hasPlm": false' in inline_html

    standalone_html = build_pdbekb_widget_html(res, standalone=True)
    assert standalone_html.startswith("<!DOCTYPE html>")
    _validate_html_scripts_with_node(standalone_html, tmp_path, "pdbekb_noplm")

    standalone_b_html = build_pdbekb_widget_html(res, standalone=True, reference="B")
    assert '"axisRole": "B"' in standalone_b_html
    assert "Pairing A:" in standalone_b_html
    _validate_html_scripts_with_node(standalone_b_html, tmp_path, "pdbekb_noplm_b")


def test_unified_molstar_report_with_plm_and_sync_hooks(helix_pair_pdbs, mock_esm_env, tmp_path: Path):
    path_a, path_b = helix_pair_pdbs
    res = compare_proteins(
        str(path_a),
        str(path_b),
        run_plm=True,
        plm_model="mock-esm",
        motif_window=8,
        highlight_regions_a="5-10",
        regions_label="Binding Site",
        include_allergenicity=True,
    )
    report_html = build_molstar_report_html(res)
    assert f"pdbe-molstar@{PDBE_MOLSTAR_VERSION}" in report_html
    assert "new PDBeMolstarPlugin()" in report_html
    assert "ppc:hover" in report_html
    assert "ppc:pin" in report_html
    assert "ppc:range-select" in report_html
    assert "viewer.events.click.subscribe" in report_html
    assert "viewer.events.hover.subscribe" in report_html
    assert "Binding Site" in report_html
    assert "Offline mode" in report_html
    assert "Color by ΔLLR" in report_html
    assert "Zero-Shot Impact (ΔLLR)" in report_html
    _validate_html_scripts_with_node(report_html, tmp_path, "molstar_report")


def test_unified_molstar_report_with_enzyme_active_sites_and_creep(helix_pair_pdbs, mock_esm_env, tmp_path: Path):
    path_a, path_b = helix_pair_pdbs
    prot_a = load_protein(str(path_a))
    prot_b = load_protein(str(path_b))
    prot_a["ec_numbers"] = ["3.4.21.4"]
    prot_b["ec_numbers"] = ["3.4.21.4"]
    prot_a["active_sites"] = [{"start": 6, "end": 6, "description": "Proton acceptor"}]

    res = compare_loaded_proteins(
        prot_a,
        prot_b,
        run_plm=True,
        plm_model="esmc-300m",
        zs_mode="wt-marginal",
        include_enzyme=True,
        run_creep=True,
    )
    report_html = build_molstar_report_html(res)
    assert "Focus Active Sites" in report_html
    assert "Active Sites (UniProt)" in report_html
    assert "Color by ΔLLR" in report_html
    assert "CREEP cos:" in report_html
    assert "EC match: L4/4" in report_html
    assert "Methods &amp; References" in report_html
    assert "10.48550/arXiv.2406.15669" in report_html
    assert "10.1093/nar/gkab1016" in report_html
    assert "10.1101/2021.07.09.450648" in report_html
    ref_keys = {r["key"] for r in res.references()}
    assert {"tm_align_2005", "esmc_2024", "eba_2024", "meier_zeroshot_2021", "care_creep_2024", "rhea_2022"} <= ref_keys
    assert not res.references_df().empty
    _validate_html_scripts_with_node(report_html, tmp_path, "molstar_enzyme_report")


def test_unified_molstar_report_with_zerop_conformal_and_esm_if1(
    helix_pair_pdbs, mock_esm_if1_env, tmp_path: Path
):
    path_a, path_b = helix_pair_pdbs
    res = compare_proteins(
        str(path_a),
        str(path_b),
        run_plm=True,
        plm_model="mock-esm",
        run_zerop=True,
        include_conformal=True,
        run_esm_if1=True,
    )
    report_html = build_molstar_report_html(res)
    assert "0p P(Fold):" in report_html
    assert "ESM-IF1 ΔLL:" in report_html
    assert "CPR P:" in report_html
    assert "Color by ESM-IF1" in report_html
    assert "0p Cα Descriptor Cosine" in report_html
    assert "3D Inverse Folding (ESM-IF1 ΔLLR)" in report_html
    assert "0p (Cα geometry)" in report_html
    assert "Comparison Along Protein B" in report_html
    assert '"axisRole": "B"' in report_html
    assert "High (above threshold)" in report_html
    assert "10.64898/2026.12.03.771265" in report_html
    assert "10.1038/s41467-024-55676-y" in report_html
    assert "10.1101/2022.04.10.487779" in report_html
    assert "10.1126/science.aed6123" in report_html
    ref_keys = {r["key"] for r in res.references()}
    assert {"zerop_2026", "cpr_2025", "venn_abers_2014", "esm_if1_2022", "syntnpb_2026"} <= ref_keys
    _validate_html_scripts_with_node(report_html, tmp_path, "molstar_v05_report")


def test_colab_notebook_json_and_python_syntax():
    nb_path = Path(__file__).resolve().parents[1] / "Protein_Pair_Comparison_Sequence_Structure_pLM.ipynb"
    assert nb_path.exists()
    nb = json.loads(nb_path.read_text(encoding="utf-8"))
    assert nb["nbformat"] == 4
    code_cells = [c for c in nb["cells"] if c["cell_type"] == "code"]
    assert len(code_cells) >= 6
    for c in code_cells:
        src = "".join(ln for ln in c["source"] if not ln.lstrip().startswith("%"))
        ast.parse(src)
