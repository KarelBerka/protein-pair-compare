"""Tests for high-level pipeline (compare_proteins, batch_compare) and CLI subcommands."""

from __future__ import annotations

import json
from pathlib import Path

from protein_pair_compare.cli import main as cli_main
from protein_pair_compare.pipeline import batch_compare, compare_proteins


def test_compare_proteins_no_plm_and_save_outputs(helix_pair_pdbs, tmp_path: Path):
    path_a, path_b = helix_pair_pdbs
    res = compare_proteins(
        str(path_a),
        str(path_b),
        label_a="Helix A",
        label_b="Helix B",
        run_plm=False,
        highlight_regions_a="5-10",
        regions_label="Core helix",
        include_allergenicity=False,
    )
    assert res.plm_res is None
    assert "FAO/WHO" not in res.summary_df()["Layer"].str.cat()
    assert "Core helix (A)" in res.summary_df()["Layer"].values
    assert res.motifs_df().empty

    out_dir = tmp_path / "out_no_plm"
    written = res.save_outputs(out_dir, save_plots=True, save_html=True, save_json=True)
    assert "candidate_motifs" not in written
    for key in [
        "metrics_summary",
        "per_residue_profile",
        "summary_json",
        "sequence_viewer_html",
        "molstar_report_html",
        "matrices_png",
        "profile_1d_png",
    ]:
        assert written[key].exists() and written[key].stat().st_size > 0

    payload = json.loads(written["summary_json"].read_text(encoding="utf-8"))
    assert "allergenicity" not in payload
    assert "plm" not in payload
    assert payload["highlighted_regions"]["label"] == "Core helix"


def test_compare_proteins_with_plm_and_allergen_mode(helix_pair_pdbs, mock_esm_env, tmp_path: Path):
    path_a, path_b = helix_pair_pdbs
    res = compare_proteins(
        str(path_a),
        str(path_b),
        run_plm=True,
        plm_model="mock-esm",
        motif_window=8,
        include_allergenicity=True,
        highlight_regions_a="4-12",
        regions_label="IgE Epitopes",
    )
    assert res.plm_res is not None
    d = res.to_dict()
    assert "allergenicity" in d
    assert "plm" in d
    assert d["allergenicity"]["longest_exact_len"] >= 6

    written = res.save_outputs(tmp_path / "out_full", save_plots=True, save_html=True, save_json=True)
    assert "candidate_motifs" in written and written["candidate_motifs"].exists()


def test_cli_compare_and_batch_offline(helix_pair_pdbs, ca_only_pdb, tmp_path: Path, capsys):
    path_a, path_b = helix_pair_pdbs
    out_cmp = tmp_path / "cli_cmp"
    rc = cli_main([
        "compare",
        str(path_a),
        str(path_b),
        "--no-plm",
        "--allergen",
        "--regions",
        "4-10",
        "--regions-label",
        "Pocket",
        "--json",
        "--out",
        str(out_cmp),
    ])
    assert rc == 0
    stdout = capsys.readouterr().out
    parsed_json = json.loads(stdout)
    assert parsed_json["structure"]["tm_max"] > 0.75
    assert (out_cmp / "report_pdbe_kb_molstar.html").exists()

    # Batch subcommand with --targets-file and --save-reports
    targets_file = tmp_path / "targets.txt"
    targets_file.write_text(f"{path_b}\n{ca_only_pdb}\n", encoding="utf-8")
    out_bat = tmp_path / "cli_bat"
    rc_bat = cli_main([
        "batch",
        str(path_a),
        "--targets-file",
        str(targets_file),
        "--no-plm",
        "--save-reports",
        "--out",
        str(out_bat),
    ])
    assert rc_bat == 0
    assert (out_bat / "batch_comparison.csv").exists()
    assert (out_bat / "batch_similarity_map.png").exists()
    reports = list((out_bat / "reports").glob("*.html"))
    assert len(reports) == 2


def test_batch_compare_api_no_plm(helix_pair_pdbs, ca_only_pdb):
    path_a, path_b = helix_pair_pdbs
    df, results = batch_compare(str(path_a), [str(path_b), str(ca_only_pdb)], run_plm=False)
    assert len(df) == 2
    assert len(results) == 2
    assert "pLM EBA (norm.)" not in df.columns
    assert "FAO/WHO 80-AA (%)" not in df.columns
