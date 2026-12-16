"""Tests for high-level pipeline (compare_proteins, batch_compare) and CLI subcommands."""

from __future__ import annotations

import json
from pathlib import Path

from protein_pair_compare.cli import main as cli_main
from protein_pair_compare.pipeline import batch_compare, compare_loaded_proteins, compare_proteins
from protein_pair_compare.structures import load_protein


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
        "per_residue_profile_b",
        "summary_json",
        "sequence_viewer_html",
        "molstar_report_html",
        "matrices_png",
        "profile_1d_png",
        "profile_1d_b_png",
    ]:
        assert written[key].exists() and written[key].stat().st_size > 0
    df_b = res.per_residue_b_df()
    assert len(df_b) == len(res.prot_b["seq"])
    assert {"resnum_B", "aa_B", "blosum62_global", "tm_dist_A", "nearest_ca_dist_A"} <= set(df_b.columns)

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
    assert "disruptive_substitutions" in written and written["disruptive_substitutions"].exists()
    assert "zero_shot" in d["plm"]
    assert "zs_dllr" in res.per_residue_df().columns
    assert "zs_entropy_bits" in res.per_residue_df().columns


def test_compare_loaded_proteins_with_enzyme_and_creep(helix_pair_pdbs, mock_esm_env, tmp_path: Path):
    path_a, path_b = helix_pair_pdbs
    prot_a = load_protein(str(path_a))
    prot_b = load_protein(str(path_b))
    prot_a["ec_numbers"] = ["3.4.21.4"]
    prot_b["ec_numbers"] = ["3.4.21.1"]
    prot_a["reactions"] = [{"name": "Hydrolysis", "ec_number": "3.4.21.4", "rhea_ids": ["RHEA:10001"]}]
    prot_b["reactions"] = [{"name": "Hydrolysis", "ec_number": "3.4.21.1", "rhea_ids": ["RHEA:10001"]}]
    prot_a["active_sites"] = [{"start": 6, "end": 6, "description": "Catalytic His"}]

    res = compare_loaded_proteins(
        prot_a,
        prot_b,
        run_plm=True,
        plm_model="esmc-300m",
        zs_mode="wt-marginal",
        include_enzyme=True,
        run_creep=True,
    )
    d = res.to_dict()
    assert d["plm"]["model_family"] == "esmc"
    assert d["plm"]["zero_shot"]["mode"] == "wt-marginal"
    assert d["enzyme"]["ec"]["max_match_level"] == 3
    assert d["enzyme"]["creep"]["embedding_dim"] == 256
    assert "is_active_site_A" in res.per_residue_df().columns
    assert "EC Number" in res.info_df().columns
    assert "4. Enzyme (CREEP)" in res.summary_df()["Layer"].values

    written = res.save_outputs(tmp_path / "out_enz", save_plots=True, save_html=True, save_json=True)
    assert written["disruptive_substitutions"].exists()
    assert written["profile_1d_png"].exists()


def test_cli_compare_and_batch_offline(helix_pair_pdbs, ca_only_pdb, tmp_path: Path, capsys):
    path_a, path_b = helix_pair_pdbs
    out_cmp = tmp_path / "cli_cmp"
    rc = cli_main([
        "compare",
        str(path_a),
        str(path_b),
        "--no-plm",
        "--allergen",
        "--enzyme",
        "--zs-mode",
        "off",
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
    assert "enzyme" in parsed_json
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


def test_compare_and_cli_with_zerop_conformal_and_esm_if1(
    helix_pair_pdbs, mock_esm_if1_env, tmp_path: Path, capsys
):
    path_a, path_b = helix_pair_pdbs
    res = compare_proteins(
        str(path_a),
        str(path_b),
        run_plm=False,
        run_zerop=True,
        zerop_aa_weight=1.4,
        include_conformal=True,
        conformal_metric="tm_max",
        conformal_alpha=0.10,
        run_esm_if1=True,
    )
    assert res.zerop_res is not None
    assert res.conformal_res is not None
    assert res.if1_res is not None
    d = res.to_dict()
    assert d["zerop"]["swrev3d"] > 200.0
    assert d["zerop"]["sva"]["fold_p"] > 0.50
    assert 0.0 <= d["conformal"]["p0"] <= d["conformal"]["p_calibrated"] <= d["conformal"]["p1"] <= 1.0
    assert d["inverse_folding"]["n_substituted"] >= 2
    assert not res.destabilizing_substitutions_df().empty
    pr_cols = set(res.per_residue_df().columns)
    assert {"zerop_cos_aligned", "zerop_cos_max", "esm_if1_dllr", "esm_if1_entropy_bits"} <= pr_cols
    pr_b_cols = set(res.per_residue_b_df().columns)
    assert {"resnum_B", "zerop_cos_aligned", "zerop_cos_max", "tm_dist_A"} <= pr_b_cols

    out_dir = tmp_path / "out_v05"
    written = res.save_outputs(out_dir, save_plots=True, save_html=True, save_json=True)
    assert "esm_if1_substitutions" in written and written["esm_if1_substitutions"].exists()
    assert written["profile_1d_png"].exists()
    assert written["profile_1d_b_png"].exists()
    assert written["per_residue_profile_b"].exists()

    # CLI flags --zerop --conformal --esm-if1
    out_cli = tmp_path / "cli_v05"
    rc = cli_main([
        "compare",
        str(path_a),
        str(path_b),
        "--no-plm",
        "--zerop",
        "--zerop-aa-weight",
        "0.0",
        "--conformal",
        "--conformal-alpha",
        "0.10",
        "--esm-if1",
        "--json",
        "--out",
        str(out_cli),
    ])
    assert rc == 0
    cli_json = json.loads(capsys.readouterr().out)
    assert cli_json["zerop"]["aa_weight"] == 0.0
    assert "conformal" in cli_json
    assert "inverse_folding" in cli_json
    assert (out_cli / "esm_if1_substitutions.csv").exists()

    # Batch API with run_zerop + include_conformal
    bdf, _ = batch_compare(
        str(path_a),
        [str(path_b)],
        run_plm=False,
        run_zerop=True,
        include_conformal=True,
    )
    assert "0p swrev3d" in bdf.columns
    assert "0p P(Fold)" in bdf.columns
    assert "CPR P(match)" in bdf.columns

