"""Tests for the opt-in Enzyme & Catalytic Similarity Layer (EC hierarchy, Rhea, active sites, CREEP)."""

from __future__ import annotations

import numpy as np
import pytest

from protein_pair_compare.enzyme import (
    CREEP_HF_REPO,
    CREEP_HF_REVISION,
    compare_ec_hierarchy,
    compute_creep_similarity,
    compute_enzyme_layer,
    extract_creep_embedding,
)
from protein_pair_compare.structure_align import compute_structure_layer
from protein_pair_compare.structures import fetch_uniprot_metadata, load_protein


def test_compare_ec_hierarchy_levels():
    r4 = compare_ec_hierarchy(["3.4.21.4"], ["3.4.21.4"])
    assert r4["max_match_level"] == 4
    assert "Hydrolases" in r4["match_label"]

    r3 = compare_ec_hierarchy(["3.4.21.4"], ["3.4.21.1"])
    assert r3["max_match_level"] == 3
    assert r3["best_pair"] == ("3.4.21.4", "3.4.21.1")

    r2 = compare_ec_hierarchy(["1.1.1.27"], ["1.1.99.5"])
    assert r2["max_match_level"] == 2
    assert "Oxidoreductases" in r2["match_label"]

    r0 = compare_ec_hierarchy(["3.4.21.4"], ["1.1.1.27"])
    assert r0["max_match_level"] == 0

    r_wild = compare_ec_hierarchy(["3.4.21.-"], ["3.4.21.-"])
    assert r_wild["max_match_level"] == 3

    r_none = compare_ec_hierarchy([], ["3.4.21.4"])
    assert r_none["max_match_level"] is None


def test_fetch_uniprot_metadata_parses_ec_rhea_and_active_sites(monkeypatch):
    sample_json = {
        "proteinDescription": {
            "recommendedName": {
                "fullName": {"value": "Cationic trypsin"},
                "ecNumbers": [{"value": "3.4.21.4"}],
            }
        },
        "organism": {"scientificName": "Bos taurus"},
        "sequence": {"length": 243},
        "features": [
            {"type": "Signal", "location": {"start": {"value": 1}, "end": {"value": 15}}},
            {
                "type": "Active site",
                "location": {"start": {"value": 63}, "end": {"value": 63}},
                "description": "Charge relay system",
            },
            {
                "type": "Binding site",
                "location": {"start": {"value": 194}, "end": {"value": 194}},
                "ligand": {"name": "Ca(2+)"},
            },
        ],
        "comments": [
            {
                "commentType": "CATALYTIC ACTIVITY",
                "reaction": {
                    "name": "Preferential cleavage: Arg-|-Xaa, Lys-|-Xaa",
                    "ecNumber": "3.4.21.4",
                    "reactionCrossReferences": [{"database": "Rhea", "id": "RHEA:10001"}],
                },
            }
        ],
        "uniProtKBCrossReferences": [{"database": "PDB", "id": "1S0Q"}],
    }

    class FakeResp:
        def raise_for_status(self):
            return None

        def json(self):
            return sample_json

    monkeypatch.setattr("protein_pair_compare.structures.requests.get", lambda url, timeout=30: FakeResp())
    meta = fetch_uniprot_metadata("P00760")
    assert meta["signal_end"] == 15
    assert meta["ec_numbers"] == ["3.4.21.4"]
    assert meta["reactions"][0]["rhea_ids"] == ["RHEA:10001"]
    assert meta["active_sites"] == [{"start": 63, "end": 63, "description": "Charge relay system"}]
    assert meta["binding_sites"] == [{"start": 194, "end": 194, "description": "Ca(2+)"}]


def test_enzyme_layer_active_sites_and_mocked_creep(helix_pair_pdbs, mock_esm_env):
    path_a, path_b = helix_pair_pdbs
    prot_a = load_protein(str(path_a))
    prot_b = load_protein(str(path_b))

    prot_a["ec_numbers"] = ["3.4.21.4"]
    prot_b["ec_numbers"] = ["3.4.21.1"]
    prot_a["reactions"] = [{"name": "Peptide hydrolysis", "ec_number": "3.4.21.4", "rhea_ids": ["RHEA:10001", "RHEA:20002"]}]
    prot_b["reactions"] = [{"name": "Peptide hydrolysis", "ec_number": "3.4.21.1", "rhea_ids": ["RHEA:10001"]}]

    st = compute_structure_layer(prot_a, prot_b)
    # Pick one conserved and one substituted structurally aligned pair to verify exact 50% active-site conservation
    conserved_pair = next((i, j) for i, j in st["aligned_pairs"] if prot_a["seq"][i] == prot_b["seq"][j])
    diff_pair = next((i, j) for i, j in st["aligned_pairs"] if prot_a["seq"][i] != prot_b["seq"][j])
    rn_cons = int(prot_a["resnums"][conserved_pair[0]])
    rn_diff = int(prot_a["resnums"][diff_pair[0]])
    prot_a["active_sites"] = [
        {"start": rn_cons, "end": rn_cons, "description": "Proton acceptor"},
        {"start": rn_diff, "end": rn_diff, "description": "Nucleophile"},
    ]

    enz = compute_enzyme_layer(prot_a, prot_b, st, run_creep=True, creep_split="easy_split")

    assert enz["ec"]["max_match_level"] == 3
    assert enz["shared_rhea"] == ["RHEA:10001"]
    assert enz["active_site_stats"] is not None
    assert enz["active_site_stats"]["total_res"] == 2
    assert enz["active_site_stats"]["aligned_res"] == 2
    assert enz["active_site_stats"]["rmsd_A"] < 1.0
    assert enz["active_site_stats"]["conserved_aa"] == 1
    assert enz["active_site_stats"]["conserved_pct"] == 50.0

    assert enz["creep"] is not None
    assert enz["creep"]["repo"] == CREEP_HF_REPO
    assert enz["creep"]["embedding_dim"] == 256
    assert -1.0 <= enz["creep"]["cosine_similarity"] <= 1.0
    assert any("protein_model.pth" in fn for _, fn in mock_esm_env["hf_downloads"])
    assert any("protein2latent_model.pth" in fn for _, fn in mock_esm_env["hf_downloads"])
    assert all(kw.get("revision") == CREEP_HF_REVISION for _, _, kw in mock_esm_env["hf_download_kwargs"])

    # Verify long sequence (>512 AA) windowing & embedding caching in CREEP
    long_seq = ("ACDEFGHIKLMNPQRSTVWY" * 30)[:600]
    v1 = extract_creep_embedding(long_seq, split="easy_split", max_aa=512)
    calls_mid = mock_esm_env["calls"]
    v2 = extract_creep_embedding(long_seq, split="easy_split", max_aa=512)
    assert v1.shape == (256,)
    assert np.isclose(np.linalg.norm(v1), 1.0, atol=1e-5)
    assert mock_esm_env["calls"] == calls_mid
    assert np.array_equal(v1, v2)

    with pytest.raises(ValueError, match="Unknown CREEP split"):
        compute_creep_similarity("ACDEF", "ACDEF", split="invalid_split")
