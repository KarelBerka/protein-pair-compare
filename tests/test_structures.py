"""Tests for structure loading, residue range parsing, DSSP secondary structure, RSA, and PDB export."""

from __future__ import annotations

import io

import numpy as np
import pytest
from Bio.PDB import PDBParser

from protein_pair_compare.structures import (
    build_combined_superposed_pdb,
    build_pdb_string,
    load_protein,
    parse_residue_ranges,
)


def test_parse_residue_ranges_handles_negative_and_endash():
    assert parse_residue_ranges("-3-2, 10, 15–17") == {-3, -2, -1, 0, 1, 2, 10, 15, 16, 17}
    assert parse_residue_ranges("20-18") == {18, 19, 20}
    assert parse_residue_ranges("-5") == {-5}
    assert parse_residue_ranges("") == set()
    assert parse_residue_ranges(None) == set()
    assert parse_residue_ranges([3, 7, 3]) == {3, 7}
    with pytest.raises(ValueError):
        parse_residue_ranges("abc")


def test_load_local_pdb_with_mse_dssp_and_rsa(helix_pair_pdbs):
    path_a, path_b = helix_pair_pdbs
    prot_a = load_protein(str(path_a), label="Helix A")
    prot_b = load_protein(f"{path_b}:B", label="Helix B")

    assert len(prot_a["seq"]) == 28
    # Index 4 was written as HETATM MSE -> should map cleanly to 'M'
    assert prot_a["seq"][4] == "M"
    assert prot_a["has_full_atoms"] is True
    # Ideal right-handed helix should yield alpha-helix ('H') assignments via Kabsch-Sander
    assert prot_a["ss"].count("H") >= 16, f"Expected alpha-helix assignment, got: {prot_a['ss']}"
    # Shrake-Rupley RSA should be finite and within [0, 100]
    assert np.all(np.isfinite(prot_a["rsa"]))
    assert float(np.min(prot_a["rsa"])) >= 0.0 and float(np.max(prot_a["rsa"])) <= 100.0

    # Negative PDB starting residue numbers preserved on Helix B (-2..27)
    assert int(prot_b["resnums"][0]) == -2
    assert int(prot_b["resnums"][-1]) == 27


def test_ca_only_fallback(ca_only_pdb):
    prot = load_protein(str(ca_only_pdb), label="CA-only")
    assert len(prot["seq"]) == 20
    assert prot["has_full_atoms"] is False
    assert prot["ss"] == "C" * 20
    assert np.all(np.isnan(prot["rsa"]))

    pdb_str = build_pdb_string(prot, chain_id="A")
    parsed = PDBParser(QUIET=True).get_structure("ca", io.StringIO(pdb_str))
    atoms = list(parsed.get_atoms())
    assert len(atoms) == 20
    assert all(a.get_name() == "CA" for a in atoms)


def test_build_combined_superposed_pdb_has_two_chains(helix_pair_pdbs):
    from protein_pair_compare.structure_align import compute_structure_layer

    path_a, path_b = helix_pair_pdbs
    prot_a = load_protein(str(path_a))
    prot_b = load_protein(str(path_b))
    st = compute_structure_layer(prot_a, prot_b)

    combined = build_combined_superposed_pdb(prot_a, prot_b, st)
    struct = PDBParser(QUIET=True).get_structure("comb", io.StringIO(combined))
    chain_ids = [c.id for c in struct[0]]
    assert chain_ids == ["A", "B"]
    assert len(list(struct[0]["A"])) == len(prot_a["seq"])
    assert len(list(struct[0]["B"])) == len(prot_b["seq"])
