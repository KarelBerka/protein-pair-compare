"""Tests for Layer 2 TM-align structural superposition, full-atom transform, and region RMSD."""

from __future__ import annotations

import io

import numpy as np
import pytest
from Bio.PDB import PDBParser

from protein_pair_compare.structure_align import compute_structure_layer
from protein_pair_compare.structures import build_pdb_string, load_protein


def test_tm_align_recovers_rotation_and_full_atom_coords(helix_pair_pdbs):
    path_a, path_b = helix_pair_pdbs
    prot_a = load_protein(str(path_a))
    prot_b = load_protein(str(path_b))

    st = compute_structure_layer(prot_a, prot_b, highlight_regions_a={5, 6, 7, 8, 9, 10})
    assert st["tm_max"] > 0.75
    assert st["rmsd_A"] < 0.5
    assert st["region_stats"] is not None
    assert st["region_stats"]["region_total_res"] == 6
    assert st["region_stats"]["region_rmsd_A"] < 0.5

    # Full-atom PDB transformed by verified (rot_matrix, trans_vec) must match coords_a_sup
    pdb_sup = build_pdb_string(prot_a, chain_id="A", rot_matrix=st["rot_matrix"], trans_vec=st["trans_vec"])
    parsed = PDBParser(QUIET=True).get_structure("sup", io.StringIO(pdb_sup))
    ca_sup = np.vstack([r["CA"].get_coord() for r in list(parsed[0])[0]])
    assert float(np.max(np.abs(ca_sup - st["coords_a_sup"]))) < 0.002


def test_non_matching_regions_returns_none(helix_pair_pdbs):
    path_a, path_b = helix_pair_pdbs
    prot_a = load_protein(str(path_a))
    prot_b = load_protein(str(path_b))

    st = compute_structure_layer(prot_a, prot_b, highlight_regions_a={9999})
    assert st["region_stats"] is None


def test_short_chain_raises_value_error():
    tiny = {"seq": "AC", "coords": np.zeros((2, 3)), "resnums": np.array([1, 2])}
    with pytest.raises(ValueError, match="at least 3 residues"):
        compute_structure_layer(tiny, tiny)
