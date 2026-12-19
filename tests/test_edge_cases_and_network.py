"""Offline edge-case tests and live network integration smoke tests."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from protein_pair_compare.pipeline import compare_loaded_proteins, compare_proteins
from protein_pair_compare.structures import load_protein


def _write_pdb_with_resnums(path: Path, resnums: list[int], seq: str, bfactor: float = 90.0) -> None:
    aa3 = {
        "A": "ALA",
        "C": "CYS",
        "D": "ASP",
        "E": "GLU",
        "F": "PHE",
        "G": "GLY",
        "H": "HIS",
        "I": "ILE",
        "K": "LYS",
        "L": "LEU",
        "M": "MET",
        "N": "ASN",
        "P": "PRO",
        "Q": "GLN",
        "R": "ARG",
        "S": "SER",
        "T": "THR",
        "V": "VAL",
        "W": "TRP",
        "Y": "TYR",
    }
    lines: list[str] = []
    serial = 1
    for idx, (rn, aa) in enumerate(zip(resnums, seq, strict=True)):
        theta = np.deg2rad(idx * 100.0)
        x = 2.3 * np.cos(theta)
        y = 2.3 * np.sin(theta)
        z = 1.5 * idx
        r3 = aa3.get(aa, "ALA")
        rec = "HETATM" if aa == "M" and idx == 2 else "ATOM  "
        resname = "MSE" if rec == "HETATM" else r3
        if rec == "HETATM":
            # Include N and C backbone atoms so _is_protein_residue accepts incorporated MSE
            for aname, dx, dy, dz, el in (
                ("N", -1.2, 0.0, -0.5, "N"),
                ("CA", 0.0, 0.0, 0.0, "C"),
                ("C", 1.2, 0.0, 0.5, "C"),
            ):
                lines.append(
                    f"{rec}{serial:5d}  {aname:<3s} {resname:>3s} A{rn:4d}    "
                    f"{x + dx:8.3f}{y + dy:8.3f}{z + dz:8.3f}  1.00{bfactor:6.2f}          {el:>2s}"
                )
                serial += 1
        else:
            lines.append(
                f"{rec}{serial:5d}  CA  {resname:>3s} A{rn:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00{bfactor:6.2f}           C"
            )
            serial += 1
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_discontinuous_negative_resnums_and_mse_edge_case(tmp_path: Path):
    seq = "ACMFGHIKLMNPQRSTVWY"
    # Includes negative resnum, gap between 5 and 20, and MSE HETATM at index 2
    resnums_a = [-3, -2, -1, 0, 1, 2, 3, 4, 5, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29]
    resnums_b = list(range(10, 10 + len(seq)))
    path_a = tmp_path / "disc_a.pdb"
    path_b = tmp_path / "disc_b.pdb"
    _write_pdb_with_resnums(path_a, resnums_a, seq, bfactor=91.0)
    _write_pdb_with_resnums(path_b, resnums_b, seq, bfactor=35.0)  # low-pLDDT / disordered

    prot_a = load_protein(str(path_a))
    prot_b = load_protein(str(path_b))
    assert int(prot_a["resnums"][0]) == -3
    assert prot_a["seq"][2] == "M"
    assert float(np.mean(prot_b["plddt"])) < 50.0

    res = compare_loaded_proteins(
        prot_a,
        prot_b,
        run_plm=False,
        run_zerop=True,
        include_conformal=True,
        include_enzyme=True,
    )
    assert res.struct_res["tm_max"] > 0.90
    assert res.zerop_res is not None and res.zerop_res["tm_path"] > 0.90
    assert res.conformal_res is not None and res.conformal_res["is_empirical"] is False
    # Missing active-site annotations must return None cleanly
    assert res.enzyme_res is not None and res.enzyme_res["active_site_stats"] is None


@pytest.mark.network
def test_live_twilight_globins_end_to_end(tmp_path: Path):
    res = compare_proteins(
        "P02144",
        "P68871",
        run_plm=False,
        run_zerop=True,
        include_conformal=True,
        cache_dir=tmp_path / "cache",
    )
    assert res.struct_res["tm_max"] > 0.70
    assert res.seq_res["global_identity_minlen_pct"] < 40.0
    assert res.zerop_res is not None and res.zerop_res["sva"]["fold_p"] > 0.90
    assert res.conformal_res is not None and res.conformal_res["p_calibrated"] > 0.90


@pytest.mark.network
def test_live_serine_proteases_enzyme_layer(tmp_path: Path):
    res = compare_proteins(
        "P00760",
        "P00766",
        run_plm=False,
        run_zerop=True,
        include_enzyme=True,
        include_conformal=True,
        cache_dir=tmp_path / "cache",
    )
    assert res.struct_res["tm_max"] > 0.80
    assert res.enzyme_res is not None
    assert res.enzyme_res["ec"]["max_match_level"] == 3
    act = res.enzyme_res["active_site_stats"]
    assert act is not None and act["aligned_res"] == 3 and act["rmsd_A"] < 1.5
