"""Reproducible Python reference benchmark runner for protein-pair-compare.

Runs the Python core stack (sequence BLOSUM62, C++ tmtools TM-align, pure-NumPy 0p C-alpha,
and Conformal Protein Retrieval) across the independent pair list in ``benchmarks/pairs.json``
and saves cached structures + structured outputs for cross-implementation parity checks against
the TypeScript web app (``benchmarks/run_web_parity.ts``).

Usage:
    python benchmarks/run_validation.py --out benchmarks/out
"""

from __future__ import annotations

import argparse
import csv
import json
import platform
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

from protein_pair_compare import __version__
from protein_pair_compare.conformal import compute_conformal_layer
from protein_pair_compare.sequence import compute_sequence_layer
from protein_pair_compare.structure_align import compute_structure_layer
from protein_pair_compare.structures import load_protein
from protein_pair_compare.zerop import compute_zerop_layer


def _write_simple_ca_pdb(prot: dict[str, Any], out_path: Path) -> None:
    """Write exact loaded CA coordinates to a minimal PDB so TS loads identical residues/trimming."""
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
        "X": "UNK",
    }
    lines: list[str] = []
    seq = prot["seq"]
    coords = prot["coords"]
    resnums = prot["resnums"]
    plddt = prot["plddt"]
    for i, aa in enumerate(seq):
        rn = int(resnums[i])
        x, y, z = float(coords[i, 0]), float(coords[i, 1]), float(coords[i, 2])
        b = float(plddt[i])
        r3 = aa3.get(aa, "UNK")
        lines.append(
            f"ATOM  {i + 1:5d}  CA  {r3:>3s} A{rn:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00{b:6.2f}           C"
        )
    lines.append("END")
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="Run protein-pair-compare Python validation benchmark.")
    parser.add_argument("--pairs", default="benchmarks/pairs.json", help="Path to pairs JSON file.")
    parser.add_argument("--out", default="benchmarks/out", help="Output directory for results and cached CA PDBs.")
    parser.add_argument("--cache-dir", default="benchmarks/structures_cache", help="Download cache directory.")
    args = parser.parse_args()

    pairs_path = Path(args.pairs)
    out_dir = Path(args.out)
    pdb_dir = out_dir / "ca_pdbs"
    out_dir.mkdir(parents=True, exist_ok=True)
    pdb_dir.mkdir(parents=True, exist_ok=True)

    pairs: list[dict[str, str]] = json.loads(pairs_path.read_text(encoding="utf-8"))
    prot_cache: dict[str, dict[str, Any]] = {}
    results: list[dict[str, Any]] = []
    errors: list[dict[str, str]] = []

    t_start = time.perf_counter()
    for entry in pairs:
        pid = entry["id"]
        pa_id = entry["protein_a"]
        pb_id = entry["protein_b"]
        cat = entry["category"]
        print(f"[{cat}] {pid}: {pa_id} vs {pb_id} ...")
        try:
            for uid in (pa_id, pb_id):
                if uid not in prot_cache:
                    prot_cache[uid] = load_protein(
                        uid,
                        trim_signal=True,
                        compute_annotations=False,
                        cache_dir=args.cache_dir,
                    )
                    _write_simple_ca_pdb(prot_cache[uid], pdb_dir / f"{uid}.pdb")

            pa = prot_cache[pa_id]
            pb = prot_cache[pb_id]

            t0 = time.perf_counter()
            seq_res = compute_sequence_layer(pa["seq"], pb["seq"], pa["resnums"], pb["resnums"])
            st_res = compute_structure_layer(pa, pb)
            zp_res = compute_zerop_layer(pa, pb, aa_weight=1.4, crc_alpha=0.10)
            cpr_res = compute_conformal_layer(seq_res, st_res, None, metric="tm_max", alpha=0.10)
            dt_ms = (time.perf_counter() - t0) * 1000.0

            row = {
                "id": pid,
                "category": cat,
                "protein_a": pa_id,
                "protein_b": pb_id,
                "len_a": len(pa["seq"]),
                "len_b": len(pb["seq"]),
                "seq_id_minlen_pct": float(seq_res["global_identity_minlen_pct"]),
                "tm_max": float(st_res["tm_max"]),
                "rmsd_A": float(st_res["rmsd_A"]),
                "aligned_len": int(st_res["aligned_len"]),
                "zerop_swrev3d": float(zp_res["swrev3d"]),
                "zerop_lddt": float(zp_res["lddt"]),
                "zerop_tm_path": float(zp_res["tm_path"]),
                "zerop_fold_p": float(zp_res["sva"]["fold_p"]),
                "cpr_p_calibrated": float(cpr_res["p_calibrated"]),
                "cpr_p0": float(cpr_res["p0"]),
                "cpr_p1": float(cpr_res["p1"]),
                "cpr_p_value": float(cpr_res["p_value"]),
                "cpr_lambda_fnr": float(cpr_res["lambda_fnr"]),
                "cpr_lambda_fdr": float(cpr_res["lambda_fdr"]) if np.isfinite(cpr_res["lambda_fdr"]) else None,
                "cpr_is_empirical": bool(cpr_res["is_empirical"]),
                "runtime_ms": round(dt_ms, 2),
                "pdb_a": str((pdb_dir / f"{pa_id}.pdb").as_posix()),
                "pdb_b": str((pdb_dir / f"{pb_id}.pdb").as_posix()),
            }
            results.append(row)
        except Exception as exc:
            print(f"  ERROR on {pid}: {exc}", file=sys.stderr)
            errors.append({"id": pid, "error": str(exc)})

    payload = {
        "version": __version__,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "total_pairs": len(pairs),
        "succeeded": len(results),
        "failed": len(errors),
        "total_runtime_s": round(time.perf_counter() - t_start, 2),
        "results": results,
        "errors": errors,
    }
    json_path = out_dir / "python_results.json"
    json_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    csv_path = out_dir / "results.csv"
    if results:
        with csv_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(results[0].keys()))
            writer.writeheader()
            writer.writerows(results)

    print(f"Completed {len(results)}/{len(pairs)} pairs in {payload['total_runtime_s']}s -> {json_path}")
    return 0 if len(results) > 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
