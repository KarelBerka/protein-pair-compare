"""Reproducible Python reference benchmark runner for protein-pair-compare.

Runs the Python core stack (sequence BLOSUM62, C++ tmtools TM-align, pure-NumPy 0p C-alpha,
and Conformal Protein Retrieval) across the independent pair list in ``benchmarks/pairs.json``
and saves cached structures + structured outputs for cross-implementation parity checks against
the TypeScript web app (``benchmarks/run_web_parity.ts``).

Optional GPU/external flags (disabled by default so weekly CPU CI stays fast and PyTorch-free):
  --with-zerop-aa00        Also run pure-geometry 0p (aa_weight=0.0)
  --with-plm               Run GPU/CPU ESM-2 (150M) and ESM-C (300M) pLM layers (zs_mode="off")
  --with-enzyme-creep      Run UniProt enzyme + CREEP reaction-cosine layer on enzyme pairs
  --with-foldseek <path>   Compare pairwise Foldseek 3Di/TM-score against TM-align & 0p

Usage:
    python benchmarks/run_validation.py --out benchmarks/out
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import platform
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np

from protein_pair_compare import __version__
from protein_pair_compare.conformal import compute_conformal_layer
from protein_pair_compare.enzyme import compute_enzyme_layer
from protein_pair_compare.plm import compute_plm_layer
from protein_pair_compare.sequence import compute_sequence_layer
from protein_pair_compare.structure_align import compute_structure_layer
from protein_pair_compare.structures import build_pdb_string, load_protein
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


def _run_foldseek_pair(foldseek_bin: str, pdb_a: Path, pdb_b: Path) -> dict[str, float | None]:
    """Run Foldseek easy-search on a single pair of full-atom PDBs (3Di requires N/CA/C/O)."""
    with tempfile.TemporaryDirectory(prefix="ppc_fs_") as tmpdir:
        tmp = Path(tmpdir)
        out_tsv = tmp / "res.tsv"
        fs_tmp = tmp / "work"
        cmd = [
            foldseek_bin,
            "easy-search",
            str(pdb_a),
            str(pdb_b),
            str(out_tsv),
            str(fs_tmp),
            "--exhaustive-search",
            "1",
            "-e",
            "1000",
            "--max-seqs",
            "10",
            "--format-output",
            "query,target,alntmscore,qtmscore,ttmscore,evalue,bits",
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        if proc.returncode != 0 or not out_tsv.exists():
            return {"foldseek_tm": None, "foldseek_alntm": None, "foldseek_evalue": None, "foldseek_bits": None}
        lines = [ln.strip() for ln in out_tsv.read_text(encoding="utf-8").splitlines() if ln.strip()]
        if not lines:
            return {"foldseek_tm": 0.0, "foldseek_alntm": 0.0, "foldseek_evalue": None, "foldseek_bits": 0.0}
        # Pick hit with highest bit score
        best = None
        for ln in lines:
            parts = ln.split("\t")
            if len(parts) < 7:
                continue
            alntm, qtm, ttm, ev, bits = (float(parts[2]), float(parts[3]), float(parts[4]), float(parts[5]), float(parts[6]))
            tm_max = max(qtm, ttm)
            cand = (bits, tm_max, alntm, ev)
            if best is None or cand[0] > best[0]:
                best = cand
        if best is None:
            return {"foldseek_tm": 0.0, "foldseek_alntm": 0.0, "foldseek_evalue": None, "foldseek_bits": 0.0}
        return {
            "foldseek_tm": round(best[1], 6),
            "foldseek_alntm": round(best[2], 6),
            "foldseek_evalue": best[3],
            "foldseek_bits": best[0],
        }


def _compute_auroc(scores: list[float], labels: list[int]) -> float | None:
    """Exact rank-based AUROC handling ties (no sklearn dependency)."""
    pos = [s for s, y in zip(scores, labels, strict=True) if y == 1]
    neg = [s for s, y in zip(scores, labels, strict=True) if y == 0]
    if not pos or not neg:
        return None
    wins = 0.0
    for sp in pos:
        for sn in neg:
            if sp > sn:
                wins += 1.0
            elif sp == sn:
                wins += 0.5
    return float(wins / (len(pos) * len(neg)))


def _detect_env_metadata(foldseek_bin: str | None) -> dict[str, Any]:
    meta: dict[str, Any] = {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "machine": platform.machine(),
    }
    try:
        import tmtools

        meta["tmtools"] = getattr(tmtools, "__version__", "installed")
    except Exception:
        meta["tmtools"] = None
    try:
        import torch

        meta["torch"] = torch.__version__
        meta["cuda_available"] = bool(torch.cuda.is_available())
        if torch.cuda.is_available():
            meta["gpu_name"] = torch.cuda.get_device_name(0)
    except Exception:
        meta["torch"] = None
        meta["cuda_available"] = False
    try:
        import transformers

        meta["transformers"] = transformers.__version__
    except Exception:
        meta["transformers"] = None
    if foldseek_bin:
        try:
            proc = subprocess.run([foldseek_bin, "version"], capture_output=True, text=True, timeout=15)
            meta["foldseek_version"] = proc.stdout.strip().splitlines()[0] if proc.stdout.strip() else "unknown"
        except Exception:
            meta["foldseek_version"] = "error"
    return meta


def main() -> int:
    parser = argparse.ArgumentParser(description="Run protein-pair-compare Python validation benchmark.")
    parser.add_argument("--pairs", default="benchmarks/pairs.json", help="Path to pairs JSON file.")
    parser.add_argument("--out", default="benchmarks/out", help="Output directory for results and cached CA PDBs.")
    parser.add_argument("--cache-dir", default="benchmarks/structures_cache", help="Download cache directory.")
    parser.add_argument("--with-zerop-aa00", action="store_true", help="Also run pure-geometry 0p (aa_weight=0.0).")
    parser.add_argument("--with-plm", action="store_true", help="Run ESM-2 150M and ESM-C 300M pLM layers.")
    parser.add_argument("--with-enzyme-creep", action="store_true", help="Run enzyme + CREEP on enzyme pairs.")
    parser.add_argument("--with-foldseek", default=None, help="Path to foldseek binary for structural comparison.")
    args = parser.parse_args()

    foldseek_bin: str | None = None
    if args.with_foldseek:
        cand = Path(args.with_foldseek).expanduser()
        if cand.exists():
            foldseek_bin = str(cand)
        else:
            found = shutil.which(args.with_foldseek)
            if found:
                foldseek_bin = found
            else:
                print(f"WARNING: Foldseek binary '{args.with_foldseek}' not found; skipping Foldseek.", file=sys.stderr)

    pairs_path = Path(args.pairs)
    out_dir = Path(args.out)
    pdb_dir = out_dir / "ca_pdbs"
    full_pdb_dir = out_dir / "full_pdbs"
    out_dir.mkdir(parents=True, exist_ok=True)
    pdb_dir.mkdir(parents=True, exist_ok=True)
    if foldseek_bin:
        full_pdb_dir.mkdir(parents=True, exist_ok=True)

    pairs: list[dict[str, str]] = json.loads(pairs_path.read_text(encoding="utf-8"))
    prot_cache: dict[str, dict[str, Any]] = {}
    results: list[dict[str, Any]] = []
    errors: list[dict[str, str]] = []
    warnings: list[str] = []

    need_full_atoms = bool(foldseek_bin)
    t_start = time.perf_counter()

    for entry in pairs:
        pid = entry["id"]
        pa_id = entry["protein_a"]
        pb_id = entry["protein_b"]
        cat = entry["category"]
        print(f"[{cat}] {pid}: {pa_id} vs {pb_id} ...", flush=True)
        try:
            for uid in (pa_id, pb_id):
                if uid not in prot_cache:
                    prot_cache[uid] = load_protein(
                        uid,
                        trim_signal=True,
                        compute_annotations=need_full_atoms,
                        cache_dir=args.cache_dir,
                    )
                    _write_simple_ca_pdb(prot_cache[uid], pdb_dir / f"{uid}.pdb")
                    if foldseek_bin:
                        full_pdb_str = build_pdb_string(prot_cache[uid], chain_id="A")
                        (full_pdb_dir / f"{uid}.pdb").write_text(full_pdb_str, encoding="utf-8")

            pa = prot_cache[pa_id]
            pb = prot_cache[pb_id]

            t0 = time.perf_counter()
            seq_res = compute_sequence_layer(pa["seq"], pb["seq"], pa["resnums"], pb["resnums"])
            st_res = compute_structure_layer(pa, pb)
            zp_res = compute_zerop_layer(pa, pb, aa_weight=1.4, crc_alpha=0.10)
            cpr_res = compute_conformal_layer(seq_res, st_res, None, metric="tm_max", alpha=0.10)
            dt_ms = (time.perf_counter() - t0) * 1000.0

            row: dict[str, Any] = {
                "id": pid,
                "category": cat,
                "protein_a": pa_id,
                "protein_b": pb_id,
                "len_a": len(pa["seq"]),
                "len_b": len(pb["seq"]),
                "mean_plddt_a": round(float(np.mean(pa["plddt"])), 2),
                "mean_plddt_b": round(float(np.mean(pb["plddt"])), 2),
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
                "cpr_lambda_fdr": float(cpr_res["lambda_fdr"]) if math.isfinite(cpr_res["lambda_fdr"]) else None,
                "cpr_is_empirical": bool(cpr_res["is_empirical"]),
                "runtime_ms": round(dt_ms, 2),
                "pdb_a": str((pdb_dir / f"{pa_id}.pdb").as_posix()),
                "pdb_b": str((pdb_dir / f"{pb_id}.pdb").as_posix()),
            }

            if args.with_zerop_aa00:
                zp0 = compute_zerop_layer(pa, pb, aa_weight=0.0, crc_alpha=0.10)
                row["zerop_aa00_swrev3d"] = float(zp0["swrev3d"])
                row["zerop_aa00_lddt"] = float(zp0["lddt"])
                row["zerop_aa00_fold_p"] = float(zp0["sva"]["fold_p"])

            if foldseek_bin:
                fs = _run_foldseek_pair(
                    foldseek_bin,
                    full_pdb_dir / f"{pa_id}.pdb",
                    full_pdb_dir / f"{pb_id}.pdb",
                )
                row.update(fs)

            if args.with_plm:
                for alias, prefix in (("esm2-150m", "esm2"), ("esmc-300m", "esmc")):
                    try:
                        plm_r = compute_plm_layer(
                            pa,
                            pb,
                            st_res,
                            model_name=alias,
                            seq_res=seq_res,
                            zs_mode="off",
                        )
                        row[f"{prefix}_global_cos"] = float(plm_r["global_cosine"])
                        row[f"{prefix}_mean_eba"] = float(plm_r["plm_mean_eba"])
                        row[f"{prefix}_aln_len"] = int(plm_r["plm_aln_len"])
                    except Exception as exc:
                        msg = f"{pid} {alias}: {exc}"
                        print(f"  WARN {msg}", file=sys.stderr, flush=True)
                        warnings.append(msg)
                        row[f"{prefix}_global_cos"] = None
                        row[f"{prefix}_mean_eba"] = None
                        row[f"{prefix}_aln_len"] = None

            if args.with_enzyme_creep and (
                cat == "enzymes_and_long" or bool(pa.get("ec_numbers") or pb.get("ec_numbers"))
            ):
                try:
                    enz = compute_enzyme_layer(pa, pb, st_res, run_creep=True, creep_split="easy_split")
                    row["ec_match_level"] = enz["ec"]["max_match_level"]
                    act = enz.get("active_site_stats")
                    row["active_site_rmsd_A"] = (
                        float(act["rmsd_A"]) if act and np.isfinite(act.get("rmsd_A", np.nan)) else None
                    )
                    row["active_site_conserved_pct"] = (
                        float(act["conserved_pct"]) if act and act.get("aligned_res", 0) > 0 else None
                    )
                    row["creep_cos"] = float(enz["creep"]["cosine_similarity"]) if enz.get("creep") else None
                except Exception as exc:
                    msg = f"{pid} enzyme/creep: {exc}"
                    print(f"  WARN {msg}", file=sys.stderr, flush=True)
                    warnings.append(msg)
                    row["ec_match_level"] = None
                    row["active_site_rmsd_A"] = None
                    row["active_site_conserved_pct"] = None
                    row["creep_cos"] = None

            results.append(row)
        except Exception as exc:
            print(f"  ERROR on {pid}: {exc}", file=sys.stderr, flush=True)
            errors.append({"id": pid, "error": str(exc)})

    # Compute AUROC separating positive homologs (high_homology + twilight_homologs) vs non_homologs
    auroc_metrics = [
        "seq_id_minlen_pct",
        "tm_max",
        "zerop_swrev3d",
        "zerop_aa00_swrev3d",
        "esm2_mean_eba",
        "esmc_mean_eba",
        "foldseek_tm",
    ]
    auroc: dict[str, float | None] = {}
    for col in auroc_metrics:
        xs: list[float] = []
        ys: list[int] = []
        for r in results:
            if r["category"] not in {"high_homology", "twilight_homologs", "non_homologs"}:
                continue
            val = r.get(col)
            if val is None or not isinstance(val, (int, float)) or not math.isfinite(val):
                continue
            xs.append(float(val))
            ys.append(0 if r["category"] == "non_homologs" else 1)
        if xs and len(set(ys)) == 2:
            auroc[col] = _compute_auroc(xs, ys)

    # Category summary (mean per key metric)
    cat_summary: dict[str, dict[str, Any]] = {}
    for cat_name in sorted({r["category"] for r in results}):
        subset = [r for r in results if r["category"] == cat_name]
        entry_sum: dict[str, Any] = {"n": len(subset)}
        for col in ("seq_id_minlen_pct", "tm_max", "zerop_swrev3d", "zerop_fold_p", "esm2_mean_eba", "esmc_mean_eba", "foldseek_tm"):
            vals = [float(r[col]) for r in subset if isinstance(r.get(col), (int, float)) and math.isfinite(r[col])]
            if vals:
                entry_sum[f"mean_{col}"] = round(float(np.mean(vals)), 4)
        cat_summary[cat_name] = entry_sum

    env_meta = _detect_env_metadata(foldseek_bin)
    payload = {
        "version": __version__,
        **env_meta,
        "flags": {
            "with_zerop_aa00": bool(args.with_zerop_aa00),
            "with_plm": bool(args.with_plm),
            "with_enzyme_creep": bool(args.with_enzyme_creep),
            "with_foldseek": bool(foldseek_bin),
        },
        "total_pairs": len(pairs),
        "succeeded": len(results),
        "failed": len(errors),
        "total_runtime_s": round(time.perf_counter() - t_start, 2),
        "auroc_homolog_vs_nonhomolog": auroc,
        "category_summary": cat_summary,
        "results": results,
        "errors": errors,
        "warnings": warnings,
    }
    json_path = out_dir / "python_results.json"
    json_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    csv_path = out_dir / "results.csv"
    if results:
        all_keys: list[str] = []
        for r in results:
            for k in r:
                if k not in all_keys:
                    all_keys.append(k)
        with csv_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=all_keys)
            writer.writeheader()
            writer.writerows(results)

    print(f"Completed {len(results)}/{len(pairs)} pairs in {payload['total_runtime_s']}s -> {json_path}")
    if auroc:
        print("AUROC (homologs vs non_homologs):", json.dumps(auroc))
    return 0 if len(results) > 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
