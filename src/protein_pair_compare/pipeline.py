"""High-level single-pair and batch comparison pipelines and structured result exports."""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from protein_pair_compare.plm import DEFAULT_PLM_MODEL, compute_plm_layer
from protein_pair_compare.sequence import compute_sequence_layer
from protein_pair_compare.structure_align import compute_structure_layer
from protein_pair_compare.structures import load_protein, parse_residue_ranges


def _safe_float(val: Any, ndigits: int | None = None) -> float | None:
    if val is None or (isinstance(val, (float, np.floating)) and not np.isfinite(val)):
        return None
    f = float(val)
    return round(f, ndigits) if ndigits is not None else f


def _slugify(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", text.strip()).strip("_") or "protein"


@dataclass
class ComparisonResult:
    """Container for all computed comparison layers, tables, and export helpers."""

    prot_a: dict[str, Any]
    prot_b: dict[str, Any]
    seq_res: dict[str, Any]
    struct_res: dict[str, Any]
    plm_res: dict[str, Any] | None = None
    highlight_regions_a: set[int] = field(default_factory=set)
    regions_label: str = "Highlighted Regions"
    include_allergenicity: bool = False
    motif_window: int = 10

    def info_df(self) -> pd.DataFrame:
        """Return a summary table of loaded metadata and structural annotations for Proteins A and B."""
        rows = []
        for role, prot in (("Protein A", self.prot_a), ("Protein B", self.prot_b)):
            valid_rsa = prot["rsa"][np.isfinite(prot["rsa"])]
            exposed_pct = f"{100.0 * np.mean(valid_rsa >= 20.0):.0f}%" if len(valid_rsa) else "N/A"
            ss = prot["ss"]
            h_pct = 100.0 * (ss.count("H") + ss.count("G")) / max(len(ss), 1)
            e_pct = 100.0 * ss.count("E") / max(len(ss), 1)
            rows.append({
                "Role": role,
                "Label": prot["label"],
                "Source": prot["source"],
                "Organism": prot["organism"],
                "Chain": prot["chain_id"],
                "Length (AA)": len(prot["seq"]),
                "Trimmed Signal": f"{prot['trimmed_signal_len']} AA" if prot["trimmed_signal_len"] else "No",
                "Mean pLDDT / B": round(float(np.mean(prot["plddt"])), 1),
                "Sec. Struct. (H / E)": f"{h_pct:.0f}% / {e_pct:.0f}%",
                "Exposed (RSA≥20%)": exposed_pct,
            })
        return pd.DataFrame(rows)

    def summary_df(self) -> pd.DataFrame:
        """Return a tidy multi-layer summary DataFrame."""
        seq = self.seq_res
        st = self.struct_res
        rows: list[dict[str, str]] = [
            {
                "Layer": "1. Sequence (BLOSUM62)",
                "Metric": "Global sequence identity (vs. shorter chain)",
                "Value": f"{seq['global_identity_minlen_pct']:.1f}%",
                "Interpretation": "Full-length Needleman-Wunsch identity",
            },
            {
                "Layer": "1. Sequence (BLOSUM62)",
                "Metric": "Local sequence identity (Smith-Waterman)",
                "Value": f"{seq['local_identity_pct']:.1f}% (A {seq['local_span_a']}, B {seq['local_span_b']})",
                "Interpretation": f"Score {seq['local_score']:.1f}, similarity {seq['local_similarity_pct']:.1f}%",
            },
        ]

        if self.include_allergenicity and seq.get("fao_80") and seq.get("kmers"):
            f80 = seq["fao_80"]
            km = seq["kmers"]
            rows.append({
                "Layer": "1. Sequence (FAO/WHO)",
                "Metric": "Max 80-AA window identity / longest exact match",
                "Value": f"{f80['max_80aa_identity_pct']:.1f}% ({f80['direction']}) / {km['longest_exact_len']} AA",
                "Interpretation": (
                    "MEETS FAO/WHO (>=35%)" if f80["fao_who_80aa_positive"] else "BELOW FAO/WHO (<35%)"
                ) + f"; A→B {f80['a_to_b_pct']:.1f}%, B→A {f80['b_to_a_pct']:.1f}%; 6-AA hits: {km['exact_6aa_count']}",
            })

        rows.extend([
            {
                "Layer": "2. 3D Structure (TM-align)",
                "Metric": "TM-score (max / norm. A / norm. B)",
                "Value": f"{st['tm_max']:.3f} ({st['tm_norm_a']:.3f} / {st['tm_norm_b']:.3f})",
                "Interpretation": (
                    "Same global 3D fold (>= 0.5)" if st["tm_max"] >= 0.5 else "Different global 3D fold (< 0.5)"
                ),
            },
            {
                "Layer": "2. 3D Structure (TM-align)",
                "Metric": "RMSD / aligned length / 3D-aligned seq. identity",
                "Value": f"{st['rmsd_A']:.2f} Å / {st['aligned_len']} AA / {st['struct_seq_identity_pct']:.1f}%",
                "Interpretation": "Kabsch C-alpha RMSD over structurally aligned pairs",
            },
        ])

        if self.plm_res is not None:
            plm = self.plm_res
            rows.extend([
                {
                    "Layer": "3. pLM (ESM-2)",
                    "Metric": "Global cosine similarity (mean-pooled)",
                    "Value": f"{plm['global_cosine']:.3f}",
                    "Interpretation": (
                        f"Model: {plm['model_name']} "
                        "(note: anisotropic baseline ~0.75–0.90; EBA Z is more discriminative)"
                    ),
                },
                {
                    "Layer": "3. pLM (ESM-2 / EBA)",
                    "Metric": "Local pLM alignment (length / EBA Z / cosine)",
                    "Value": f"{plm['plm_aln_len']} AA / Z={plm['plm_mean_eba']:.2f} / cos={plm['plm_mean_cos']:.3f}",
                    "Interpretation": (
                        f"Span A {plm['plm_span_a']}, B {plm['plm_span_b']} "
                        f"(seq. identity {plm['plm_ident_pct']:.1f}%)"
                    ),
                },
                {
                    "Layer": "Cross-Layer",
                    "Metric": "Correlation: pLM EBA Z-score vs. 3D proximity",
                    "Value": f"r = {plm['corr_eba_struct']:.3f}" if not np.isnan(plm["corr_eba_struct"]) else "N/A",
                    "Interpretation": "Agreement between language model and 3D geometry",
                },
            ])

        if st.get("region_stats"):
            rs = st["region_stats"]
            rmsd_txt = f"{rs['region_rmsd_A']:.2f} Å" if not np.isnan(rs["region_rmsd_A"]) else "N/A"
            rows.append({
                "Layer": f"{self.regions_label} (A)",
                "Metric": "Region 3D RMSD / fraction within 3 Å",
                "Value": f"{rmsd_txt} / {rs['region_within_3A_pct']:.1f}%",
                "Interpretation": f"Aligned {rs['region_aligned_res']} of {rs['region_total_res']} highlighted residues",
            })

        return pd.DataFrame(rows)

    def motifs_df(self) -> pd.DataFrame:
        """Return the Top-N pLM candidate motif table (empty DataFrame if pLM was disabled)."""
        if self.plm_res is None:
            return pd.DataFrame()
        return self.plm_res["motifs_df"]

    def per_residue_df(self) -> pd.DataFrame:
        """Return a per-residue profile DataFrame along reference Protein A."""
        cols: dict[str, Any] = {
            "resnum_A": self.prot_a["resnums"],
            "aa_A": list(self.prot_a["seq"]),
            "ss_A": list(self.prot_a["ss"]),
            "rsa_A_pct": np.round(self.prot_a["rsa"], 1),
            "plddt_or_bfactor_A": np.round(self.prot_a["plddt"], 1),
            "blosum62_global": np.round(self.seq_res["global_blosum_1d"], 2),
            "blosum62_local": np.round(self.seq_res["local_blosum_1d"], 2),
            "seq_ident_11aa_pct": np.round(self.seq_res["local_win_ident_1d"], 1),
            "tm_dist_A": np.round(self.struct_res["aligned_dist_1d"], 2),
            "nearest_ca_dist_A": np.round(self.struct_res["nearest_dist_1d"], 2),
        }
        if self.highlight_regions_a:
            cols["in_highlighted_region_A"] = [int(rn) in self.highlight_regions_a for rn in self.prot_a["resnums"]]
        if self.plm_res is not None:
            la = len(self.prot_a["seq"])
            cols["plm_eba_aligned"] = np.round(self.plm_res["plm_eba_aligned_1d"][:la], 3)
            cols["plm_eba_max"] = np.round(np.max(self.plm_res["eba_matrix"][:la], axis=1), 3)
            cols["plm_cos_aligned"] = np.round(self.plm_res["plm_cos_aligned_1d"][:la], 3)
            cols["plm_cos_max"] = np.round(np.max(self.plm_res["cos_matrix"][:la], axis=1), 3)
        return pd.DataFrame(cols)

    def interpretation(self) -> str:
        """Return a concise high-level scientific interpretation of the pair."""
        seq_ident = self.seq_res["global_identity_minlen_pct"]
        tm_max = self.struct_res["tm_max"]
        plm_eba = self.plm_res["plm_mean_eba"] if self.plm_res is not None else None

        if self.include_allergenicity and self.seq_res.get("fao_80"):
            fao_pos = self.seq_res["fao_80"]["fao_who_80aa_positive"]
            if not fao_pos and tm_max >= 0.5:
                return (
                    "CRYPTIC 3D SIMILARITY: Sequence similarity is below the FAO/WHO threshold (<35% over 80 AA), "
                    "yet 3D superposition (TM-score >= 0.5) confirms a shared fold. "
                    "Inspect surface-exposed (RSA >= 20%) motifs and highlighted regions."
                )
            if fao_pos and tm_max >= 0.5:
                return (
                    "CONSERVED FAMILY ACROSS LAYERS: Both proteins meet FAO/WHO (>=35% over 80 AA) and share the same "
                    "3D fold (TM-score >= 0.5). Evaluate substitutions directly within surface-exposed regions."
                )

        if seq_ident < 30.0 and tm_max >= 0.5:
            return (
                "TWILIGHT-ZONE / REMOTE STRUCTURAL HOMOLOGY: Low global sequence identity (<30%), "
                "yet 3D superposition (TM-score >= 0.5) confirms a conserved fold."
            )
        if seq_ident >= 30.0 and tm_max >= 0.5:
            return (
                "CONSERVED HOMOLOGS: High sequence and 3D structural similarity (TM-score >= 0.5). "
                "Inspect local loop deviations and surface-exposed substitutions along the profile."
            )
        if tm_max < 0.5 and plm_eba is not None and plm_eba >= 2.0:
            return (
                "LOCAL pLM MOTIF WITHOUT GLOBAL 3D FOLD MATCH: Global 3D fold differs (or the protein is disordered), "
                "yet ESM-2 detects locally similar segments (mean EBA Z >= 2.0)."
            )
        return "Low global similarity across layers; inspect individual local regions and motifs."

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-serializable summary dictionary of all scalar metrics."""
        out: dict[str, Any] = {
            "protein_a": {
                "id": self.prot_a["id"],
                "label": self.prot_a["label"],
                "organism": self.prot_a["organism"],
                "source": self.prot_a["source"],
                "length": len(self.prot_a["seq"]),
                "trimmed_signal_len": self.prot_a["trimmed_signal_len"],
            },
            "protein_b": {
                "id": self.prot_b["id"],
                "label": self.prot_b["label"],
                "organism": self.prot_b["organism"],
                "source": self.prot_b["source"],
                "length": len(self.prot_b["seq"]),
                "trimmed_signal_len": self.prot_b["trimmed_signal_len"],
            },
            "sequence": {
                "global_identity_minlen_pct": _safe_float(self.seq_res["global_identity_minlen_pct"], 2),
                "global_identity_aln_pct": _safe_float(self.seq_res["global_identity_aln_pct"], 2),
                "global_similarity_pct": _safe_float(self.seq_res["global_similarity_pct"], 2),
                "local_score": _safe_float(self.seq_res["local_score"], 2),
                "local_identity_pct": _safe_float(self.seq_res["local_identity_pct"], 2),
                "local_span_a": list(self.seq_res["local_span_a"]) if self.seq_res["local_span_a"] else None,
                "local_span_b": list(self.seq_res["local_span_b"]) if self.seq_res["local_span_b"] else None,
            },
            "structure": {
                "tm_max": _safe_float(self.struct_res["tm_max"], 4),
                "tm_norm_a": _safe_float(self.struct_res["tm_norm_a"], 4),
                "tm_norm_b": _safe_float(self.struct_res["tm_norm_b"], 4),
                "rmsd_A": _safe_float(self.struct_res["rmsd_A"], 3),
                "aligned_len": self.struct_res["aligned_len"],
                "struct_seq_identity_pct": _safe_float(self.struct_res["struct_seq_identity_pct"], 2),
            },
            "interpretation": self.interpretation(),
        }
        if self.include_allergenicity and self.seq_res.get("fao_80") and self.seq_res.get("kmers"):
            f80 = self.seq_res["fao_80"]
            km = self.seq_res["kmers"]
            out["allergenicity"] = {
                "fao_who_80aa_max_pct": _safe_float(f80["max_80aa_identity_pct"], 2),
                "fao_who_80aa_a_to_b_pct": _safe_float(f80["a_to_b_pct"], 2),
                "fao_who_80aa_b_to_a_pct": _safe_float(f80["b_to_a_pct"], 2),
                "fao_who_80aa_positive": bool(f80["fao_who_80aa_positive"]),
                "direction": f80["direction"],
                "longest_exact_len": km["longest_exact_len"],
                "longest_exact_seq": km["longest_exact_seq"],
                "exact_6aa_count": km["exact_6aa_count"],
                "exact_8aa_count": km["exact_8aa_count"],
            }
        if self.struct_res.get("region_stats"):
            rs = self.struct_res["region_stats"]
            out["highlighted_regions"] = {
                "label": self.regions_label,
                "total_res": rs["region_total_res"],
                "aligned_res": rs["region_aligned_res"],
                "rmsd_A": _safe_float(rs["region_rmsd_A"], 3),
                "within_3A_pct": _safe_float(rs["region_within_3A_pct"], 2),
                "within_5A_pct": _safe_float(rs["region_within_5A_pct"], 2),
            }
        if self.plm_res is not None:
            out["plm"] = {
                "model_name": self.plm_res["model_name"],
                "global_cosine": _safe_float(self.plm_res["global_cosine"], 4),
                "local_aln_len": self.plm_res["plm_aln_len"],
                "local_mean_eba": _safe_float(self.plm_res["plm_mean_eba"], 3),
                "local_mean_cos": _safe_float(self.plm_res["plm_mean_cos"], 4),
                "local_norm_score": _safe_float(self.plm_res["plm_aln"]["norm_score"], 4),
                "corr_eba_struct": _safe_float(self.plm_res["corr_eba_struct"], 4),
                "top_motifs": [
                    {
                        "rank": m["rank"],
                        "res_a": [m["res_a"][0], m["res_a"][-1]],
                        "res_b": [m["res_b"][0], m["res_b"][-1]],
                        "seq_a": m["seq_a"],
                        "seq_b": m["seq_b"],
                        "mean_eba": _safe_float(m["mean_eba"], 3),
                        "mean_dist_A": _safe_float(m["mean_dist_A"], 2),
                        "mean_rsa_pct": _safe_float(m["mean_rsa_pct"], 1),
                    }
                    for m in self.plm_res["motifs_records"]
                ],
            }
        return out

    def save_outputs(
        self,
        out_dir: str | Path = ".",
        *,
        save_plots: bool = True,
        save_html: bool = True,
        save_json: bool = False,
    ) -> dict[str, Path]:
        """Export CSV tables, optional JSON summary, 300-DPI PNG plots, and interactive HTML reports."""
        from protein_pair_compare.viz.molstar_report import build_molstar_report_html
        from protein_pair_compare.viz.pdbekb import build_pdbekb_widget_html
        from protein_pair_compare.viz.plots import plot_1d_profile, plot_similarity_matrices

        odir = Path(out_dir)
        odir.mkdir(parents=True, exist_ok=True)
        written: dict[str, Path] = {}

        p_sum = odir / "metrics_summary.csv"
        self.summary_df().to_csv(p_sum, index=False, encoding="utf-8-sig")
        written["metrics_summary"] = p_sum

        p_prof = odir / "per_residue_profile.csv"
        self.per_residue_df().to_csv(p_prof, index=False, encoding="utf-8-sig")
        written["per_residue_profile"] = p_prof

        if self.plm_res is not None:
            p_mot = odir / "candidate_motifs.csv"
            self.motifs_df().to_csv(p_mot, index=False, encoding="utf-8-sig")
            written["candidate_motifs"] = p_mot

        if save_json:
            p_json = odir / "summary.json"
            p_json.write_text(json.dumps(self.to_dict(), indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
            written["summary_json"] = p_json

        if save_html:
            p_seq_html = odir / "sequence_viewer_pdbe_kb.html"
            p_seq_html.write_text(
                build_pdbekb_widget_html(self, standalone=True),
                encoding="utf-8",
            )
            written["sequence_viewer_html"] = p_seq_html

            p_report = odir / "report_pdbe_kb_molstar.html"
            p_report.write_text(
                build_molstar_report_html(self),
                encoding="utf-8",
            )
            written["molstar_report_html"] = p_report

        if save_plots:
            p_mat = odir / "comparison_matrices.png"
            fig_m = plot_similarity_matrices(self, save_path=p_mat, show=False)
            import matplotlib.pyplot as plt

            plt.close(fig_m)
            written["matrices_png"] = p_mat

            p_1d = odir / "comparison_1d_profile.png"
            fig_1d = plot_1d_profile(self, save_path=p_1d, show=False)
            plt.close(fig_1d)
            written["profile_1d_png"] = p_1d

        return written


def compare_proteins(
    protein_a_id: str,
    protein_b_id: str,
    *,
    label_a: str | None = None,
    label_b: str | None = None,
    trim_signal: bool = True,
    run_plm: bool = True,
    plm_model: str = DEFAULT_PLM_MODEL,
    motif_window: int = 10,
    highlight_regions_a: str | set[int] | list[int] | None = None,
    regions_label: str = "Highlighted Regions",
    include_allergenicity: bool = False,
    compute_annotations_a: bool = True,
    compute_annotations_b: bool = True,
    cache_dir: str | Path = "structures_cache",
) -> ComparisonResult:
    """Compare two proteins across sequence, 3D structure (TM-align + DSSP + RSA), and optional pLM (ESM-2)."""
    region_set = parse_residue_ranges(highlight_regions_a)
    prot_a = load_protein(
        protein_a_id,
        label=label_a,
        trim_signal=trim_signal,
        compute_annotations=compute_annotations_a,
        cache_dir=cache_dir,
    )
    prot_b = load_protein(
        protein_b_id,
        label=label_b,
        trim_signal=trim_signal,
        compute_annotations=compute_annotations_b,
        cache_dir=cache_dir,
    )
    return compare_loaded_proteins(
        prot_a,
        prot_b,
        run_plm=run_plm,
        plm_model=plm_model,
        motif_window=motif_window,
        highlight_regions_a=region_set,
        regions_label=regions_label,
        include_allergenicity=include_allergenicity,
    )


def compare_loaded_proteins(
    prot_a: dict[str, Any],
    prot_b: dict[str, Any],
    *,
    run_plm: bool = True,
    plm_model: str = DEFAULT_PLM_MODEL,
    motif_window: int = 10,
    highlight_regions_a: str | set[int] | list[int] | None = None,
    regions_label: str = "Highlighted Regions",
    include_allergenicity: bool = False,
) -> ComparisonResult:
    """Run comparison layers on already-loaded protein dictionaries."""
    region_set = parse_residue_ranges(highlight_regions_a)
    seq_res = compute_sequence_layer(
        prot_a["seq"],
        prot_b["seq"],
        prot_a["resnums"],
        prot_b["resnums"],
        include_allergenicity=include_allergenicity,
    )
    struct_res = compute_structure_layer(prot_a, prot_b, highlight_regions_a=region_set or None)
    plm_res = (
        compute_plm_layer(
            prot_a,
            prot_b,
            struct_res,
            model_name=plm_model,
            motif_window=motif_window,
            highlight_regions_a=region_set or None,
            regions_label=regions_label,
        )
        if run_plm
        else None
    )
    return ComparisonResult(
        prot_a=prot_a,
        prot_b=prot_b,
        seq_res=seq_res,
        struct_res=struct_res,
        plm_res=plm_res,
        highlight_regions_a=region_set,
        regions_label=regions_label,
        include_allergenicity=include_allergenicity,
        motif_window=motif_window,
    )


def batch_compare(
    protein_a_id: str,
    target_ids: list[str],
    *,
    label_a: str | None = None,
    trim_signal: bool = True,
    run_plm: bool = True,
    plm_model: str = DEFAULT_PLM_MODEL,
    motif_window: int = 10,
    highlight_regions_a: str | set[int] | list[int] | None = None,
    regions_label: str = "Highlighted Regions",
    include_allergenicity: bool = False,
    cache_dir: str | Path = "structures_cache",
    save_reports_dir: str | Path | None = None,
) -> tuple[pd.DataFrame, list[ComparisonResult]]:
    """Screen a reference Protein A against a list of target protein identifiers (1 vs. N)."""
    region_set = parse_residue_ranges(highlight_regions_a)
    compute_full_b = save_reports_dir is not None
    prot_a = load_protein(
        protein_a_id,
        label=label_a,
        trim_signal=trim_signal,
        compute_annotations=True,
        cache_dir=cache_dir,
    )

    rows: list[dict[str, Any]] = []
    results: list[ComparisonResult] = []

    for tid in target_ids:
        tid_clean = tid.strip()
        if not tid_clean:
            continue
        pb = load_protein(
            tid_clean,
            label=tid_clean,
            trim_signal=trim_signal,
            compute_annotations=compute_full_b,
            cache_dir=cache_dir,
        )
        res = compare_loaded_proteins(
            prot_a,
            pb,
            run_plm=run_plm,
            plm_model=plm_model,
            motif_window=motif_window,
            highlight_regions_a=region_set,
            regions_label=regions_label,
            include_allergenicity=include_allergenicity,
        )
        results.append(res)

        row: dict[str, Any] = {
            "Target ID": tid_clean,
            "Organism": pb["organism"],
            "Length (AA)": len(pb["seq"]),
            "Seq. Identity (%)": round(res.seq_res["global_identity_minlen_pct"], 1),
        }
        if include_allergenicity and res.seq_res.get("fao_80") and res.seq_res.get("kmers"):
            row["FAO/WHO 80-AA (%)"] = round(res.seq_res["fao_80"]["max_80aa_identity_pct"], 1)
            row["Longest Exact (AA)"] = res.seq_res["kmers"]["longest_exact_len"]
        row["TM-score (max)"] = round(res.struct_res["tm_max"], 3)
        row["RMSD (Å)"] = round(res.struct_res["rmsd_A"], 2)
        if res.plm_res is not None:
            row["pLM Global Cos"] = round(res.plm_res["global_cosine"], 3)
            row["pLM Mean EBA Z"] = round(res.plm_res["plm_mean_eba"], 2)
            row["pLM EBA (norm.)"] = round(res.plm_res["plm_aln"]["norm_score"], 3)
        if res.struct_res.get("region_stats"):
            r_rmsd = res.struct_res["region_stats"]["region_rmsd_A"]
            row[f"{regions_label} RMSD (Å)"] = round(r_rmsd, 2) if not np.isnan(r_rmsd) else np.nan
        rows.append(row)

        if save_reports_dir is not None:
            from protein_pair_compare.viz.molstar_report import build_molstar_report_html

            rdir = Path(save_reports_dir)
            rdir.mkdir(parents=True, exist_ok=True)
            fname = f"report_{_slugify(prot_a['id'])}_vs_{_slugify(tid_clean)}.html"
            (rdir / fname).write_text(build_molstar_report_html(res), encoding="utf-8")

    return pd.DataFrame(rows), results
