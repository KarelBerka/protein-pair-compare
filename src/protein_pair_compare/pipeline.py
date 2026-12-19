"""High-level single-pair and batch comparison pipelines and structured result exports."""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from protein_pair_compare.conformal import ConformalMetric, compute_conformal_layer
from protein_pair_compare.enzyme import compute_enzyme_layer
from protein_pair_compare.inverse_folding import compute_inverse_folding_layer
from protein_pair_compare.plm import DEFAULT_PLM_MODEL, ZeroShotMode, compute_plm_layer
from protein_pair_compare.references import get_references_for_result
from protein_pair_compare.sequence import compute_sequence_layer
from protein_pair_compare.structure_align import compute_structure_layer
from protein_pair_compare.structures import load_protein, parse_residue_ranges
from protein_pair_compare.zerop import ZEROP_AA_WEIGHT_PRIMARY, compute_zerop_layer

_PLM_FAMILY_LABELS = {
    "esm2": "ESM-2",
    "esmc": "ESM-C",
    "prostt5": "ProstT5",
}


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
    enzyme_res: dict[str, Any] | None = None
    zerop_res: dict[str, Any] | None = None
    if1_res: dict[str, Any] | None = None
    conformal_res: dict[str, Any] | None = None
    highlight_regions_a: set[int] = field(default_factory=set)
    regions_label: str = "Highlighted Regions"
    include_allergenicity: bool = False
    include_enzyme: bool = False
    include_conformal: bool = False
    zs_mode: ZeroShotMode = "wt-marginal"
    motif_window: int = 10

    def info_df(self) -> pd.DataFrame:
        """Return a summary table of loaded metadata and structural annotations for Proteins A and B."""
        show_ec = self.include_enzyme or bool(self.prot_a.get("ec_numbers") or self.prot_b.get("ec_numbers"))
        rows = []
        for role, prot in (("Protein A", self.prot_a), ("Protein B", self.prot_b)):
            valid_rsa = prot["rsa"][np.isfinite(prot["rsa"])]
            exposed_pct = f"{100.0 * np.mean(valid_rsa >= 20.0):.0f}%" if len(valid_rsa) else "N/A"
            ss = prot["ss"]
            h_pct = 100.0 * (ss.count("H") + ss.count("G")) / max(len(ss), 1)
            e_pct = 100.0 * ss.count("E") / max(len(ss), 1)
            row: dict[str, Any] = {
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
            }
            if show_ec:
                ecs = prot.get("ec_numbers") or []
                row["EC Number"] = ", ".join(ecs) if ecs else "—"
            rows.append(row)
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

        if self.zerop_res is not None:
            zp = self.zerop_res
            sva = zp["sva"]
            rmsd_z = f"{zp['rmsd_path_A']:.2f} Å" if np.isfinite(zp["rmsd_path_A"]) else "N/A"
            rows.extend([
                {
                    "Layer": "2b. 0p Cα Geometry (Doudna lab)",
                    "Metric": "0p swrev3d score / LDDT / TM_path / aligned length",
                    "Value": f"{zp['swrev3d']:.1f} / {zp['lddt']:.3f} / {zp['tm_path']:.3f} / {zp['aln_len']} AA",
                    "Interpretation": (
                        f"Zero-parameter 55D ca_reflect (aa_weight={zp['aa_weight']:g}, "
                        f"fwd-rev={zp['fwd_minus_rev']:.1f}, RMSD {rmsd_z})"
                    ),
                },
                {
                    "Layer": "2b. 0p SCOPe40 SVA / CRC",
                    "Metric": "Calibrated Fold / Superfamily / Family probability",
                    "Value": (
                        f"Fold {sva['fold_p']:.3f} [{sva['fold_p_low']:.2f}–{sva['fold_p_high']:.2f}] / "
                        f"Sfam {sva['sfam_p']:.3f} / Fam {sva['fam_p']:.3f}"
                    ),
                    "Interpretation": (
                        f"SCOPe40 {sva['table']} SVA; CRC superfamily "
                        + (
                            f"PASS (≥ {zp['crc_sfam']['threshold']:.1f}, α={zp['crc_sfam']['alpha_certified']:g})"
                            if zp["passes_crc_sfam"] and zp.get("crc_sfam")
                            else (
                                f"below cutoff ({zp['crc_sfam']['threshold']:.1f}, α={zp['crc_sfam']['alpha_certified']:g})"
                                if zp.get("crc_sfam")
                                else "N/A"
                            )
                        )
                    ),
                },
            ])

        if self.if1_res is not None:
            if1 = self.if1_res
            dll_ba = f"{if1['delta_ll_b_on_a']:+.3f}" if np.isfinite(if1["delta_ll_b_on_a"]) else "N/A"
            dll_ab = f"{if1['delta_ll_a_on_b']:+.3f}" if np.isfinite(if1["delta_ll_a_on_b"]) else "N/A"
            mean_if1 = f"{if1['mean_if1_dllr']:.2f}" if np.isfinite(if1["mean_if1_dllr"]) else "N/A"
            rows.extend([
                {
                    "Layer": "2c. 3D Inverse Folding (ESM-IF1)",
                    "Metric": "Cross-threading ΔLL (B→A / A→B) & 3D encoder cosine",
                    "Value": f"{dll_ba} / {dll_ab} / cos={if1['encoder_global_cosine']:.3f}",
                    "Interpretation": (
                        f"Native A LL={if1['ll_native_a']:.2f} (PPL={if1['perplexity_native_a']:.1f}); "
                        "ΔLL near 0 indicates B sequence fits A 3D backbone"
                    ),
                },
                {
                    "Layer": "2c. 3D Inverse Folding (ESM-IF1)",
                    "Metric": "Per-residue 3D ΔLLR (mean / destabilizing ≤ -2)",
                    "Value": (
                        f"{mean_if1} / {if1['n_destabilizing_2']} of {if1['n_substituted']} "
                        f"({if1['frac_destabilizing_2_pct']:.1f}%)"
                    ),
                    "Interpretation": (
                        f"Strongly destabilizing (≤ -4): {if1['n_destabilizing_4']} sites on A's N-CA-C backbone"
                    ),
                },
            ])

        if self.plm_res is not None:
            plm = self.plm_res
            fam_lbl = _PLM_FAMILY_LABELS.get(plm.get("model_family", "esm2"), "pLM")
            rows.extend([
                {
                    "Layer": f"3. pLM ({fam_lbl})",
                    "Metric": "Global cosine similarity (mean-pooled)",
                    "Value": f"{plm['global_cosine']:.3f}",
                    "Interpretation": (
                        f"Model: {plm['model_name']} "
                        "(note: anisotropic baseline ~0.75–0.90; EBA Z is more discriminative)"
                    ),
                },
                {
                    "Layer": f"3. pLM ({fam_lbl} / EBA)",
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
            zs = plm.get("zero_shot")
            if zs is not None:
                mean_txt = f"{zs['mean_dllr_substituted']:.2f}" if np.isfinite(zs["mean_dllr_substituted"]) else "N/A"
                zs_interp = (
                    f"Strongly disruptive (ΔLLR ≤ -4): {zs['n_disruptive_4']} sites; "
                    f"negative ΔLLR flags evolutionarily disfavored substitutions in A's context"
                )
                if np.isfinite(zs.get("region_mean_dllr", np.nan)):
                    zs_interp += f"; {self.regions_label} mean ΔLLR = {zs['region_mean_dllr']:.2f}"
                rows.append({
                    "Layer": f"3. pLM Zero-Shot ({zs['mode']})",
                    "Metric": "Substitution impact (mean ΔLLR / disruptive ≤ -2)",
                    "Value": f"{mean_txt} / {zs['n_disruptive_2']} of {zs['n_substituted']} ({zs['frac_disruptive_2_pct']:.1f}%)",
                    "Interpretation": zs_interp,
                })

        if self.enzyme_res is not None:
            enz = self.enzyme_res
            ec = enz["ec"]
            ec_a_txt = ", ".join(ec["ec_a"]) if ec["ec_a"] else "none"
            ec_b_txt = ", ".join(ec["ec_b"]) if ec["ec_b"] else "none"
            rows.append({
                "Layer": "4. Enzyme (UniProt EC/Rhea)",
                "Metric": "EC hierarchy match / shared Rhea reactions",
                "Value": f"A:{ec_a_txt} vs B:{ec_b_txt} / {len(enz['shared_rhea'])} shared Rhea",
                "Interpretation": ec["match_label"],
            })
            act = enz.get("active_site_stats")
            if act is not None:
                act_rmsd = f"{act['rmsd_A']:.2f} Å" if np.isfinite(act["rmsd_A"]) else "N/A"
                rows.append({
                    "Layer": "4. Enzyme (Active Sites)",
                    "Metric": "UniProt active-site 3D RMSD / AA conservation",
                    "Value": f"{act_rmsd} / {act['conserved_aa']}/{act['aligned_res']} ({act['conserved_pct']:.0f}%)",
                    "Interpretation": f"Aligned {act['aligned_res']} of {act['total_res']} UniProt active-site residues in A",
                })
            creep = enz.get("creep")
            if creep is not None:
                rows.append({
                    "Layer": "4. Enzyme (CREEP)",
                    "Metric": "CREEP contrastive enzyme-reaction cosine",
                    "Value": f"{creep['cosine_similarity']:.3f}",
                    "Interpretation": f"256-dim reaction-aligned embedding ({creep['split']}, Arnold lab CARE)",
                })

        if self.conformal_res is not None:
            cpr = self.conformal_res
            rows.append({
                "Layer": "5. Conformal Retrieval (CPR)",
                "Metric": f"Venn-Abers P(homolog) [{cpr['metric']}] / split p-value",
                "Value": (
                    f"{cpr['p_calibrated']:.3f} [{cpr['p0']:.2f}–{cpr['p1']:.2f}] / "
                    f"p = {cpr['p_value']:.4f}"
                ),
                "Interpretation": (
                    f"{cpr['decision']} (λ_FDR={cpr['lambda_fdr']:.3f}, λ_FNR={cpr['lambda_fnr']:.3f}; "
                    f"{cpr['calibration_source']})"
                ),
            })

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

    def disruptive_substitutions_df(self) -> pd.DataFrame:
        """Return the Top-10 most disruptive zero-shot substitutions (empty DataFrame if unavailable)."""
        if self.plm_res is None or self.plm_res.get("zero_shot") is None:
            return pd.DataFrame()
        return self.plm_res["zero_shot"]["disruptive_df"]

    def destabilizing_substitutions_df(self) -> pd.DataFrame:
        """Return the Top-10 most 3D-destabilizing ESM-IF1 substitutions (empty DataFrame if disabled)."""
        if self.if1_res is None:
            return pd.DataFrame()
        return self.if1_res["destabilizing_df"]

    def references(self) -> list[dict[str, str]]:
        """Return bibliographic references for the exact methods, models, and databases used in this comparison."""
        return get_references_for_result(self)

    def references_df(self) -> pd.DataFrame:
        """Return method references used in this comparison as a tidy DataFrame."""
        return pd.DataFrame(
            [
                {
                    "Category": r["category"],
                    "Method": r["method"],
                    "Citation": f"{r['authors']} ({r['year']}). {r['title']}. {r['venue']}.",
                    "DOI / URL": r["doi"] or r["url"],
                }
                for r in self.references()
            ]
        )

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
        if self.enzyme_res is not None and self.enzyme_res.get("active_site_stats"):
            act_set = set(self.enzyme_res["active_site_stats"]["resnums_a"])
            cols["is_active_site_A"] = [int(rn) in act_set for rn in self.prot_a["resnums"]]
        if self.zerop_res is not None:
            la = len(self.prot_a["seq"])
            cols["zerop_cos_aligned"] = np.round(self.zerop_res["cos_aligned_1d"][:la], 3)
            cols["zerop_cos_max"] = np.round(self.zerop_res["cos_max_1d"][:la], 3)
        if self.if1_res is not None:
            la = len(self.prot_a["seq"])
            cols["esm_if1_dllr"] = np.round(self.if1_res["if1_dllr_1d"][:la], 3)
            cols["esm_if1_entropy_bits"] = np.round(self.if1_res["if1_entropy_1d"][:la], 3)
        if self.plm_res is not None:
            la = len(self.prot_a["seq"])
            cols["plm_eba_aligned"] = np.round(self.plm_res["plm_eba_aligned_1d"][:la], 3)
            cols["plm_eba_max"] = np.round(np.max(self.plm_res["eba_matrix"][:la], axis=1), 3)
            cols["plm_cos_aligned"] = np.round(self.plm_res["plm_cos_aligned_1d"][:la], 3)
            cols["plm_cos_max"] = np.round(np.max(self.plm_res["cos_matrix"][:la], axis=1), 3)
            zs = self.plm_res.get("zero_shot")
            if zs is not None:
                cols["zs_dllr"] = np.round(zs["dllr_1d"][:la], 3)
                cols["zs_entropy_bits"] = np.round(zs["entropy_1d"][:la], 3)
        return pd.DataFrame(cols)

    def per_residue_b_df(self) -> pd.DataFrame:
        """Return a per-residue profile DataFrame along target Protein B (comparison vs. Protein A)."""
        lb = len(self.prot_b["seq"])
        cols: dict[str, Any] = {
            "resnum_B": self.prot_b["resnums"],
            "aa_B": list(self.prot_b["seq"]),
            "ss_B": list(self.prot_b["ss"]),
            "rsa_B_pct": np.round(self.prot_b["rsa"], 1),
            "plddt_or_bfactor_B": np.round(self.prot_b["plddt"], 1),
            "blosum62_global": np.round(self.seq_res["global_blosum_1d_b"][:lb], 2),
            "blosum62_local": np.round(self.seq_res["local_blosum_1d_b"][:lb], 2),
            "seq_ident_11aa_pct": np.round(self.seq_res["local_win_ident_1d_b"][:lb], 1),
            "tm_dist_A": np.round(self.struct_res["aligned_dist_1d_b"][:lb], 2),
            "nearest_ca_dist_A": np.round(self.struct_res["nearest_dist_1d_b"][:lb], 2),
        }
        if self.highlight_regions_a:
            mapped_b = {
                int(self.prot_b["resnums"][j])
                for i, j in self.struct_res["aligned_pairs"]
                if int(self.prot_a["resnums"][i]) in self.highlight_regions_a
            }
            cols["aligned_to_highlighted_region_A"] = [int(rn) in mapped_b for rn in self.prot_b["resnums"]]
        if self.enzyme_res is not None and self.prot_b.get("active_sites"):
            act_set_b: set[int] = set()
            for site in self.prot_b["active_sites"]:
                for rn in range(int(site["start"]), int(site.get("end", site["start"])) + 1):
                    act_set_b.add(rn)
            cols["is_active_site_B"] = [int(rn) in act_set_b for rn in self.prot_b["resnums"]]
        if self.zerop_res is not None:
            cols["zerop_cos_aligned"] = np.round(self.zerop_res["cos_aligned_1d_b"][:lb], 3)
            cols["zerop_cos_max"] = np.round(self.zerop_res["cos_max_1d_b"][:lb], 3)
        if self.plm_res is not None:
            lb_p = min(lb, self.plm_res["eba_matrix"].shape[1])
            eba_aln = np.full(lb, np.nan, dtype=float)
            eba_max = np.full(lb, np.nan, dtype=float)
            cos_aln = np.full(lb, np.nan, dtype=float)
            cos_max = np.full(lb, np.nan, dtype=float)
            eba_aln[:lb_p] = self.plm_res["plm_eba_aligned_1d_b"][:lb_p]
            eba_max[:lb_p] = np.max(self.plm_res["eba_matrix"][:, :lb_p], axis=0)
            cos_aln[:lb_p] = self.plm_res["plm_cos_aligned_1d_b"][:lb_p]
            cos_max[:lb_p] = np.max(self.plm_res["cos_matrix"][:, :lb_p], axis=0)
            cols["plm_eba_aligned"] = np.round(eba_aln, 3)
            cols["plm_eba_max"] = np.round(eba_max, 3)
            cols["plm_cos_aligned"] = np.round(cos_aln, 3)
            cols["plm_cos_max"] = np.round(cos_max, 3)
        return pd.DataFrame(cols)

    def interpretation(self) -> str:
        """Return a concise high-level scientific interpretation of the pair."""
        seq_ident = self.seq_res["global_identity_minlen_pct"]
        tm_max = self.struct_res["tm_max"]
        plm_eba = self.plm_res["plm_mean_eba"] if self.plm_res is not None else None

        if self.include_allergenicity and self.seq_res.get("fao_80"):
            fao_pos = self.seq_res["fao_80"]["fao_who_80aa_positive"]
            if not fao_pos and tm_max >= 0.5:
                base = (
                    "CRYPTIC 3D SIMILARITY: Sequence similarity is below the FAO/WHO threshold (<35% over 80 AA), "
                    "yet 3D superposition (TM-score >= 0.5) confirms a shared fold. "
                    "Inspect surface-exposed (RSA >= 20%) motifs and highlighted regions."
                )
            elif fao_pos and tm_max >= 0.5:
                base = (
                    "CONSERVED FAMILY ACROSS LAYERS: Both proteins meet FAO/WHO (>=35% over 80 AA) and share the same "
                    "3D fold (TM-score >= 0.5). Evaluate substitutions directly within surface-exposed regions."
                )
            else:
                base = None
        else:
            base = None

        if base is None:
            if seq_ident < 30.0 and tm_max >= 0.5:
                base = (
                    "TWILIGHT-ZONE / REMOTE STRUCTURAL HOMOLOGY: Low global sequence identity (<30%), "
                    "yet 3D superposition (TM-score >= 0.5) confirms a conserved fold."
                )
            elif seq_ident >= 30.0 and tm_max >= 0.5:
                base = (
                    "CONSERVED HOMOLOGS: High sequence and 3D structural similarity (TM-score >= 0.5). "
                    "Inspect local loop deviations and surface-exposed substitutions along the profile."
                )
            elif tm_max < 0.5 and plm_eba is not None and plm_eba >= 2.0:
                fam_lbl = _PLM_FAMILY_LABELS.get(self.plm_res.get("model_family", "esm2"), "pLM")
                base = (
                    f"LOCAL pLM MOTIF WITHOUT GLOBAL 3D FOLD MATCH: Global 3D fold differs (or the protein is disordered), "
                    f"yet {fam_lbl} detects locally similar segments (mean EBA Z >= 2.0)."
                )
            else:
                base = "Low global similarity across layers; inspect individual local regions and motifs."

        notes: list[str] = []
        if self.enzyme_res is not None:
            ec = self.enzyme_res["ec"]
            lvl = ec.get("max_match_level")
            if lvl is not None:
                notes.append(f"Enzyme EC: {ec['match_label']}.")
            act = self.enzyme_res.get("active_site_stats")
            if act and act["aligned_res"] > 0 and np.isfinite(act["rmsd_A"]):
                notes.append(
                    f"Active-site geometry: {act['conserved_aa']}/{act['aligned_res']} conserved residues (RMSD {act['rmsd_A']:.2f} Å)."
                )
            creep = self.enzyme_res.get("creep")
            if creep is not None:
                notes.append(f"CREEP reaction-enzyme cosine: {creep['cosine_similarity']:.3f}.")
        if self.zerop_res is not None:
            sva = self.zerop_res["sva"]
            notes.append(
                f"0p Cα geometry: swrev3d={self.zerop_res['swrev3d']:.1f}, "
                f"SCOPe40 P(Fold)={sva['fold_p']:.2f}, P(Sfam)={sva['sfam_p']:.2f}."
            )
        if self.if1_res is not None and np.isfinite(self.if1_res["delta_ll_b_on_a"]):
            notes.append(
                f"ESM-IF1 3D threading ΔLL(B→A)={self.if1_res['delta_ll_b_on_a']:+.2f} "
                f"(encoder cos={self.if1_res['encoder_global_cosine']:.3f})."
            )
        if self.conformal_res is not None:
            cpr = self.conformal_res
            notes.append(
                f"Conformal CPR ({cpr['metric']}): P={cpr['p_calibrated']:.2f} "
                f"[{cpr['p0']:.2f}–{cpr['p1']:.2f}], p={cpr['p_value']:.4f}."
            )

        return " ".join([base, *notes])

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
            plm_out: dict[str, Any] = {
                "model_name": self.plm_res["model_name"],
                "model_family": self.plm_res.get("model_family", "esm2"),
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
            zs = self.plm_res.get("zero_shot")
            if zs is not None:
                top_disr = []
                if not zs["disruptive_df"].empty:
                    for rec in zs["disruptive_df"].to_dict(orient="records"):
                        clean_rec = {
                            k: (None if isinstance(v, (float, np.floating)) and not np.isfinite(v) else v)
                            for k, v in rec.items()
                        }
                        top_disr.append(clean_rec)
                plm_out["zero_shot"] = {
                    "mode": zs["mode"],
                    "n_substituted": zs["n_substituted"],
                    "mean_dllr_substituted": _safe_float(zs["mean_dllr_substituted"], 3),
                    "n_disruptive_2": zs["n_disruptive_2"],
                    "n_disruptive_4": zs["n_disruptive_4"],
                    "frac_disruptive_2_pct": _safe_float(zs["frac_disruptive_2_pct"], 2),
                    "region_mean_dllr": _safe_float(zs.get("region_mean_dllr"), 3),
                    "top_disruptive": top_disr,
                }
            out["plm"] = plm_out
        if self.enzyme_res is not None:
            enz = self.enzyme_res
            act = enz.get("active_site_stats")
            out["enzyme"] = {
                "ec": enz["ec"],
                "rhea_a": enz["rhea_a"],
                "rhea_b": enz["rhea_b"],
                "shared_rhea": enz["shared_rhea"],
                "active_site_stats": (
                    {
                        "total_res": act["total_res"],
                        "aligned_res": act["aligned_res"],
                        "conserved_aa": act["conserved_aa"],
                        "conserved_pct": _safe_float(act["conserved_pct"], 2),
                        "rmsd_A": _safe_float(act["rmsd_A"], 3),
                        "resnums_a": act["resnums_a"],
                    }
                    if act is not None
                    else None
                ),
                "creep": (
                    {
                        "repo": enz["creep"]["repo"],
                        "split": enz["creep"]["split"],
                        "embedding_dim": enz["creep"]["embedding_dim"],
                        "cosine_similarity": _safe_float(enz["creep"]["cosine_similarity"], 4),
                    }
                    if enz.get("creep") is not None
                    else None
                ),
            }
        if self.zerop_res is not None:
            zp = self.zerop_res
            out["zerop"] = {
                "aa_weight": zp["aa_weight"],
                "fwd_score": _safe_float(zp["fwd_score"], 2),
                "rev_score": _safe_float(zp["rev_score"], 2),
                "fwd_minus_rev": _safe_float(zp["fwd_minus_rev"], 2),
                "lddt": _safe_float(zp["lddt"], 4),
                "tm_path": _safe_float(zp["tm_path"], 4),
                "rmsd_path_A": _safe_float(zp["rmsd_path_A"], 3),
                "swrev3d": _safe_float(zp["swrev3d"], 2),
                "aln_len": zp["aln_len"],
                "aln_ident_pct": _safe_float(zp["aln_ident_pct"], 2),
                "mean_cos_aln": _safe_float(zp["mean_cos_aln"], 4),
                "sva": {k: (_safe_float(v, 5) if isinstance(v, (int, float)) else v) for k, v in zp["sva"].items()},
                "passes_crc_sfam": zp["passes_crc_sfam"],
                "passes_crc_fold": zp["passes_crc_fold"],
                "crc_sfam": zp["crc_sfam"],
                "crc_fold": zp["crc_fold"],
            }
        if self.if1_res is not None:
            if1 = self.if1_res
            top_destab = []
            if not if1["destabilizing_df"].empty:
                for rec in if1["destabilizing_df"].to_dict(orient="records"):
                    top_destab.append({
                        k: (None if isinstance(v, (float, np.floating)) and not np.isfinite(v) else v)
                        for k, v in rec.items()
                    })
            out["inverse_folding"] = {
                "model_name": if1["model_name"],
                "backbone_complete_a": if1["backbone_complete_a"],
                "backbone_complete_b": if1["backbone_complete_b"],
                "ll_native_a": _safe_float(if1["ll_native_a"], 4),
                "perplexity_native_a": _safe_float(if1["perplexity_native_a"], 2),
                "ll_threaded_b_on_a": _safe_float(if1["ll_threaded_b_on_a"], 4),
                "delta_ll_b_on_a": _safe_float(if1["delta_ll_b_on_a"], 4),
                "ll_native_b": _safe_float(if1["ll_native_b"], 4),
                "ll_threaded_a_on_b": _safe_float(if1["ll_threaded_a_on_b"], 4),
                "delta_ll_a_on_b": _safe_float(if1["delta_ll_a_on_b"], 4),
                "encoder_global_cosine": _safe_float(if1["encoder_global_cosine"], 4),
                "encoder_aligned_cosine": _safe_float(if1["encoder_aligned_cosine"], 4),
                "n_substituted": if1["n_substituted"],
                "mean_if1_dllr": _safe_float(if1["mean_if1_dllr"], 3),
                "n_destabilizing_2": if1["n_destabilizing_2"],
                "n_destabilizing_4": if1["n_destabilizing_4"],
                "frac_destabilizing_2_pct": _safe_float(if1["frac_destabilizing_2_pct"], 2),
                "top_destabilizing": top_destab,
            }
        if self.conformal_res is not None:
            cpr = self.conformal_res
            out["conformal"] = {
                "metric": cpr["metric"],
                "score": _safe_float(cpr["score"], 4),
                "calibration_source": cpr["calibration_source"],
                "n_cal": cpr["n_cal"],
                "p0": _safe_float(cpr["p0"], 4),
                "p1": _safe_float(cpr["p1"], 4),
                "p_calibrated": _safe_float(cpr["p_calibrated"], 4),
                "interval_width": _safe_float(cpr["interval_width"], 4),
                "p_value": _safe_float(cpr["p_value"], 5),
                "alpha": cpr["alpha"],
                "delta": cpr["delta"],
                "lambda_fnr": _safe_float(cpr["lambda_fnr"], 4),
                "lambda_fdr": _safe_float(cpr["lambda_fdr"], 4),
                "passes_fnr": cpr["passes_fnr"],
                "passes_fdr": cpr["passes_fdr"],
                "decision": cpr["decision"],
            }
        out["references"] = self.references()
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

        p_prof_b = odir / "per_residue_profile_B.csv"
        self.per_residue_b_df().to_csv(p_prof_b, index=False, encoding="utf-8-sig")
        written["per_residue_profile_b"] = p_prof_b

        if self.plm_res is not None:
            p_mot = odir / "candidate_motifs.csv"
            self.motifs_df().to_csv(p_mot, index=False, encoding="utf-8-sig")
            written["candidate_motifs"] = p_mot

            if self.plm_res.get("zero_shot") is not None:
                p_disr = odir / "disruptive_substitutions.csv"
                self.disruptive_substitutions_df().to_csv(p_disr, index=False, encoding="utf-8-sig")
                written["disruptive_substitutions"] = p_disr

        if self.if1_res is not None:
            p_if1 = odir / "esm_if1_substitutions.csv"
            self.destabilizing_substitutions_df().to_csv(p_if1, index=False, encoding="utf-8-sig")
            written["esm_if1_substitutions"] = p_if1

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
            fig_1d = plot_1d_profile(self, reference="A", save_path=p_1d, show=False)
            plt.close(fig_1d)
            written["profile_1d_png"] = p_1d

            p_1d_b = odir / "comparison_1d_profile_B.png"
            fig_1d_b = plot_1d_profile(self, reference="B", save_path=p_1d_b, show=False)
            plt.close(fig_1d_b)
            written["profile_1d_b_png"] = p_1d_b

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
    zs_mode: ZeroShotMode = "wt-marginal",
    motif_window: int = 10,
    highlight_regions_a: str | set[int] | list[int] | None = None,
    regions_label: str = "Highlighted Regions",
    include_allergenicity: bool = False,
    include_enzyme: bool = False,
    run_creep: bool = False,
    creep_split: str = "easy_split",
    run_zerop: bool = False,
    zerop_aa_weight: float = ZEROP_AA_WEIGHT_PRIMARY,
    run_esm_if1: bool = False,
    include_conformal: bool = False,
    conformal_metric: ConformalMetric = "tm_max",
    conformal_alpha: float = 0.10,
    conformal_delta: float = 0.10,
    conformal_calibration_path: str | Path | None = None,
    trust_remote_code: bool | None = None,
    plm_revision: str | None = None,
    compute_annotations_a: bool = True,
    compute_annotations_b: bool = True,
    cache_dir: str | Path = "structures_cache",
) -> ComparisonResult:
    """Compare two proteins across sequence, 3D structure (TM-align + 0p + DSSP + RSA), pLM, ESM-IF1, enzyme, and CPR."""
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
        compute_annotations=compute_annotations_b or run_esm_if1,
        cache_dir=cache_dir,
    )
    return compare_loaded_proteins(
        prot_a,
        prot_b,
        run_plm=run_plm,
        plm_model=plm_model,
        zs_mode=zs_mode,
        motif_window=motif_window,
        highlight_regions_a=region_set,
        regions_label=regions_label,
        include_allergenicity=include_allergenicity,
        include_enzyme=include_enzyme,
        run_creep=run_creep,
        creep_split=creep_split,
        run_zerop=run_zerop,
        zerop_aa_weight=zerop_aa_weight,
        run_esm_if1=run_esm_if1,
        include_conformal=include_conformal,
        conformal_metric=conformal_metric,
        conformal_alpha=conformal_alpha,
        conformal_delta=conformal_delta,
        conformal_calibration_path=conformal_calibration_path,
        trust_remote_code=trust_remote_code,
        plm_revision=plm_revision,
    )


def compare_loaded_proteins(
    prot_a: dict[str, Any],
    prot_b: dict[str, Any],
    *,
    run_plm: bool = True,
    plm_model: str = DEFAULT_PLM_MODEL,
    zs_mode: ZeroShotMode = "wt-marginal",
    motif_window: int = 10,
    highlight_regions_a: str | set[int] | list[int] | None = None,
    regions_label: str = "Highlighted Regions",
    include_allergenicity: bool = False,
    include_enzyme: bool = False,
    run_creep: bool = False,
    creep_split: str = "easy_split",
    run_zerop: bool = False,
    zerop_aa_weight: float = ZEROP_AA_WEIGHT_PRIMARY,
    run_esm_if1: bool = False,
    include_conformal: bool = False,
    conformal_metric: ConformalMetric = "tm_max",
    conformal_alpha: float = 0.10,
    conformal_delta: float = 0.10,
    conformal_calibration_path: str | Path | None = None,
    trust_remote_code: bool | None = None,
    plm_revision: str | None = None,
) -> ComparisonResult:
    """Run comparison layers on already-loaded protein dictionaries."""
    region_set = parse_residue_ranges(highlight_regions_a)
    effective_enzyme = include_enzyme or run_creep
    seq_res = compute_sequence_layer(
        prot_a["seq"],
        prot_b["seq"],
        prot_a["resnums"],
        prot_b["resnums"],
        include_allergenicity=include_allergenicity,
    )
    struct_res = compute_structure_layer(prot_a, prot_b, highlight_regions_a=region_set or None)
    zerop_res = (
        compute_zerop_layer(
            prot_a,
            prot_b,
            aa_weight=zerop_aa_weight,
            crc_alpha=conformal_alpha,
        )
        if run_zerop
        else None
    )
    if1_res = (
        compute_inverse_folding_layer(
            prot_a,
            prot_b,
            struct_res,
            seq_res=seq_res,
            highlight_regions_a=region_set or None,
            regions_label=regions_label,
        )
        if run_esm_if1
        else None
    )
    plm_res = (
        compute_plm_layer(
            prot_a,
            prot_b,
            struct_res,
            model_name=plm_model,
            motif_window=motif_window,
            highlight_regions_a=region_set or None,
            regions_label=regions_label,
            seq_res=seq_res,
            zs_mode=zs_mode,
            trust_remote_code=trust_remote_code,
            revision=plm_revision,
        )
        if run_plm
        else None
    )
    enzyme_res = (
        compute_enzyme_layer(
            prot_a,
            prot_b,
            struct_res,
            run_creep=run_creep,
            creep_split=creep_split,
        )
        if effective_enzyme
        else None
    )
    conformal_res = (
        compute_conformal_layer(
            seq_res,
            struct_res,
            plm_res,
            metric=conformal_metric,
            alpha=conformal_alpha,
            delta=conformal_delta,
            calibration_path=conformal_calibration_path,
        )
        if include_conformal
        else None
    )
    return ComparisonResult(
        prot_a=prot_a,
        prot_b=prot_b,
        seq_res=seq_res,
        struct_res=struct_res,
        plm_res=plm_res,
        enzyme_res=enzyme_res,
        zerop_res=zerop_res,
        if1_res=if1_res,
        conformal_res=conformal_res,
        highlight_regions_a=region_set,
        regions_label=regions_label,
        include_allergenicity=include_allergenicity,
        include_enzyme=effective_enzyme,
        include_conformal=include_conformal,
        zs_mode=zs_mode,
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
    zs_mode: ZeroShotMode = "wt-marginal",
    motif_window: int = 10,
    highlight_regions_a: str | set[int] | list[int] | None = None,
    regions_label: str = "Highlighted Regions",
    include_allergenicity: bool = False,
    include_enzyme: bool = False,
    run_creep: bool = False,
    creep_split: str = "easy_split",
    run_zerop: bool = False,
    zerop_aa_weight: float = ZEROP_AA_WEIGHT_PRIMARY,
    run_esm_if1: bool = False,
    include_conformal: bool = False,
    conformal_metric: ConformalMetric = "tm_max",
    conformal_alpha: float = 0.10,
    conformal_delta: float = 0.10,
    conformal_calibration_path: str | Path | None = None,
    trust_remote_code: bool | None = None,
    plm_revision: str | None = None,
    cache_dir: str | Path = "structures_cache",
    save_reports_dir: str | Path | None = None,
) -> tuple[pd.DataFrame, list[ComparisonResult]]:
    """Screen a reference Protein A against a list of target protein identifiers (1 vs. N)."""
    region_set = parse_residue_ranges(highlight_regions_a)
    effective_enzyme = include_enzyme or run_creep
    compute_full_b = (save_reports_dir is not None) or run_esm_if1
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
            zs_mode=zs_mode,
            motif_window=motif_window,
            highlight_regions_a=region_set,
            regions_label=regions_label,
            include_allergenicity=include_allergenicity,
            include_enzyme=effective_enzyme,
            run_creep=run_creep,
            creep_split=creep_split,
            run_zerop=run_zerop,
            zerop_aa_weight=zerop_aa_weight,
            run_esm_if1=run_esm_if1,
            include_conformal=include_conformal,
            conformal_metric=conformal_metric,
            conformal_alpha=conformal_alpha,
            conformal_delta=conformal_delta,
            conformal_calibration_path=conformal_calibration_path,
            trust_remote_code=trust_remote_code,
            plm_revision=plm_revision,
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
        if res.zerop_res is not None:
            row["0p swrev3d"] = round(res.zerop_res["swrev3d"], 1)
            row["0p LDDT"] = round(res.zerop_res["lddt"], 3)
            row["0p P(Fold)"] = round(res.zerop_res["sva"]["fold_p"], 3)
            row["0p P(Sfam)"] = round(res.zerop_res["sva"]["sfam_p"], 3)
        if res.if1_res is not None:
            d_ba = res.if1_res["delta_ll_b_on_a"]
            row["ESM-IF1 ΔLL (B→A)"] = round(d_ba, 3) if np.isfinite(d_ba) else np.nan
            row["ESM-IF1 Enc Cos"] = round(res.if1_res["encoder_global_cosine"], 3)
        if res.plm_res is not None:
            row["pLM Global Cos"] = round(res.plm_res["global_cosine"], 3)
            row["pLM Mean EBA Z"] = round(res.plm_res["plm_mean_eba"], 2)
            row["pLM EBA (norm.)"] = round(res.plm_res["plm_aln"]["norm_score"], 3)
            zs = res.plm_res.get("zero_shot")
            if zs is not None:
                m_dllr = zs["mean_dllr_substituted"]
                row["Mean ΔLLR"] = round(m_dllr, 2) if np.isfinite(m_dllr) else np.nan
                row["Disruptive (≤-2, %)"] = round(zs["frac_disruptive_2_pct"], 1)
        if res.enzyme_res is not None:
            ec = res.enzyme_res["ec"]
            lvl = ec.get("max_match_level")
            row["EC Match"] = f"L{lvl}/4" if lvl is not None else "N/A"
            row["Shared Rhea"] = len(res.enzyme_res["shared_rhea"])
            if res.enzyme_res.get("creep") is not None:
                row["CREEP Cos"] = round(res.enzyme_res["creep"]["cosine_similarity"], 3)
        if res.conformal_res is not None:
            cpr = res.conformal_res
            row["CPR P(match)"] = round(cpr["p_calibrated"], 3)
            row["CPR Interval"] = f"[{cpr['p0']:.2f}, {cpr['p1']:.2f}]"
            row["CPR p-value"] = round(cpr["p_value"], 4)
            row[f"CPR FDR Hit (α={cpr['alpha']:g})"] = bool(cpr["passes_fdr"])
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
