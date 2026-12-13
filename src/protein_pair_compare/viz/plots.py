"""Publication-ready static Matplotlib plots (2D similarity matrices, 1D profiles, batch map)."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

if TYPE_CHECKING:
    from matplotlib.figure import Figure

    from protein_pair_compare.pipeline import ComparisonResult


def _contiguous_spans(values: list[int]) -> list[tuple[int, int]]:
    if not values:
        return []
    ordered = sorted(set(values))
    spans: list[tuple[int, int]] = []
    start = prev = ordered[0]
    for v in ordered[1:]:
        if v == prev + 1:
            prev = v
        else:
            spans.append((start, prev))
            start = prev = v
    spans.append((start, prev))
    return spans


def plot_similarity_matrices(
    result: ComparisonResult,
    *,
    save_path: str | Path | None = None,
    dpi: int = 300,
    show: bool = True,
) -> Figure:
    """Plot 2D pairwise similarity matrices side-by-side (2 panels without pLM, 3 panels with pLM)."""
    prot_a = result.prot_a
    prot_b = result.prot_b
    seq_res = result.seq_res
    struct_res = result.struct_res
    plm_res = result.plm_res
    has_plm = plm_res is not None

    n_panels = 3 if has_plm else 2
    fig, axes = plt.subplots(1, n_panels, figsize=(6.3 * n_panels, 5.8), sharey=True)

    # Panel 1: Sequence (BLOSUM62)
    im0 = axes[0].imshow(seq_res["seq_matrix"], origin="lower", aspect="auto", cmap="coolwarm", vmin=-4, vmax=8)
    if seq_res["local_pairs"]:
        lx = [j for _, j in seq_res["local_pairs"]]
        ly = [i for i, _ in seq_res["local_pairs"]]
        axes[0].scatter(lx, ly, s=8, c="black", alpha=0.8, label="Local SW alignment")
    axes[0].set_title(f"1. Sequence (BLOSUM62)\nGlobal identity: {seq_res['global_identity_minlen_pct']:.1f}%")
    axes[0].set_xlabel(f"Protein B: {prot_b['id']} (residues)")
    axes[0].set_ylabel(f"Protein A: {prot_a['id']} (residues)")
    fig.colorbar(im0, ax=axes[0], fraction=0.046, pad=0.04, label="BLOSUM62 score")

    # Panel 2: 3D Structure (TM-align proximity)
    im1 = axes[1].imshow(
        struct_res["struct_sim_matrix"], origin="lower", aspect="auto", cmap="viridis", vmin=0.0, vmax=1.0
    )
    if struct_res["aligned_pairs"]:
        sx = [j for _, j in struct_res["aligned_pairs"]]
        sy = [i for i, _ in struct_res["aligned_pairs"]]
        axes[1].scatter(sx, sy, s=8, c="red", alpha=0.85, label="TM-align path")
    axes[1].set_title(
        f"2. 3D Structure (TM-align)\nTM-score: {struct_res['tm_max']:.3f}, RMSD: {struct_res['rmsd_A']:.2f} Å"
    )
    axes[1].set_xlabel(f"Protein B: {prot_b['id']} (residues)")
    fig.colorbar(im1, ax=axes[1], fraction=0.046, pad=0.04, label="3D proximity 1/(1+(d/5)²)")

    # Panel 3: pLM (EBA Z-score)
    if has_plm:
        fam_lbl = {"esm2": "ESM-2", "esmc": "ESM-C", "prostt5": "ProstT5"}.get(
            plm_res.get("model_family", "esm2"), "pLM"
        )
        vmax_eba = max(3.5, float(np.percentile(plm_res["eba_matrix"], 99.5)))
        im2 = axes[2].imshow(
            plm_res["eba_matrix"], origin="lower", aspect="auto", cmap="magma", vmin=-1.5, vmax=vmax_eba
        )
        if plm_res["plm_aln"]["pairs"]:
            px = [j for _, j in plm_res["plm_aln"]["pairs"]]
            py = [i for i, _ in plm_res["plm_aln"]["pairs"]]
            axes[2].scatter(px, py, s=8, c="cyan", alpha=0.85, label="Local pLM path")
        axes[2].set_title(f"3. pLM Embeddings ({fam_lbl} EBA)\nMean EBA Z: {plm_res['plm_mean_eba']:.2f}")
        axes[2].set_xlabel(f"Protein B: {prot_b['id']} (residues)")
        fig.colorbar(im2, ax=axes[2], fraction=0.046, pad=0.04, label="EBA Z-score")

    if result.highlight_regions_a:
        reg_idx_spans = _contiguous_spans(
            [i for i, rn in enumerate(prot_a["resnums"]) if int(rn) in result.highlight_regions_a]
        )
        for idx_i, (s_i, e_i) in enumerate(reg_idx_spans):
            axes[0].axhspan(
                s_i - 0.5,
                e_i + 0.5,
                xmin=0.0,
                xmax=0.028,
                color="lime",
                alpha=0.9,
                label=result.regions_label if idx_i == 0 else None,
            )

    for ax_m in axes:
        handles, _ = ax_m.get_legend_handles_labels()
        if handles:
            ax_m.legend(loc="upper left", fontsize=8)

    fig.tight_layout()
    if save_path is not None:
        fig.savefig(save_path, dpi=dpi, bbox_inches="tight")
    if show:
        plt.show()
    return fig


def plot_1d_profile(
    result: ComparisonResult,
    *,
    save_path: str | Path | None = None,
    dpi: int = 300,
    show: bool = True,
) -> Figure:
    """Plot stacked 1D similarity profiles along reference Protein A (dynamic tracks for Sequence, 3D, 0p, ESM-IF1, pLM, ΔLLR)."""
    prot_a = result.prot_a
    prot_b = result.prot_b
    seq_res = result.seq_res
    struct_res = result.struct_res
    zerop_res = result.zerop_res
    if1_res = result.if1_res
    plm_res = result.plm_res
    has_zerop = zerop_res is not None
    has_if1 = if1_res is not None
    has_plm = plm_res is not None
    zs = plm_res.get("zero_shot") if has_plm else None
    has_zs = zs is not None

    la = len(prot_a["seq"])
    lb = len(prot_b["seq"])
    x_pos = prot_a["resnums"][:la]

    blosum_row_max = np.max(seq_res["seq_matrix"][:la, :lb], axis=1)
    blosum_aligned = seq_res["local_blosum_1d"][:la]
    struct_nearest_sim = 1.0 / (1.0 + (struct_res["nearest_dist_1d"][:la] / 5.0) ** 2)
    struct_aligned_sim = 1.0 / (1.0 + (struct_res["aligned_dist_1d"][:la] / 5.0) ** 2)

    panels: list[str] = ["seq", "struct"]
    if has_zerop:
        panels.append("zerop")
    if has_if1:
        panels.append("if1")
    if has_plm:
        panels.append("plm")
    if has_zs:
        panels.append("zs")

    n_rows = len(panels)
    fig, ax = plt.subplots(n_rows, 1, figsize=(15, 2.65 * n_rows), sharex=True)

    reg_rn_spans = (
        _contiguous_spans([int(rn) for rn in x_pos if int(rn) in result.highlight_regions_a])
        if result.highlight_regions_a
        else []
    )
    active_rns = (
        result.enzyme_res["active_site_stats"]["resnums_a"]
        if (result.enzyme_res is not None and result.enzyme_res.get("active_site_stats"))
        else []
    )
    for axis in ax:
        for s_rn, e_rn in reg_rn_spans:
            axis.axvspan(s_rn - 0.5, e_rn + 0.5, color="gold", alpha=0.22)
        for a_rn in active_rns:
            axis.axvline(a_rn, color="#f59e0b", ls=":", lw=1.2, alpha=0.8)

    for axis, kind in zip(ax, panels, strict=True):
        if kind == "seq":
            axis.plot(x_pos, blosum_row_max, color="steelblue", alpha=0.45, lw=1.2, label="Max BLOSUM62 in B")
            axis.plot(x_pos, blosum_aligned, color="navy", lw=1.8, label="Aligned position (SW)")
            if reg_rn_spans:
                handles0, _ = axis.get_legend_handles_labels()
                handles0.append(mpatches.Patch(color="gold", alpha=0.35, label=result.regions_label))
                axis.legend(handles=handles0, loc="upper right", fontsize=8)
            else:
                axis.legend(loc="upper right", fontsize=8)
            axis.set_ylabel("BLOSUM62")
            axis.set_title(f"Similarity Profile Along Protein A ({prot_a['id']}) vs. {prot_b['id']}")
            axis.grid(alpha=0.25)
        elif kind == "struct":
            axis.plot(x_pos, struct_nearest_sim, color="mediumseagreen", alpha=0.5, lw=1.2, label="Nearest C-alpha in B")
            axis.plot(x_pos, struct_aligned_sim, color="darkgreen", lw=1.8, label="TM-align pair")
            axis.set_ylabel("3D proximity\n(0 to 1)")
            axis.set_ylim(0, 1.05)
            axis.legend(loc="upper right", fontsize=8)
            axis.grid(alpha=0.25)
        elif kind == "zerop" and zerop_res is not None:
            axis.plot(x_pos, zerop_res["cos_max_1d"][:la], color="#67e8f9", alpha=0.75, lw=1.2, label="Max 0p Cα cosine in B")
            axis.plot(x_pos, zerop_res["cos_aligned_1d"][:la], color="#0891b2", lw=1.8, label="0p Cα alignment")
            axis.axhline(0.5, color="gray", ls="--", lw=0.9, alpha=0.7)
            axis.set_ylabel("0p Cα\ncosine")
            axis.set_ylim(-0.2, 1.05)
            axis.legend(loc="upper right", fontsize=8)
            axis.grid(alpha=0.25)
        elif kind == "if1" and if1_res is not None:
            la_if1 = len(if1_res["if1_dllr_1d"])
            x_if1 = np.asarray(prot_a["resnums"][:la_if1])
            y_if1 = np.asarray(if1_res["if1_dllr_1d"], dtype=float)
            finite = np.isfinite(y_if1)
            colors = [
                "#b91c1c" if v <= -4.0 else ("#ef4444" if v <= -2.0 else ("#fca5a5" if v < 0.0 else ("#16a34a" if v >= 1.0 else "#86efac")))
                for v in y_if1[finite]
            ]
            axis.bar(x_if1[finite], y_if1[finite], width=0.85, color=colors, edgecolor="none")
            axis.axhline(0.0, color="#475569", lw=0.9)
            axis.axhline(-2.0, color="#ef4444", ls="--", lw=1.0, label="Destabilizing cutoff (ΔLLR = −2.0)")
            axis.set_ylabel("ESM-IF1\n3D ΔLLR")
            axis.legend(loc="lower right", fontsize=8)
            axis.grid(alpha=0.25)
        elif kind == "plm" and plm_res is not None:
            la_plm = plm_res["eba_matrix"].shape[0]
            x_pos_plm = prot_a["resnums"][:la_plm]
            eba_row_max = np.max(plm_res["eba_matrix"], axis=1)
            eba_aligned = plm_res["plm_eba_aligned_1d"][:la_plm]
            axis.plot(x_pos_plm, eba_row_max, color="orchid", alpha=0.55, lw=1.2, label="Max EBA Z-score in B")
            axis.plot(x_pos_plm, eba_aligned, color="purple", lw=1.8, label="Local pLM alignment")
            axis.axhline(2.0, color="gray", ls="--", lw=1.0, label="Reference threshold Z = 2.0")
            axis.set_ylabel("pLM EBA Z")
            axis.legend(loc="upper right", fontsize=8)
            axis.grid(alpha=0.25)
        elif kind == "zs" and zs is not None:
            la_zs = len(zs["dllr_1d"])
            x_zs = np.asarray(prot_a["resnums"][:la_zs])
            y_zs = np.asarray(zs["dllr_1d"], dtype=float)
            finite = np.isfinite(y_zs)
            colors = [
                "#b91c1c" if v <= -4.0 else ("#ef4444" if v <= -2.0 else ("#fca5a5" if v < 0.0 else ("#16a34a" if v >= 1.0 else "#86efac")))
                for v in y_zs[finite]
            ]
            axis.bar(x_zs[finite], y_zs[finite], width=0.85, color=colors, edgecolor="none")
            axis.axhline(0.0, color="#475569", lw=0.9)
            axis.axhline(-2.0, color="#ef4444", ls="--", lw=1.0, label="Disruptive cutoff (ΔLLR = −2.0)")
            axis.set_ylabel(f"Zero-Shot\nΔLLR ({zs['mode']})")
            axis.legend(loc="lower right", fontsize=8)
            axis.grid(alpha=0.25)

    ax[-1].set_xlabel(f"Residue position in Protein A ({prot_a['id']})")
    fig.tight_layout()
    if save_path is not None:
        fig.savefig(save_path, dpi=dpi, bbox_inches="tight")
    if show:
        plt.show()
    return fig


def plot_batch_map(
    batch_df: pd.DataFrame,
    *,
    ref_id: str,
    include_allergenicity: bool = False,
    save_path: str | Path | None = None,
    dpi: int = 300,
    show: bool = True,
) -> Any:
    """Plot a 2D similarity landscape for batch screening (Sequence Identity vs. TM-score, colored by pLM or RMSD)."""
    if batch_df.empty:
        return None
    has_plm_col = "pLM EBA (norm.)" in batch_df.columns
    color_col = "pLM EBA (norm.)" if has_plm_col else "RMSD (Å)"
    cmap = "plasma" if has_plm_col else "viridis_r"
    cbar_label = "pLM EBA normalized score" if has_plm_col else "RMSD (Å)"

    valid = batch_df.dropna(subset=["Seq. Identity (%)", "TM-score (max)", color_col])
    if valid.empty:
        return None

    fig, ax = plt.subplots(figsize=(8.5, 5.5))
    sc = ax.scatter(
        valid["Seq. Identity (%)"],
        valid["TM-score (max)"],
        c=valid[color_col],
        cmap=cmap,
        s=110,
        edgecolors="black",
    )
    id_col = "Target ID" if "Target ID" in valid.columns else valid.columns[0]
    for _, row in valid.iterrows():
        ax.annotate(
            str(row[id_col]),
            (row["Seq. Identity (%)"], row["TM-score (max)"]),
            xytext=(5, 4),
            textcoords="offset points",
            fontsize=8,
        )
    if include_allergenicity:
        ax.axvline(35.0, color="red", ls="--", lw=1.2, label="FAO/WHO threshold (35%)")
    else:
        ax.axvline(30.0, color="gray", ls="--", lw=1.1, label="Twilight-zone reference (30%)")
    ax.axhline(0.5, color="green", ls="--", lw=1.2, label="Same 3D fold threshold (TM = 0.5)")
    ax.set_xlabel(f"Global sequence identity vs. {ref_id} (%)")
    ax.set_ylabel("TM-score (max)")
    ax.set_title(
        "Similarity Landscape: Sequence vs. 3D Structure vs. pLM (color)"
        if has_plm_col
        else "Similarity Landscape: Sequence vs. 3D Structure (colored by RMSD)"
    )
    fig.colorbar(sc, ax=ax, label=cbar_label)
    ax.legend(loc="lower right", fontsize=8)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    if save_path is not None:
        fig.savefig(save_path, dpi=dpi, bbox_inches="tight")
    if show:
        plt.show()
    return fig
