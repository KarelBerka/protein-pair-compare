"""Command-line interface for protein-pair-compare."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from protein_pair_compare import __version__
from protein_pair_compare.conformal import VALID_CONFORMAL_METRICS
from protein_pair_compare.enzyme import CREEP_VALID_SPLITS
from protein_pair_compare.pipeline import batch_compare, compare_proteins
from protein_pair_compare.plm import DEFAULT_PLM_MODEL, PLM_MODEL_ALIASES
from protein_pair_compare.viz.plots import plot_batch_map
from protein_pair_compare.zerop import ZEROP_AA_WEIGHT_PRIMARY


def _add_shared_args(parser: argparse.ArgumentParser) -> None:
    aliases_txt = ", ".join(PLM_MODEL_ALIASES.keys())
    parser.add_argument(
        "--no-plm",
        action="store_true",
        help="Skip protein language model analysis (fast sequence + 3D mode without PyTorch).",
    )
    parser.add_argument(
        "--plm-model",
        default=DEFAULT_PLM_MODEL,
        help=f"pLM backbone alias ({aliases_txt}) or HuggingFace repo ID (default: {DEFAULT_PLM_MODEL}).",
    )
    parser.add_argument(
        "--trust-remote-code",
        action="store_true",
        default=None,
        help="Explicitly allow executing unpinned remote code for custom HuggingFace ESM-C repositories.",
    )
    parser.add_argument(
        "--no-trust-remote-code",
        dest="trust_remote_code",
        action="store_false",
        help="Disallow remote code execution even for pinned ESM-C aliases.",
    )
    parser.add_argument(
        "--plm-revision",
        default=None,
        help="Optional immutable HuggingFace commit SHA or revision tag for pLM loading.",
    )
    parser.add_argument(
        "--zs-mode",
        choices=("wt-marginal", "masked-marginal", "off"),
        default="wt-marginal",
        help="Zero-shot ΔLLR substitution scoring mode for MLM backbones (default: wt-marginal).",
    )
    parser.add_argument(
        "--motif-window",
        type=int,
        default=10,
        help="Sliding window length (AA) for Top-5 pLM shared motif ranking (default: 10).",
    )
    parser.add_argument(
        "--allergen",
        action="store_true",
        help="Enable opt-in FAO/WHO allergenicity rules (symmetric 80-AA >=35%% & exact >=6/8-AA peptides).",
    )
    parser.add_argument(
        "--enzyme",
        action="store_true",
        help="Enable opt-in enzyme catalytic layer (UniProt EC hierarchy, Rhea reactions, active-site 3D RMSD).",
    )
    parser.add_argument(
        "--enzyme-creep",
        action="store_true",
        help="Enable opt-in enzyme layer plus Frances Arnold lab's pretrained CREEP enzyme-reaction cosine.",
    )
    parser.add_argument(
        "--creep-split",
        choices=CREEP_VALID_SPLITS,
        default="easy_split",
        help="CARE pretrained checkpoint split for --enzyme-creep (default: easy_split).",
    )
    parser.add_argument(
        "--zerop",
        action="store_true",
        help="Enable 0p zero-parameter C-alpha alignment + SCOPe40 SVA/CRC calibration (Boger & Doudna, 2026; no PyTorch).",
    )
    parser.add_argument(
        "--zerop-aa-weight",
        type=float,
        default=ZEROP_AA_WEIGHT_PRIMARY,
        help="BLOSUM62 weight for --zerop (1.4 primary, 0.0 pure C-alpha structure-only; default: 1.4).",
    )
    parser.add_argument(
        "--esm-if1",
        action="store_true",
        help="Enable opt-in ESM-IF1 3D backbone inverse folding (requires [inverse-folding] extra).",
    )
    parser.add_argument(
        "--conformal",
        action="store_true",
        help="Enable Conformal Protein Retrieval calibration (Venn-Abers interval, split p-value, FNR/FDR cutoffs).",
    )
    parser.add_argument(
        "--conformal-metric",
        choices=VALID_CONFORMAL_METRICS,
        default="tm_max",
        help="Metric calibrated by --conformal (default: tm_max).",
    )
    parser.add_argument(
        "--conformal-alpha",
        type=float,
        default=0.10,
        help="Target FDR/FNR risk level alpha for --conformal and --zerop CRC (default: 0.10).",
    )
    parser.add_argument(
        "--conformal-cal",
        default=None,
        help="Optional user calibration CSV (columns: score,label) for distribution-free --conformal guarantees.",
    )
    parser.add_argument(
        "--regions",
        "--epitopes",
        dest="regions",
        default=None,
        help="Comma-separated residue numbers/ranges on Protein A to highlight (e.g. '43-46,64,93,97').",
    )
    parser.add_argument(
        "--regions-label",
        default="Highlighted Regions",
        help="Display label for highlighted regions (default: 'Highlighted Regions').",
    )
    parser.add_argument(
        "--no-trim-signal",
        action="store_true",
        help="Do not trim UniProt-annotated signal peptides from AlphaFold DB models.",
    )
    parser.add_argument(
        "--cache-dir",
        default="structures_cache",
        help="Directory for caching downloaded AlphaFold DB / RCSB PDB structures (default: structures_cache).",
    )
    parser.add_argument(
        "--out",
        default="results",
        help="Output directory for generated tables, plots, and HTML reports (default: results).",
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="protein-pair-compare",
        description=(
            "Compare protein pairs across sequence, 3D structure (TM-align + DSSP + RSA), "
            "optional pLM (ESM-2 / ESM-C / ProstT5 + zero-shot ΔLLR), and opt-in enzyme / CREEP layers."
        ),
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    # Subcommand: compare (1 vs 1)
    p_cmp = sub.add_parser("compare", help="Compare a single pair of proteins (Protein A vs. Protein B).")
    p_cmp.add_argument("protein_a", help="Reference Protein A (UniProt ID, PDB:chain, or local .pdb/.cif path).")
    p_cmp.add_argument("protein_b", help="Target Protein B (UniProt ID, PDB:chain, or local .pdb/.cif path).")
    p_cmp.add_argument("--label-a", default=None, help="Optional display name for Protein A.")
    p_cmp.add_argument("--label-b", default=None, help="Optional display name for Protein B.")
    p_cmp.add_argument("--no-plots", action="store_true", help="Skip saving 300-DPI static PNG plots.")
    p_cmp.add_argument("--no-html", action="store_true", help="Skip saving interactive HTML reports.")
    p_cmp.add_argument("--json", dest="emit_json", action="store_true", help="Write summary.json and print JSON to stdout.")
    _add_shared_args(p_cmp)

    # Subcommand: batch (1 vs N)
    p_bat = sub.add_parser("batch", help="Screen reference Protein A against multiple target proteins (1 vs. N).")
    p_bat.add_argument("protein_a", help="Reference Protein A (UniProt ID, PDB:chain, or local .pdb/.cif path).")
    p_bat.add_argument(
        "targets",
        nargs="?",
        default=None,
        help="Comma-separated list of target identifiers (e.g. 'P68871,P69905,P02042').",
    )
    p_bat.add_argument("--targets-file", default=None, help="Path to newline-separated file of target identifiers.")
    p_bat.add_argument("--label-a", default=None, help="Optional display name for Protein A.")
    p_bat.add_argument("--no-plots", action="store_true", help="Skip saving batch_similarity_map.png.")
    p_bat.add_argument(
        "--save-reports",
        action="store_true",
        help="Also generate a unified PDBe-KB + Mol* HTML report for every pair in the batch.",
    )
    _add_shared_args(p_bat)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "compare":
        result = compare_proteins(
            args.protein_a,
            args.protein_b,
            label_a=args.label_a,
            label_b=args.label_b,
            trim_signal=not args.no_trim_signal,
            run_plm=not args.no_plm,
            plm_model=args.plm_model,
            zs_mode=args.zs_mode,
            motif_window=args.motif_window,
            highlight_regions_a=args.regions,
            regions_label=args.regions_label,
            include_allergenicity=args.allergen,
            include_enzyme=args.enzyme or args.enzyme_creep,
            run_creep=args.enzyme_creep,
            creep_split=args.creep_split,
            run_zerop=args.zerop,
            zerop_aa_weight=args.zerop_aa_weight,
            run_esm_if1=args.esm_if1,
            include_conformal=args.conformal,
            conformal_metric=args.conformal_metric,
            conformal_alpha=args.conformal_alpha,
            conformal_calibration_path=args.conformal_cal,
            trust_remote_code=args.trust_remote_code,
            plm_revision=args.plm_revision,
            cache_dir=args.cache_dir,
        )
        written = result.save_outputs(
            args.out,
            save_plots=not args.no_plots,
            save_html=not args.no_html,
            save_json=args.emit_json,
        )
        if args.emit_json:
            print(json.dumps(result.to_dict(), indent=2, ensure_ascii=False))
        else:
            print(result.summary_df().to_string(index=False))
            print(f"\nInterpretation: {result.interpretation()}")
            print("\nSaved files:")
            for key, path in written.items():
                print(f"  - {key}: {path}")
        return 0

    if args.command == "batch":
        target_ids: list[str] = []
        if args.targets:
            target_ids.extend(t.strip() for t in args.targets.split(",") if t.strip())
        if args.targets_file:
            lines = Path(args.targets_file).read_text(encoding="utf-8").splitlines()
            target_ids.extend(ln.strip() for ln in lines if ln.strip() and not ln.strip().startswith("#"))
        if not target_ids:
            parser.error("Provide target identifiers via positional `targets` or `--targets-file`.")

        out_dir = Path(args.out)
        out_dir.mkdir(parents=True, exist_ok=True)
        batch_df, _ = batch_compare(
            args.protein_a,
            target_ids,
            label_a=args.label_a,
            trim_signal=not args.no_trim_signal,
            run_plm=not args.no_plm,
            plm_model=args.plm_model,
            zs_mode=args.zs_mode,
            motif_window=args.motif_window,
            highlight_regions_a=args.regions,
            regions_label=args.regions_label,
            include_allergenicity=args.allergen,
            include_enzyme=args.enzyme or args.enzyme_creep,
            run_creep=args.enzyme_creep,
            creep_split=args.creep_split,
            run_zerop=args.zerop,
            zerop_aa_weight=args.zerop_aa_weight,
            run_esm_if1=args.esm_if1,
            include_conformal=args.conformal,
            conformal_metric=args.conformal_metric,
            conformal_alpha=args.conformal_alpha,
            conformal_calibration_path=args.conformal_cal,
            trust_remote_code=args.trust_remote_code,
            plm_revision=args.plm_revision,
            cache_dir=args.cache_dir,
            save_reports_dir=(out_dir / "reports") if args.save_reports else None,
        )
        csv_path = out_dir / "batch_comparison.csv"
        batch_df.to_csv(csv_path, index=False, encoding="utf-8-sig")
        print(batch_df.to_string(index=False))
        print(f"\nSaved batch table: {csv_path}")

        if not args.no_plots and not batch_df.empty:
            import matplotlib.pyplot as plt

            map_path = out_dir / "batch_similarity_map.png"
            fig = plot_batch_map(
                batch_df,
                ref_id=args.protein_a,
                include_allergenicity=args.allergen,
                save_path=map_path,
                show=False,
            )
            if fig is not None:
                plt.close(fig)
                print(f"Saved batch similarity map: {map_path}")
        return 0

    return 1


if __name__ == "__main__":
    sys.exit(main())
