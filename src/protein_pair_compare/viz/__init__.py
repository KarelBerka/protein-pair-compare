"""Visualization modules: PDBe-KB sequence viewer, synchronized PDBe Mol* report, static plots, and py3Dmol."""

from protein_pair_compare.viz.molstar_report import build_molstar_report_html
from protein_pair_compare.viz.pdbekb import build_pdbekb_widget_html
from protein_pair_compare.viz.plots import (
    plot_1d_profile,
    plot_batch_map,
    plot_similarity_matrices,
)
from protein_pair_compare.viz.py3dmol_view import build_py3dmol_view

__all__ = [
    "build_molstar_report_html",
    "build_pdbekb_widget_html",
    "build_py3dmol_view",
    "plot_1d_profile",
    "plot_batch_map",
    "plot_similarity_matrices",
]
