"""Lightweight full-atom py3Dmol 3D superposition viewer for Google Colab and Jupyter."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from protein_pair_compare.structures import build_pdb_string

if TYPE_CHECKING:
    from protein_pair_compare.pipeline import ComparisonResult


def build_py3dmol_view(
    result: ComparisonResult,
    *,
    width: int = 880,
    height: int = 560,
    show_surface_a: bool = False,
) -> Any:
    """Create a configured py3Dmol.view displaying full-atom superposed Protein A and Protein B."""
    try:
        import py3Dmol
    except ImportError as exc:
        raise ImportError(
            "py3Dmol is required for interactive notebook 3D rendering. "
            "Install it with: pip install 'protein-pair-compare[viz]' (or [colab])."
        ) from exc

    prot_a = result.prot_a
    prot_b = result.prot_b
    struct_res = result.struct_res

    pdb_a_sup = build_pdb_string(
        prot_a,
        chain_id="A",
        rot_matrix=struct_res["rot_matrix"],
        trans_vec=struct_res["trans_vec"],
        ca_coords_override=struct_res["coords_a_sup"],
    )
    pdb_b_ref = build_pdb_string(prot_b, chain_id="B")

    view = py3Dmol.view(width=width, height=height)
    view.addModel(pdb_a_sup, "pdb")
    view.addModel(pdb_b_ref, "pdb")

    view.setStyle({"model": 0}, {"cartoon": {"color": "#2b6cb0", "thickness": 0.4}})
    view.setStyle({"model": 1}, {"cartoon": {"color": "#a0aec0", "opacity": 0.72, "thickness": 0.4}})

    if show_surface_a and prot_a.get("has_full_atoms"):
        view.addSurface(py3Dmol.VDW, {"opacity": 0.28, "color": "#cbd5e1"}, {"model": 0})

    if result.highlight_regions_a:
        reg_list = sorted(int(rn) for rn in prot_a["resnums"] if int(rn) in result.highlight_regions_a)
        if reg_list:
            reg_style: dict[str, Any] = {"cartoon": {"color": "#e53e3e", "thickness": 0.65}}
            if prot_a.get("has_full_atoms"):
                reg_style["stick"] = {"color": "#e53e3e", "radius": 0.16}
            else:
                reg_style["sphere"] = {"color": "#e53e3e", "radius": 0.75}
            view.setStyle({"model": 0, "resi": reg_list}, reg_style)

    if result.plm_res is not None and result.plm_res["motifs_records"]:
        top_m = result.plm_res["motifs_records"][0]
        style_a: dict[str, Any] = {"cartoon": {"color": "#dd6b20", "thickness": 0.85}}
        style_b: dict[str, Any] = {"cartoon": {"color": "#b83280", "thickness": 0.85}}
        if prot_a.get("has_full_atoms"):
            style_a["stick"] = {"color": "#dd6b20", "radius": 0.2}
        else:
            style_a["sphere"] = {"color": "#dd6b20", "radius": 0.9}
        if prot_b.get("has_full_atoms"):
            style_b["stick"] = {"color": "#b83280", "radius": 0.2}
        else:
            style_b["sphere"] = {"color": "#b83280", "radius": 0.9}
        view.setStyle({"model": 0, "resi": top_m["res_a"]}, style_a)
        view.setStyle({"model": 1, "resi": top_m["res_b"]}, style_b)

    view.zoomTo()
    return view
