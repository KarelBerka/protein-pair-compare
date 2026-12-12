"""protein-pair-compare: Pairwise protein comparison across sequence, 3D structure, pLM, zero-shot ΔLLR, and enzymes."""

from protein_pair_compare.enzyme import (
    CREEP_HF_REPO,
    CREEP_VALID_SPLITS,
    clear_creep_caches,
    compare_ec_hierarchy,
    compute_creep_similarity,
    compute_enzyme_layer,
    extract_creep_embedding,
)
from protein_pair_compare.pipeline import (
    ComparisonResult,
    batch_compare,
    compare_loaded_proteins,
    compare_proteins,
)
from protein_pair_compare.plm import (
    DEFAULT_PLM_MODEL,
    PLM_MODEL_ALIASES,
    clear_plm_caches,
    compute_eba_matrix,
    compute_plm_layer,
    compute_zero_shot_substitutions,
    detect_plm_family,
    extract_per_residue_embeddings,
    extract_per_residue_embeddings_with_logits,
    find_top_motifs,
    is_plm_available,
    local_plm_alignment,
    resolve_plm_model,
)
from protein_pair_compare.references import (
    METHOD_REFERENCES,
    format_references_html,
    format_references_markdown,
    get_all_references,
    get_references_for_result,
)
from protein_pair_compare.sequence import (
    build_blosum_matrix,
    compute_sequence_layer,
    fao_who_80aa_check,
    longest_exact_kmer,
)
from protein_pair_compare.structure_align import (
    compute_structure_layer,
    superpose_coords_verified,
)
from protein_pair_compare.structures import (
    assign_secondary_structure_dssp,
    build_combined_superposed_pdb,
    build_pdb_string,
    compute_rsa_shrake_rupley,
    load_protein,
    parse_residue_ranges,
)
from protein_pair_compare.viz import (
    build_molstar_report_html,
    build_pdbekb_widget_html,
    build_py3dmol_view,
    plot_1d_profile,
    plot_batch_map,
    plot_similarity_matrices,
)

__version__ = "0.4.0"

__all__ = [
    "__version__",
    "CREEP_HF_REPO",
    "CREEP_VALID_SPLITS",
    "DEFAULT_PLM_MODEL",
    "METHOD_REFERENCES",
    "PLM_MODEL_ALIASES",
    "ComparisonResult",
    "assign_secondary_structure_dssp",
    "batch_compare",
    "build_blosum_matrix",
    "build_combined_superposed_pdb",
    "build_molstar_report_html",
    "build_pdb_string",
    "build_pdbekb_widget_html",
    "build_py3dmol_view",
    "clear_creep_caches",
    "clear_plm_caches",
    "compare_ec_hierarchy",
    "compare_loaded_proteins",
    "compare_proteins",
    "compute_creep_similarity",
    "compute_eba_matrix",
    "compute_enzyme_layer",
    "compute_plm_layer",
    "compute_rsa_shrake_rupley",
    "compute_sequence_layer",
    "compute_structure_layer",
    "compute_zero_shot_substitutions",
    "detect_plm_family",
    "extract_creep_embedding",
    "extract_per_residue_embeddings",
    "extract_per_residue_embeddings_with_logits",
    "fao_who_80aa_check",
    "find_top_motifs",
    "format_references_html",
    "format_references_markdown",
    "get_all_references",
    "get_references_for_result",
    "is_plm_available",
    "load_protein",
    "local_plm_alignment",
    "longest_exact_kmer",
    "parse_residue_ranges",
    "plot_1d_profile",
    "plot_batch_map",
    "plot_similarity_matrices",
    "resolve_plm_model",
    "superpose_coords_verified",
]
