"""Authoritative bibliographic references for all methods, models, databases, and viewers used."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from protein_pair_compare.pipeline import ComparisonResult


METHOD_REFERENCES: dict[str, dict[str, str]] = {
    # 1. Sequence Alignment & Allergenicity
    "needleman_wunsch_1970": {
        "key": "needleman_wunsch_1970",
        "category": "1. Sequence Alignment & Scoring",
        "method": "Needleman–Wunsch global alignment",
        "authors": "Needleman, S. B. & Wunsch, C. D.",
        "year": "1970",
        "title": "A general method applicable to the search for similarities in the amino acid sequence of two proteins",
        "venue": "Journal of Molecular Biology, 48(3), 443–453",
        "doi": "10.1016/0022-2836(70)90057-4",
        "url": "https://doi.org/10.1016/0022-2836(70)90057-4",
    },
    "smith_waterman_1981": {
        "key": "smith_waterman_1981",
        "category": "1. Sequence Alignment & Scoring",
        "method": "Smith–Waterman local alignment",
        "authors": "Smith, T. F. & Waterman, M. S.",
        "year": "1981",
        "title": "Identification of common molecular subsequences",
        "venue": "Journal of Molecular Biology, 147(1), 195–197",
        "doi": "10.1016/0022-2836(81)90087-5",
        "url": "https://doi.org/10.1016/0022-2836(81)90087-5",
    },
    "blosum62_1992": {
        "key": "blosum62_1992",
        "category": "1. Sequence Alignment & Scoring",
        "method": "BLOSUM62 substitution matrix",
        "authors": "Henikoff, S. & Henikoff, J. G.",
        "year": "1992",
        "title": "Amino acid substitution matrices from protein blocks",
        "venue": "PNAS, 89(22), 10915–10919",
        "doi": "10.1073/pnas.89.22.10915",
        "url": "https://doi.org/10.1073/pnas.89.22.10915",
    },
    "fao_who_codex_2003": {
        "key": "fao_who_codex_2003",
        "category": "1. Sequence Alignment & Scoring",
        "method": "FAO/WHO & Codex 80-AA (>=35%) / exact peptide allergenicity rules",
        "authors": "FAO/WHO (2001) & Codex Alimentarius Commission",
        "year": "2003",
        "title": "Guideline for the Conduct of Food Safety Assessment of Foods Derived from Recombinant-DNA Plants (CAC/GL 45-2003)",
        "venue": "Joint FAO/WHO Food Standards Programme, Rome",
        "doi": "",
        "url": "https://www.fao.org/fao-who-codexalimentarius/",
    },
    # 2. 3D Structure, Surface & Databases
    "tm_align_2005": {
        "key": "tm_align_2005",
        "category": "2. 3D Structure, Surface & Databases",
        "method": "TM-align 3D superposition & TM-score",
        "authors": "Zhang, Y. & Skolnick, J.",
        "year": "2005",
        "title": "TM-align: a protein structure alignment algorithm based on the TM-score",
        "venue": "Nucleic Acids Research, 33(7), 2302–2309",
        "doi": "10.1093/nar/gki524",
        "url": "https://doi.org/10.1093/nar/gki524",
    },
    "tm_score_threshold_2010": {
        "key": "tm_score_threshold_2010",
        "category": "2. 3D Structure, Surface & Databases",
        "method": "TM-score >= 0.5 same-fold significance threshold",
        "authors": "Xu, J. & Zhang, Y.",
        "year": "2010",
        "title": "How significant is a protein structure similarity with TM-score = 0.5?",
        "venue": "Bioinformatics, 26(7), 889–895",
        "doi": "10.1093/bioinformatics/btq066",
        "url": "https://doi.org/10.1093/bioinformatics/btq066",
    },
    "zerop_2026": {
        "key": "zerop_2026",
        "category": "2. 3D Structure, Surface & Databases",
        "method": "0p zero-parameter C-alpha structural alignment & SCOPe40 SVA/CRC",
        "authors": "Boger, R. S. & Doudna, J. A.",
        "year": "2026",
        "title": "A zero-parameter biophysical model outperforms learned protein structural alignments",
        "venue": "bioRxiv (December 2026)",
        "doi": "10.64898/2026.12.03.771265",
        "url": "https://doi.org/10.64898/2026.12.03.771265",
    },
    "dssp_1983": {
        "key": "dssp_1983",
        "category": "2. 3D Structure, Surface & Databases",
        "method": "DSSP backbone H-bond secondary structure (H, G, E, C)",
        "authors": "Kabsch, W. & Sander, C.",
        "year": "1983",
        "title": "Dictionary of protein secondary structure: pattern recognition of hydrogen-bonded and geometrical features",
        "venue": "Biopolymers, 22(12), 2577–2637",
        "doi": "10.1002/bip.360221211",
        "url": "https://doi.org/10.1002/bip.360221211",
    },
    "shrake_rupley_1973": {
        "key": "shrake_rupley_1973",
        "category": "2. 3D Structure, Surface & Databases",
        "method": "Shrake–Rupley solvent-accessible surface area (SASA)",
        "authors": "Shrake, A. & Rupley, J. A.",
        "year": "1973",
        "title": "Environment and exposure to solvent of protein atoms. Lysozyme and insulin",
        "venue": "Journal of Molecular Biology, 79(2), 351–371",
        "doi": "10.1016/0022-2836(73)90011-9",
        "url": "https://doi.org/10.1016/0022-2836(73)90011-9",
    },
    "tien_maxasa_2013": {
        "key": "tien_maxasa_2013",
        "category": "2. 3D Structure, Surface & Databases",
        "method": "Theoretical MaxASA normalization for RSA (%)",
        "authors": "Tien, M. Z., Meyer, A. G., Sydykova, D. K., Spielman, S. J., & Wilke, C. O.",
        "year": "2013",
        "title": "Maximum allowed solvent accessibilities of residues in proteins",
        "venue": "PLOS ONE, 8(11), e80635",
        "doi": "10.1371/journal.pone.0080635",
        "url": "https://doi.org/10.1371/journal.pone.0080635",
    },
    "biopython_2009": {
        "key": "biopython_2009",
        "category": "2. 3D Structure, Surface & Databases",
        "method": "Biopython (PairwiseAligner, PDB/mmCIF parser, SASA)",
        "authors": "Cock, P. J. A. et al.",
        "year": "2009",
        "title": "Biopython: freely available Python tools for computational molecular biology and bioinformatics",
        "venue": "Bioinformatics, 25(11), 1422–1423",
        "doi": "10.1093/bioinformatics/btp163",
        "url": "https://doi.org/10.1093/bioinformatics/btp163",
    },
    "alphafold_db_2024": {
        "key": "alphafold_db_2024",
        "category": "2. 3D Structure, Surface & Databases",
        "method": "AlphaFold Protein Structure Database (AFDB)",
        "authors": "Varadi, M. et al.",
        "year": "2024",
        "title": "AlphaFold Protein Structure Database in 2024: providing structure coverage for over 214 million protein sequences",
        "venue": "Nucleic Acids Research, 52(D1), D368–D375",
        "doi": "10.1093/nar/gkad1011",
        "url": "https://doi.org/10.1093/nar/gkad1011",
    },
    "rcsb_pdb_2000": {
        "key": "rcsb_pdb_2000",
        "category": "2. 3D Structure, Surface & Databases",
        "method": "RCSB Protein Data Bank (experimental 3D structures)",
        "authors": "Berman, H. M. et al.",
        "year": "2000",
        "title": "The Protein Data Bank",
        "venue": "Nucleic Acids Research, 28(1), 235–242",
        "doi": "10.1093/nar/28.1.235",
        "url": "https://doi.org/10.1093/nar/28.1.235",
    },
    "uniprot_2025": {
        "key": "uniprot_2025",
        "category": "2. 3D Structure, Surface & Databases",
        "method": "UniProtKB (signal peptides, EC numbers, active sites)",
        "authors": "The UniProt Consortium",
        "year": "2025",
        "title": "UniProt: the Universal Protein Knowledgebase in 2025",
        "venue": "Nucleic Acids Research, 53(D1), D609–D617",
        "doi": "10.1093/nar/gkae1010",
        "url": "https://doi.org/10.1093/nar/gkae1010",
    },
    # 3. Protein Language Models & Zero-Shot Scoring
    "esm2_2023": {
        "key": "esm2_2023",
        "category": "3. Protein Language Models & Zero-Shot Scoring",
        "method": "ESM-2 protein language model",
        "authors": "Lin, Z. et al.",
        "year": "2023",
        "title": "Evolutionary-scale prediction of atomic-level protein structure with a language model",
        "venue": "Science, 379(6637), 1123–1130",
        "doi": "10.1126/science.ade2574",
        "url": "https://doi.org/10.1126/science.ade2574",
    },
    "esmc_2024": {
        "key": "esmc_2024",
        "category": "3. Protein Language Models & Zero-Shot Scoring",
        "method": "ESM Cambrian (ESM-C / ESM++) protein language model",
        "authors": "EvolutionaryScale",
        "year": "2024",
        "title": "ESM Cambrian: Revealing the mysteries of proteins with unsupervised learning",
        "venue": "EvolutionaryScale Technical Report",
        "doi": "",
        "url": "https://evolutionaryscale.ai/blog/esm-cambrian",
    },
    "prostt5_2024": {
        "key": "prostt5_2024",
        "category": "3. Protein Language Models & Zero-Shot Scoring",
        "method": "ProstT5 bilingual sequence–structure (3Di) language model",
        "authors": "Heinzinger, M., Weissenow, K., Gomez Sanchez, J., Henkel, A., Mirdita, M., Steinegger, M., & Rost, B.",
        "year": "2024",
        "title": "Bilingual language model for protein sequence and structure",
        "venue": "NAR Genomics and Bioinformatics, 6(4), lqae150",
        "doi": "10.1093/nargab/lqae150",
        "url": "https://doi.org/10.1093/nargab/lqae150",
    },
    "eba_2024": {
        "key": "eba_2024",
        "category": "3. Protein Language Models & Zero-Shot Scoring",
        "method": "EBA (Embedding-Based Alignment) signal-enhanced Z-score",
        "authors": "Pantolini, L., Studer, G., Pereira, J., Durairaj, J., Tauriello, G., & Schwede, T.",
        "year": "2024",
        "title": "Embedding-based alignment: combining protein language models with dynamic programming alignment to detect structural similarities in the twilight-zone",
        "venue": "Bioinformatics, 40(1), btad786",
        "doi": "10.1093/bioinformatics/btad786",
        "url": "https://doi.org/10.1093/bioinformatics/btad786",
    },
    "meier_zeroshot_2021": {
        "key": "meier_zeroshot_2021",
        "category": "3. Protein Language Models & Zero-Shot Scoring",
        "method": "Zero-shot mutation effect scoring (WT-marginal & masked-marginal ΔLLR)",
        "authors": "Meier, J., Rao, R., Verkuil, R., Liu, J., Sercu, T., & Rives, A.",
        "year": "2021",
        "title": "Language models enable zero-shot prediction of the effects of mutations on protein function",
        "venue": "NeurIPS 2021, 34, 29287–29303",
        "doi": "10.1101/2021.07.09.450648",
        "url": "https://doi.org/10.1101/2021.07.09.450648",
    },
    "esm_if1_2022": {
        "key": "esm_if1_2022",
        "category": "3. Protein Language Models & Zero-Shot Scoring",
        "method": "ESM-IF1 3D backbone inverse folding (GVP-Transformer)",
        "authors": "Hsu, C., Verkuil, R., Liu, J., Lin, Z., Hie, B., Sercu, T., Lerer, A., & Rives, A.",
        "year": "2022",
        "title": "Learning inverse folding from millions of predicted structures",
        "venue": "ICML 2022, PMLR 162, 8946–8970",
        "doi": "10.1101/2022.04.10.487779",
        "url": "https://doi.org/10.1101/2022.04.10.487779",
    },
    "syntnpb_2026": {
        "key": "syntnpb_2026",
        "category": "3. Protein Language Models & Zero-Shot Scoring",
        "method": "Structure- and evolution-guided inverse folding design (Doudna lab)",
        "authors": "Skopintsev, P. et al. & Doudna, J. A.",
        "year": "2026",
        "title": "Structure and evolution-guided design of minimal RNA-guided nucleases",
        "venue": "Science (July 2026)",
        "doi": "10.1126/science.aed6123",
        "url": "https://doi.org/10.1126/science.aed6123",
    },
    "cpr_2025": {
        "key": "cpr_2025",
        "category": "4. Statistical Calibration & Enzyme Function",
        "method": "Conformal Protein Retrieval (conformal risk control, LTT FDR, Venn-Abers)",
        "authors": "Boger, R. S., Chithrananda, S., Angelopoulos, A. N., Yoon, P. H., Jordan, M. I., & Doudna, J. A.",
        "year": "2025",
        "title": "Functional protein mining with conformal guarantees",
        "venue": "Nature Communications, 16, 85",
        "doi": "10.1038/s41467-024-55676-y",
        "url": "https://doi.org/10.1038/s41467-024-55676-y",
    },
    "venn_abers_2014": {
        "key": "venn_abers_2014",
        "category": "4. Statistical Calibration & Enzyme Function",
        "method": "Venn-Abers probability calibration predictors",
        "authors": "Vovk, V. & Petej, I.",
        "year": "2014",
        "title": "Venn-Abers Predictors",
        "venue": "UAI 2014, arXiv:1211.0025",
        "doi": "",
        "url": "https://arxiv.org/abs/1211.0025",
    },
    # 4. Enzyme & Catalytic Function
    "rhea_2022": {
        "key": "rhea_2022",
        "category": "4. Enzyme & Catalytic Function",
        "method": "Rhea curated biochemical reaction database",
        "authors": "Bansal, P. et al.",
        "year": "2022",
        "title": "Rhea, the reaction knowledgebase in 2022",
        "venue": "Nucleic Acids Research, 50(D1), D693–D700",
        "doi": "10.1093/nar/gkab1016",
        "url": "https://doi.org/10.1093/nar/gkab1016",
    },
    "care_creep_2024": {
        "key": "care_creep_2024",
        "category": "4. Enzyme & Catalytic Function",
        "method": "CARE / CREEP contrastive enzyme–reaction embeddings (Arnold lab)",
        "authors": "Yang, J., Mora, A., Liu, S., Wittmann, B. J., Anandkumar, A., Arnold, F. H., & Yue, Y.",
        "year": "2024",
        "title": "CARE: a Benchmark Suite for the Classification and Retrieval of Enzymes",
        "venue": "NeurIPS 2024 (Datasets & Benchmarks Track), arXiv:2406.15669",
        "doi": "10.48550/arXiv.2406.15669",
        "url": "https://arxiv.org/abs/2406.15669",
    },
    "prottrans_2022": {
        "key": "prottrans_2022",
        "category": "4. Enzyme & Catalytic Function",
        "method": "ProtT5-XL encoder backbone (used inside CREEP)",
        "authors": "Elnaggar, A. et al.",
        "year": "2022",
        "title": "ProtTrans: Toward Understanding the Language of Life Through Self-Supervised Learning",
        "venue": "IEEE Transactions on Pattern Analysis and Machine Intelligence, 44(10), 7112–7127",
        "doi": "10.1109/TPAMI.2021.3095381",
        "url": "https://doi.org/10.1109/TPAMI.2021.3095381",
    },
    # 5. Interactive Visualization
    "molstar_2021": {
        "key": "molstar_2021",
        "category": "5. Interactive Visualization",
        "method": "Mol* / PDBe Mol* interactive 3D structure viewer",
        "authors": "Sehnal, D. et al.",
        "year": "2021",
        "title": "Mol* Viewer: modern web app for 3D visualization and analysis of large biomolecular structures",
        "venue": "Nucleic Acids Research, 49(W1), W431–W437",
        "doi": "10.1093/nar/gkab314",
        "url": "https://doi.org/10.1093/nar/gkab314",
    },
    "pdbekb_2022": {
        "key": "pdbekb_2022",
        "category": "5. Interactive Visualization",
        "method": "PDBe-KB structural feature track design",
        "authors": "Varadi, M. et al. (PDBe-KB Consortium)",
        "year": "2022",
        "title": "PDBe-KB: collaboratively defining the biological context of structural data",
        "venue": "Nucleic Acids Research, 50(D1), D534–D542",
        "doi": "10.1093/nar/gkab988",
        "url": "https://doi.org/10.1093/nar/gkab988",
    },
    "nightingale_2023": {
        "key": "nightingale_2023",
        "category": "5. Interactive Visualization",
        "method": "Nightingale / ProtVista sequence feature viewer paradigm",
        "authors": "Salazar, G. A. et al.",
        "year": "2023",
        "title": "Nightingale: web components for protein feature visualization",
        "venue": "Bioinformatics Advances, 3(1), vbad064",
        "doi": "10.1093/bioadv/vbad064",
        "url": "https://doi.org/10.1093/bioadv/vbad064",
    },
    "3dmol_2015": {
        "key": "3dmol_2015",
        "category": "5. Interactive Visualization",
        "method": "3Dmol.js / py3Dmol WebGL molecular viewer",
        "authors": "Rego, N. & Koes, D.",
        "year": "2015",
        "title": "3Dmol.js: molecular visualization with WebGL",
        "venue": "Bioinformatics, 31(8), 1322–1324",
        "doi": "10.1093/bioinformatics/btu829",
        "url": "https://doi.org/10.1093/bioinformatics/btu829",
    },
}


def get_all_references() -> list[dict[str, str]]:
    """Return all registered method references in canonical display order."""
    return [dict(ref) for ref in METHOD_REFERENCES.values()]


def get_references_for_result(result: ComparisonResult) -> list[dict[str, str]]:
    """Return the exact subset of bibliographic references relevant to a specific ComparisonResult."""
    keys: list[str] = [
        "needleman_wunsch_1970",
        "smith_waterman_1981",
        "blosum62_1992",
    ]
    if result.include_allergenicity:
        keys.append("fao_who_codex_2003")

    keys.extend([
        "tm_align_2005",
        "tm_score_threshold_2010",
        "dssp_1983",
        "shrake_rupley_1973",
        "tien_maxasa_2013",
        "biopython_2009",
    ])

    sources = f"{result.prot_a.get('source', '')} {result.prot_b.get('source', '')}"
    if "AlphaFold" in sources or result.prot_a.get("is_alphafold") or result.prot_b.get("is_alphafold"):
        keys.append("alphafold_db_2024")
        keys.append("uniprot_2025")
    if "RCSB PDB" in sources:
        keys.append("rcsb_pdb_2000")

    if result.plm_res is not None:
        family = result.plm_res.get("model_family", "esm2")
        if family == "esmc":
            keys.append("esmc_2024")
        elif family == "prostt5":
            keys.append("prostt5_2024")
        else:
            keys.append("esm2_2023")
        keys.append("eba_2024")
        if result.plm_res.get("zero_shot") is not None:
            keys.append("meier_zeroshot_2021")

    if result.zerop_res is not None:
        keys.extend(["zerop_2026", "cpr_2025", "venn_abers_2014"])

    if result.if1_res is not None:
        keys.extend(["esm_if1_2022", "syntnpb_2026"])

    if result.conformal_res is not None:
        keys.extend(["cpr_2025", "venn_abers_2014"])

    if result.enzyme_res is not None:
        if "uniprot_2025" not in keys:
            keys.append("uniprot_2025")
        keys.append("rhea_2022")
        if result.enzyme_res.get("creep") is not None:
            keys.append("care_creep_2024")
            keys.append("prottrans_2022")

    keys.extend(["molstar_2021", "pdbekb_2022", "nightingale_2023"])

    # Deduplicate preserving order
    seen: set[str] = set()
    ordered: list[dict[str, str]] = []
    for k in keys:
        if k not in seen and k in METHOD_REFERENCES:
            seen.add(k)
            ordered.append(dict(METHOD_REFERENCES[k]))
    return ordered


def _esc_html(text: str) -> str:
    return (
        str(text)
        .replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def format_references_markdown(refs: list[dict[str, Any]]) -> str:
    """Format a list of references as grouped Markdown bullets with clickable DOI links."""
    by_cat: dict[str, list[dict[str, Any]]] = {}
    for ref in refs:
        by_cat.setdefault(ref["category"], []).append(ref)

    lines: list[str] = []
    for cat, items in by_cat.items():
        lines.append(f"### {cat}")
        for r in items:
            doi_part = f" DOI: [{r['doi']}]({r['url']})" if r.get("doi") else (
                f" [{r['url']}]({r['url']})" if r.get("url") else ""
            )
            lines.append(
                f"- **{r['method']}** — {r['authors']} ({r['year']}). *{r['title']}*. {r['venue']}.{doi_part}"
            )
        lines.append("")
    return "\n".join(lines).strip()


def format_references_html(refs: list[dict[str, Any]]) -> str:
    """Render a compact, grouped HTML list of references with external DOI links."""
    by_cat: dict[str, list[dict[str, Any]]] = {}
    for ref in refs:
        by_cat.setdefault(ref["category"], []).append(ref)

    blocks: list[str] = []
    for cat, items in by_cat.items():
        li_parts: list[str] = []
        for r in items:
            if r.get("doi"):
                link = (
                    f' <a href="{_esc_html(r["url"])}" target="_blank" rel="noopener noreferrer">'
                    f'doi:{_esc_html(r["doi"])}</a>'
                )
            elif r.get("url"):
                link = (
                    f' <a href="{_esc_html(r["url"])}" target="_blank" rel="noopener noreferrer">'
                    f'{_esc_html(r["url"])}</a>'
                )
            else:
                link = ""
            li_parts.append(
                f"<li><strong>{_esc_html(r['method'])}</strong> — "
                f"{_esc_html(r['authors'])} ({_esc_html(r['year'])}). "
                f"<em>{_esc_html(r['title'])}</em>. {_esc_html(r['venue'])}.{link}</li>"
            )
        blocks.append(
            f'<div class="ppc-ref-group"><h4>{_esc_html(cat)}</h4><ul>{"".join(li_parts)}</ul></div>'
        )
    return "".join(blocks)
