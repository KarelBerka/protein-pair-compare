# protein-pair-compare: Pairwise Protein Comparison Across Sequence, 3D Structure, and pLM Embeddings

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/KarelBerka/protein-pair-compare/blob/main/Protein_Pair_Comparison_Sequence_Structure_pLM.ipynb)
[![Live Web App](https://img.shields.io/badge/Live_Web_App-GitHub_Pages-2563eb)](https://karelberka.github.io/protein-pair-compare/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

A self-contained Google Colab / Jupyter notebook for comparing any pair of proteins (**UniProt ID** via AlphaFold DB, **RCSB PDB ID + chain**, or custom `.pdb`/`.cif` upload) across three complementary analytical layers, paired with an interactive **PDBe-KB (ProtVista / Nightingale)-style** sequence & feature track viewer and full-atom 3D superposition.

## Analytical Layers

1. **Sequence Similarity (`BLOSUM62` + FAO/WHO Allergenicity Rules):**
   - Global and local pairwise alignment (`Bio.Align.PairwiseAligner`).
   - Symmetric sliding 80-AA window identity ($\ge 35\,\%$, gap-inclusive denominator per Codex Alimentarius) in both directions (`A → B` and `B → A`).
   - Exhaustive search for maximal exact identical peptide matches ($\ge 6$ AA and $\ge 8$ AA).
2. **3D Structural Similarity & Surface Annotations (`TM-align` + DSSP + RSA):**
   - Rigid 3D superposition (`tmtools`), `TM-score` (normalized to both chains), Kabsch `RMSD`, and pairwise C$\alpha$ proximity matrix.
   - Pure-NumPy Kabsch–Sander backbone H-bond secondary structure assignment (`H`, `G`, `E`, `C`).
   - Relative Solvent Accessibility (`RSA %`) on the mature chain via `Bio.PDB.SASA.ShrakeRupley` (Tien et al., 2013 MaxASA), plus epitope-region 3D RMSD.
3. **Protein Language Model Similarity (`ESM-2` + EBA Z-Score):**
   - Per-residue embeddings from `ESM-2` (automatically supports proteins $> 1022$ AA via overlapping sliding windows with triangular center weighting and embedding caching).
   - Signal-enhanced **EBA Z-score** matrix (Pantolini et al., *Bioinformatics* 2024), vectorized anti-diagonal Smith–Waterman local alignment (*pLM-BLAST* principle), and Top-5 shared candidate motif ranking (including mean 3D distance and surface RSA %).
4. **Interactive PDBe-KB-Style Sequence & Feature Viewer:**
   - Self-contained HTML/SVG/JS widget (`sequence_viewer_pdbe_kb.html`, zero external CDN dependencies) styled after PDBe-KB ProtVista / Nightingale.
   - Features an interactive overview navigation minimap, scroll/brush zoom, paired Protein B sequence track switchable across `TM-align (3D)`, `pLM (ESM-2 EBA)`, `Sequence (global)`, and `Sequence (local SW)`, collapsible feature categories, cross-layer consensus heatmap (`Seq` / `3D` / `pLM`), synchronized crosshair & residue pin inspector, residue/motif search, and SVG export.

## Quickstart

### 1. Google Colab (Recommended)
Click the **Open in Colab** badge above (or upload `Protein_Pair_Comparison_Sequence_Structure_pLM.ipynb` to [Google Colab](https://colab.research.google.com/)). Enabling a **T4 GPU** runtime speeds up ESM-2 inference, though CPU execution also works reliably.

### 2. Local Jupyter Execution
```bash
python -m venv .venv
# Linux/macOS: source .venv/bin/activate
# Windows:     .venv\Scripts\activate
pip install -r requirements.txt
jupyter notebook Protein_Pair_Comparison_Sequence_Structure_pLM.ipynb
```

### 3. Static Web App (GitHub Pages / Local)
A 100% client-side static web application lives in [`web/`](./web/) (Vite + TypeScript + `3Dmol.js` + `@huggingface/transformers`), running sequence alignment (`BLOSUM62` / FAO-WHO), pure-TS `TM-align` 3D superposition, and in-browser `ESM-2` ONNX inference directly in the browser with no backend server:

- **GitHub Pages:** [https://karelberka.github.io/protein-pair-compare/](https://karelberka.github.io/protein-pair-compare/) (automatically built and deployed from `web/` via [`.github/workflows/deploy-pages.yml`](./.github/workflows/deploy-pages.yml)).
- **Local dev / build:**
```bash
cd web
npm ci
npm run dev      # local development server
npm run build    # production static bundle in web/dist/
```

## Outputs
- `metrics_summary.csv` — three-layer comparative summary table and epitope statistics
- `candidate_motifs.csv` — Top-5 candidate shared pLM motifs (with 3D distance, sequence identity, and mean RSA %)
- `per_residue_profile.csv` — full per-residue table along reference Protein A across all metrics
- `sequence_viewer_pdbe_kb.html` — standalone interactive PDBe-KB-style sequence & feature viewer (with built-in SVG export)
- `comparison_3_matrices.png` & `comparison_1d_profile.png` — publication-ready 300-DPI figures
- Interactive full-atom 3D structural overlay in `py3Dmol` (with optional molecular surface, epitope sidechains, and Top-1 pLM motif)
- `batch_comparison.csv` & `batch_similarity_map.png` — optional `1 vs. N` batch screening mode

## Method References
- **FAO/WHO (2001) & Codex Alimentarius (2003):** Evaluation of allergenicity of genetically modified foods (80-AA $\ge 35\,\%$ & exact peptide criteria).
- **Zhang, Y. & Skolnick, J. (2005):** TM-align: a protein structure alignment algorithm based on the TM-score. *Nucleic Acids Research*, 33(7), 2302–2309.
- **Lin, Z. et al. (2023):** Evolutionary-scale prediction of atomic-level protein structure with a language model (ESM-2). *Science*, 379(6637), 1123–1130.
- **Pantolini, L. et al. (2024):** Embedding-based alignment: combining protein language models with dynamic programming alignment to detect structural similarities in the twilight-zone (EBA). *Bioinformatics*, 40(1), btad786.
- **Kabsch, W. & Sander, C. (1983):** Dictionary of protein secondary structure (DSSP). *Biopolymers*, 22(12), 2577–2637.
- **Tien, M. Z. et al. (2013):** Maximum allowed solvent accessibilities of residues in proteins. *PLoS ONE*, 8(11), e80635.
