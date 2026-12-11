# protein-pair-compare

[![CI](https://github.com/KarelBerka/protein-pair-compare/actions/workflows/ci.yml/badge.svg)](https://github.com/KarelBerka/protein-pair-compare/actions/workflows/ci.yml)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/KarelBerka/protein-pair-compare/blob/main/Protein_Pair_Comparison_Sequence_Structure_pLM.ipynb)
[![Live Web App](https://img.shields.io/badge/Live_Web_App-GitHub_Pages-2563eb)](https://karelberka.github.io/protein-pair-compare/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Pairwise protein comparison across Sequence, 3D Structure, and Protein Language Model (ESM-2) embeddings**, with an interactive **PDBe-KB (ProtVista / Nightingale)-style** sequence & feature viewer synchronized bi-directionally with **PDBe Mol\***.

Accepts any **UniProt Accession** (AlphaFold DB), **RCSB PDB ID + chain** (`1MBN:A`), or **local `.pdb`/`.cif` file**.

![Unified PDBe Mol* and PDBe-KB Sequence Viewer Preview](docs/preview_report.png)

## Features

1. **Sequence Similarity (`BLOSUM62`):**
   - Vectorized `BLOSUM62` substitution matrices, global Needleman–Wunsch & local Smith–Waterman alignments (`Bio.Align.PairwiseAligner`), and centered 11-AA sliding identity profiles.
   - **Opt-in allergenicity screening (`--allergen`):** symmetric FAO/WHO / Codex Alimentarius 80-AA sliding-window check ($\ge 35\,\%$, gap-inclusive denominator) and maximal exact identical peptide matches ($\ge 6$ AA / $\ge 8$ AA).
2. **3D Structural Similarity & Surface Annotations (`TM-align` + DSSP + RSA):**
   - Rigid 3D superposition (`tmtools`), `TM-score` (normalized to both chains), Kabsch `RMSD`, and C$\alpha$ proximity profiles.
   - Pure-NumPy Kabsch–Sander backbone H-bond secondary structure (`H`, `G`, `E`, `C`) and Shrake–Rupley Relative Solvent Accessibility (`RSA %`, Tien et al., 2013 MaxASA).
   - Generic region-of-interest RMSD & highlighting (`--regions`, alias `--epitopes`, with custom `--regions-label`).
3. **Optional Protein Language Model Layer (`ESM-2` + EBA Z-Score):**
   - Per-residue `ESM-2` embeddings with automatic overlapping sliding windows for proteins $> 1022$ AA and in-memory embedding caching.
   - Signal-enhanced **EBA Z-score** matrix (Pantolini et al., *Bioinformatics* 2024), vectorized anti-diagonal Smith–Waterman local alignment, and Top-5 shared motif ranking (including 3D distance and surface RSA %).
   - Runs cleanly **without PyTorch** via `--no-plm` / `run_plm=False`.
4. **Interactive Visualizations & Publication Exports:**
   - **Unified HTML report (`report_pdbe_kb_molstar.html`):** PDBe Mol\* 3D superposition bi-directionally synchronized with the PDBe-KB sequence & feature viewer (hover/click in sequence focuses 3D; click in 3D pins residue in sequence; SVG export).
   - **Standalone sequence widget (`sequence_viewer_pdbe_kb.html`):** zero-CDN self-contained HTML/SVG/JS viewer (also rendered inline in Colab/Jupyter).
   - Lightweight full-atom `py3Dmol` helper for Colab/Jupyter and 300-DPI Matplotlib figures (`comparison_matrices.png`, `comparison_1d_profile.png`, `batch_similarity_map.png`).

---

## Installation

Core installation is lightweight (**no PyTorch required** — sequence, 3D TM-align, DSSP, RSA, plots, and synchronized PDBe-KB + Mol\* reports work out of the box):

```bash
# Lightweight core (Sequence + 3D + Reports, without PyTorch)
pip install "git+https://github.com/KarelBerka/protein-pair-compare.git"

# With ESM-2 protein language model support (PyTorch + HuggingFace Transformers)
pip install "protein-pair-compare[plm] @ git+https://github.com/KarelBerka/protein-pair-compare.git"

# Everything including py3Dmol for Jupyter/Colab
pip install "protein-pair-compare[all] @ git+https://github.com/KarelBerka/protein-pair-compare.git"
```

For Google Colab, click the **Open in Colab** badge above (the notebook installs `[colab]`, keeping Colab's preinstalled CUDA PyTorch intact).

### Static Web App (GitHub Pages / Local)
A 100% client-side static web application also lives in [`web/`](./web/) (Vite + TypeScript + `3Dmol.js` + `@huggingface/transformers`), running sequence alignment, pure-TS `TM-align`, and in-browser `ESM-2` ONNX inference with no backend server:

- **Live Web App:** [https://karelberka.github.io/protein-pair-compare/](https://karelberka.github.io/protein-pair-compare/) (deployed via [`.github/workflows/deploy-pages.yml`](./.github/workflows/deploy-pages.yml))
- **Local dev / build:**
```bash
cd web
npm ci
npm run dev      # local development server
npm run build    # production static bundle in web/dist/
```

---

## Usage

### Command-Line Interface (`protein-pair-compare`)

```bash
# Fast Sequence + 3D comparison (no PyTorch needed) — twilight-zone globins
protein-pair-compare compare P02144 P68871 \
  --no-plm \
  --regions "44-46,65-69,93-100" \
  --regions-label "Heme pocket" \
  --out results/myoglobin_vs_hbb

# Full 3-layer comparison (Sequence + 3D + ESM-2) with opt-in FAO/WHO allergenicity rules
protein-pair-compare compare P02754 C6SY43 \
  --allergen \
  --regions "8-14,18-20,43-47,55-70,124-128,151-162" \
  --regions-label "IgE Epitopes" \
  --json \
  --out results/bos_d5_vs_soy

# Batch 1-vs-N screening (optional per-pair Mol* HTML reports via --save-reports)
protein-pair-compare batch P02144 P68871,P69905,P02042,P02185 \
  --no-plm \
  --save-reports \
  --out results/globin_panel
```

### Python API

```python
from protein_pair_compare import compare_proteins, batch_compare

result = compare_proteins(
    "P02144",
    "P68871",
    label_a="Human myoglobin",
    label_b="Human hemoglobin subunit beta",
    highlight_regions_a="44-46,65-69,93-100",
    regions_label="Heme pocket",
    run_plm=True,                  # Set False to skip ESM-2 / PyTorch
    include_allergenicity=False,   # Set True to enable FAO/WHO 80-AA & exact peptide rules
)

print(result.summary_df())
print(result.interpretation())
result.save_outputs("results/myoglobin_vs_hbb", save_json=True)
```

---

## Generated Outputs

| File | Description |
| :--- | :--- |
| `report_pdbe_kb_molstar.html` | Unified interactive **PDBe Mol\* + PDBe-KB** bi-directionally synchronized HTML report |
| `sequence_viewer_pdbe_kb.html` | Self-contained offline **PDBe-KB (ProtVista/Nightingale)-style** sequence & feature viewer (with SVG export) |
| `metrics_summary.csv` / `summary.json` | Summary metrics across all enabled layers |
| `per_residue_profile.csv` | Full per-residue metrics along reference Protein A (SS, RSA %, pLDDT, BLOSUM62, 3D distance, EBA Z) |
| `candidate_motifs.csv` | Top-5 shared pLM motifs with EBA Z-score, 3D distance, sequence identity, and mean RSA % (when pLM enabled) |
| `comparison_matrices.png` & `comparison_1d_profile.png` | Publication-ready 300-DPI Matplotlib figures |
| `batch_comparison.csv` & `batch_similarity_map.png` | Batch `1 vs. N` screening table and similarity landscape plot |

---

## Development & Testing

```bash
pip install -e ".[dev]"
ruff check src tests
pytest -v -m "not network"
```

## Method References
- **Zhang, Y. & Skolnick, J. (2005):** TM-align: a protein structure alignment algorithm based on the TM-score. *Nucleic Acids Research*, 33(7), 2302–2309.
- **Lin, Z. et al. (2023):** Evolutionary-scale prediction of atomic-level protein structure with a language model (ESM-2). *Science*, 379(6637), 1123–1130.
- **Pantolini, L. et al. (2024):** Embedding-based alignment: combining protein language models with dynamic programming alignment to detect structural similarities in the twilight-zone (EBA). *Bioinformatics*, 40(1), btad786.
- **Kabsch, W. & Sander, C. (1983):** Dictionary of protein secondary structure (DSSP). *Biopolymers*, 22(12), 2577–2637.
- **Tien, M. Z. et al. (2013):** Maximum allowed solvent accessibilities of residues in proteins. *PLoS ONE*, 8(11), e80635.
- **FAO/WHO (2001) & Codex Alimentarius (2003):** Evaluation of allergenicity of genetically modified foods (opt-in `--allergen` mode).
