# protein-pair-compare

[![CI](https://github.com/KarelBerka/protein-pair-compare/actions/workflows/ci.yml/badge.svg)](https://github.com/KarelBerka/protein-pair-compare/actions/workflows/ci.yml)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/KarelBerka/protein-pair-compare/blob/main/Protein_Pair_Comparison_Sequence_Structure_pLM.ipynb)
[![Live Web App](https://img.shields.io/badge/Live_Web_App-GitHub_Pages-2563eb)](https://karelberka.github.io/protein-pair-compare/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Pairwise protein comparison across Sequence, 3D Structure, Multi-Backbone pLM + Zero-Shot ΔLLR (`ESM-2`, `ESM-C`, `ProstT5`), and Opt-in Enzyme / CREEP Catalytic Similarity**, with an interactive **PDBe-KB (ProtVista / Nightingale)-style** sequence & feature viewer synchronized bi-directionally with **PDBe Mol\***.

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
3. **Optional Protein Language Model & Zero-Shot Layer (`ESM-2` / `ESM-C` / `ProstT5` + EBA Z-Score + ΔLLR):**
   - Multi-backbone support via friendly aliases (`esm2-35m`, `esm2-150m`, `esm2-650m`, `esmc-300m`, `esmc-600m`, `prostt5`) or any HuggingFace repo ID, with automatic overlapping windowing for long proteins and in-memory caching.
   - Signal-enhanced **EBA Z-score** matrix (Pantolini et al., *Bioinformatics* 2024), vectorized anti-diagonal Smith–Waterman local alignment, and Top-5 shared motif ranking (including 3D distance and surface RSA %).
   - **Zero-shot substitution impact ($\Delta\text{LLR}$) & Shannon site entropy** for masked language models (`ESM-2`, `ESM-C`): `wt-marginal` (default, single forward pass alongside embeddings) and `masked-marginal` (batched Meier et al., 2021), exported to `disruptive_substitutions.csv`, plotted as a diverging PDBe-KB track, and mapped onto 3D via **`Color by ΔLLR`** in PDBe Mol\*.
   - Runs cleanly **without PyTorch** via `--no-plm` / `run_plm=False`.
4. **Opt-in Enzyme & Catalytic Similarity Layer (`--enzyme` / `--enzyme-creep`):**
   - `--enzyme` (lightweight, works even with `--no-plm`): UniProt **EC hierarchy** match depth (`L0`–`L4`), shared **Rhea** reaction IDs, automatic UniProt **Active site** 3D RMSD & catalytic residue conservation, plus clickable **Active Sites (UniProt)** tracks in PDBe-KB & Mol\*.
   - `--enzyme-creep` (implies `--enzyme`): Frances Arnold lab's pretrained **CREEP** contrastive reaction-enzyme encoder (`jsunn-y/CARE_pretrained`, Yang, Yue & Arnold, NeurIPS 2024) computing 256-dim reaction-aligned cosine similarity directly from sequence.
5. **Interactive Visualizations & Publication Exports:**
   - **Unified HTML report (`report_pdbe_kb_molstar.html`):** PDBe Mol\* 3D superposition bi-directionally synchronized with the PDBe-KB sequence & feature viewer (hover/click sync, **`Color by ΔLLR`** 3D mode, **Focus Active Sites**, SVG export).
   - **Standalone sequence widget (`sequence_viewer_pdbe_kb.html`):** zero-CDN self-contained HTML/SVG/JS viewer (also rendered inline in Colab/Jupyter).
   - Lightweight full-atom `py3Dmol` helper for Colab/Jupyter and 300-DPI Matplotlib figures (`comparison_matrices.png`, `comparison_1d_profile.png` with 4th $\Delta\text{LLR}$ panel, `batch_similarity_map.png`).

---

## Installation

Core installation is lightweight (**no PyTorch required** — sequence, 3D TM-align, DSSP, RSA, plots, and synchronized PDBe-KB + Mol\* reports work out of the box):

```bash
# Lightweight core (Sequence + 3D + Reports, without PyTorch)
pip install "git+https://github.com/KarelBerka/protein-pair-compare.git"

# With multi-backbone pLM, zero-shot ΔLLR, ProstT5 & CREEP support (PyTorch + Transformers + SentencePiece)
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

# Full 3-layer comparison with ESM-C + masked-marginal zero-shot ΔLLR + opt-in FAO/WHO allergenicity
protein-pair-compare compare P02754 C6SY43 \
  --plm-model esmc-300m \
  --zs-mode masked-marginal \
  --allergen \
  --regions "8-14,18-20,43-47,55-70,124-128,151-162" \
  --regions-label "IgE Epitopes" \
  --json \
  --out results/bos_d5_vs_soy

# Enzyme catalytic comparison (UniProt EC/Rhea + active-site 3D RMSD; add --enzyme-creep for Arnold lab CREEP)
protein-pair-compare compare P00760 P00766 \
  --no-plm \
  --enzyme \
  --out results/trypsin_vs_chymotrypsin

# Structure-aware ProstT5 pLM comparison (3Di-trained embeddings, no MLM logits)
protein-pair-compare compare P02144 P68871 \
  --plm-model prostt5 \
  --out results/myoglobin_vs_hbb_prostt5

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
    run_plm=True,                  # Set False to skip pLM / PyTorch
    plm_model="esm2-150m",         # Aliases: esm2-35m, esm2-150m, esm2-650m, esmc-300m, esmc-600m, prostt5
    zs_mode="wt-marginal",         # "wt-marginal" | "masked-marginal" | "off"
    include_allergenicity=False,   # Set True for FAO/WHO 80-AA & exact peptide rules
    include_enzyme=False,          # Set True for UniProt EC, Rhea & active-site 3D RMSD
    run_creep=False,               # Set True for Arnold lab CREEP enzyme-reaction cosine
)

print(result.summary_df())
print(result.disruptive_substitutions_df())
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
| `per_residue_profile.csv` | Full per-residue metrics along reference Protein A (SS, RSA %, pLDDT, BLOSUM62, 3D distance, EBA Z, $\Delta\text{LLR}$, entropy, active sites) |
| `candidate_motifs.csv` | Top-5 shared pLM motifs with EBA Z-score, 3D distance, sequence identity, and mean RSA % (when pLM enabled) |
| `disruptive_substitutions.csv` | Top-10 most disruptive zero-shot substitutions ranked by $\Delta\text{LLR}$ with site entropy, 3D distance, and RSA % (when MLM zero-shot enabled) |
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
- **Meier, J. et al. (2021):** Language models enable zero-shot prediction of the effects of mutations on protein function. *NeurIPS*, 34, 29287–29303.
- **EvolutionaryScale (2024):** ESM Cambrian (ESM-C): Revealing the mysteries of proteins with unsupervised learning.
- **Heinzinger, M. et al. (2024):** Bilingual language model for protein sequence and structure (ProstT5). *NAR Genomics and Bioinformatics*, 6(4), lqae150.
- **Yang, J., Yue, J., & Arnold, F. H. (2024):** CARE: A benchmark suite for the classification and retrieval of enzymes (CREEP). *NeurIPS 2024* (Datasets & Benchmarks).
- **Pantolini, L. et al. (2024):** Embedding-based alignment: combining protein language models with dynamic programming alignment to detect structural similarities in the twilight-zone (EBA). *Bioinformatics*, 40(1), btad786.
- **Kabsch, W. & Sander, C. (1983):** Dictionary of protein secondary structure (DSSP). *Biopolymers*, 22(12), 2577–2637.
- **Tien, M. Z. et al. (2013):** Maximum allowed solvent accessibilities of residues in proteins. *PLoS ONE*, 8(11), e80635.
- **FAO/WHO (2001) & Codex Alimentarius (2003):** Evaluation of allergenicity of genetically modified foods (opt-in `--allergen` mode).
