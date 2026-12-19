# protein-pair-compare

[![CI](https://github.com/KarelBerka/protein-pair-compare/actions/workflows/ci.yml/badge.svg)](https://github.com/KarelBerka/protein-pair-compare/actions/workflows/ci.yml)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/KarelBerka/protein-pair-compare/blob/main/Protein_Pair_Comparison_Sequence_Structure_pLM.ipynb)
[![Live Web App](https://img.shields.io/badge/Live_Web_App-GitHub_Pages-2563eb)](https://karelberka.github.io/protein-pair-compare/)
[![Status: Beta](https://img.shields.io/badge/Status-Beta-amber)](./CHANGELOG.md)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Pairwise protein comparison across Sequence, 3D Structure (`TM-align`), Zero-Parameter `0p` C$\alpha$ Alignment + SCOPe40 SVA/CRC, Conformal Protein Retrieval (`CPR`), Multi-Backbone pLM + Zero-Shot $\Delta\text{LLR}$ (`ESM-2`, `ESM-C`, `ProstT5`), Opt-in 3D Inverse Folding (`ESM-IF1`), and Enzyme / `CREEP` Catalytic Similarity**, with an interactive **PDBe-KB (ProtVista / Nightingale)-style** sequence & feature viewer synchronized bi-directionally with **PDBe Mol\***.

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
3. **Zero-Parameter `0p` C$\alpha$ Alignment & Conformal Statistical Calibration (`--zerop` / `--conformal`, Doudna lab — pure NumPy, no PyTorch!):**
   - **`0p` (`--zerop`, Boger & Doudna, *bioRxiv* 2026):** training-free 55D C$\alpha$-only `ca_reflect` biophysical descriptors standardized against an analytical 3D Gaussian-polymer null, Gotoh affine-gap Smith–Waterman with reverse-query decoy subtraction, 3D rescoring (`swrev3d`, C$\alpha$ `LDDT`, `TM-path`), shipped MIT-licensed SCOPe40 **Simplified Venn–Abers (SVA)** calibrated probabilities for **Fold**, **Superfamily**, and **Family**, plus certified Stage-2 **Conformal Risk Control (`CRC`)** thresholds. Configurable `--zerop-aa-weight` (`1.4` primary or `0.0` pure C$\alpha$ geometry).
   - **Conformal Protein Retrieval (`--conformal`, Boger et al. & Doudna, *Nature Communications* 2025):** distribution-free **Venn–Abers** probability intervals `[p0, p1]`, split conformal `p-value`, Conformal Risk Control (FNR), and Learn-Then-Test (FDR) hit thresholds on `tm_max`, `plm_mean_eba`, or `seq_identity` using built-in priors or a custom calibration CSV (`--conformal-cal`).
   - Both `0p` C$\alpha$ and Conformal calibration also run 100% client-side in TypeScript inside the **Live Web App**!
4. **Optional Protein Language Model, Zero-Shot & 3D Inverse Folding (`ESM-2` / `ESM-C` / `ProstT5` + `ESM-IF1`):**
   - Multi-backbone support via friendly aliases (`esm2-35m`, `esm2-150m`, `esm2-650m`, `esmc-300m`, `esmc-600m`, `prostt5`) or any HuggingFace repo ID, with automatic overlapping windowing for long proteins and in-memory caching.
   - Signal-enhanced **EBA Z-score** matrix (Pantolini et al., *Bioinformatics* 2024), vectorized anti-diagonal Smith–Waterman local alignment, and Top-5 shared motif ranking (including 3D distance and surface RSA %).
   - **Zero-shot substitution impact ($\Delta\text{LLR}$) & Shannon site entropy** for masked language models (`ESM-2`, `ESM-C`): `wt-marginal` (default, single forward pass alongside embeddings) and `masked-marginal` (batched Meier et al., 2021), exported to `disruptive_substitutions.csv`, plotted as a diverging PDBe-KB track, and mapped onto 3D via **`Color by ΔLLR`** in PDBe Mol\*.
   - **Opt-in 3D Backbone Inverse Folding (`--esm-if1`, `[inverse-folding]` extra):** Meta's **ESM-IF1** GVP-Transformer (`esm_if1_gvp4_t16_142M_UR50`, Hsu et al., ICML 2022; Skopintsev et al. & Doudna, *Science* 2026) computing bidirectional 3D backbone cross-threading (`ΔLL B→A` & `A→B`), 512-dim structural encoder cosine, per-residue 3D $\Delta\text{LLR}_{\text{IF1}}$, `esm_if1_substitutions.csv`, PDBe-KB **ESM-IF1 ΔLLR** track, and **`Color by ESM-IF1`** 3D mode in PDBe Mol\*.
   - Core + `0p` + Conformal + `--enzyme` all run cleanly **without PyTorch** via `--no-plm` / `run_plm=False`.
5. **Opt-in Enzyme & Catalytic Similarity Layer (`--enzyme` / `--enzyme-creep`):**
   - `--enzyme` (lightweight, works even with `--no-plm`): UniProt **EC hierarchy** match depth (`L0`–`L4`), shared **Rhea** reaction IDs, automatic UniProt **Active site** 3D RMSD & catalytic residue conservation, plus clickable **Active Sites (UniProt)** tracks in PDBe-KB & Mol\*.
   - `--enzyme-creep` (implies `--enzyme`): Frances Arnold lab's pretrained **CREEP** contrastive reaction-enzyme encoder (`jsunn-y/CARE_pretrained`, Yang, Yue & Arnold, NeurIPS 2024) computing 256-dim reaction-aligned cosine similarity directly from sequence.
6. **Interactive Visualizations & Publication Exports (Threshold-Colored, Both Protein A & B Axes):**
   - **Unified HTML report (`report_pdbe_kb_molstar.html`):** PDBe Mol\* 3D superposition bi-directionally synchronized with threshold-colored PDBe-KB sequence & feature viewers along **both Protein A and Protein B** (hover/click sync, **`Color by ΔLLR`**, **`Color by ESM-IF1`**, **0p Cα descriptor cosine** track, **Focus Active Sites**, SVG export).
   - **Standalone sequence widget (`sequence_viewer_pdbe_kb.html`):** zero-CDN self-contained HTML/SVG/JS viewer supporting `reference="A"` or `reference="B"` (also rendered inline in Colab/Jupyter).
   - Lightweight full-atom `py3Dmol` helper for Colab/Jupyter and 300-DPI Matplotlib figures (`comparison_matrices.png`, threshold-colored `comparison_1d_profile.png` & `comparison_1d_profile_B.png`, `batch_similarity_map.png`).

---

## Motivation & Comparison with Existing Tools

Evaluating *why* two proteins share (or lack) biological cross-reactivity, catalysis, or structural homology typically forces researchers to juggle separate web servers and incompatible coordinate files. **protein-pair-compare** integrates sequence, 3D geometry, biophysics-based `0p` Cα alignment, statistical calibration, protein language models, and enzyme annotations into a single reproducible pairwise workflow — with a zero-install browser version alongside a full Python package.

| Tool | Focus | Pairwise Seq + 3D + pLM + Active Site | Client-side Web App | Conformal / SVA Calibration |
| :--- | :--- | :---: | :---: | :---: |
| **Foldseek / US-align** | Ultra-fast 3D database search & alignment | 3D only | Server-side | E-value / TM-score |
| **PDBeFold / PyMOL / Mol\*** | Structure alignment & visualization | Visualization / 3D | Viewer only | No |
| **AllerCatPro** | Allergenicity risk screening | Allergen rules + 3D | Server-side | Rule-based |
| **CLEAN / CARE (CREEP)** | Enzyme EC classification & retrieval | Sequence / EC only | CLI / Python | No |
| **protein-pair-compare** | Integrated pairwise diagnostic report | Yes (unified report + plots) | Yes (100% browser) | Yes (`0p` SCOPe40 SVA + CPR) |

This standalone repository exists rather than a PR to a single upstream tool because it orchestrates seven distinct, loosely coupled analytical layers across two delivery targets (Python CLI/API + static client-side Web App).

## Scientific Scope, Testable Claims & Python vs. Web Matrix

**Testable claims (falsifiable via [`benchmarks/`](./benchmarks/README.md)):**
1. On structural homologs below 30% sequence identity (`twilight_homologs` in `benchmarks/pairs.json`), `tm_max` (`TM-align`) and `0p` `swrev3d` correctly identify conserved folds (`tm_max ≥ 0.50`, separating them from `non_homologs` `< 0.45`).
2. Given identical input similarity scores, the Python and TypeScript implementations of Conformal Protein Retrieval (`CPR`) produce identical calibrated probabilities (`max |Δp_calibrated| < 1e-6`).
3. On the bundled `aa_weight=1.4` SCOPe40 SVA calibration, the compact 73-knot web table stays within `|ΔP(Fold)| < 0.01` of the full CSV table.

| Capability | Python Package / CLI / Colab | Static Web App (`web/`) |
| :--- | :---: | :---: |
| `BLOSUM62` NW/SW & FAO/WHO 80-AA / k-mer | Yes | Yes |
| `TM-align` 3D superposition | C++ `tmtools` | Pure-TS heuristic |
| `0p` Cα alignment + SCOPe40 SVA | `aa_weight=1.4` & `0.0` (full CSV) | `aa_weight=1.4` (73-knot table) |
| Conformal calibration (`CPR`) | Empirical CSV or illustrative prior | Empirical CSV upload or illustrative prior |
| pLM backbones | `ESM-2`, `ESM-C` (pinned), `ProstT5` | `ESM-2` ONNX (`8M`, `35M`, `150M`) |
| Long sequences (`>1022 AA`) | Overlapping windowing | **Truncated to first 1022 AA** |
| Zero-shot `ΔLLR` & `ESM-IF1` | Yes | No |
| Enzyme EC/Rhea & active-site RMSD | Yes (+ optional `CREEP`) | Yes (UniProt metadata only) |
| Batch `1 vs. N` screening | Yes | No |

## Limitations, Failure Modes & Unsupported Uses

- **Non-empirical default CPR prior:** Unless you supply an empirical calibration CSV (`--conformal-cal` in CLI or file upload in the web app), CPR reports `is_empirical=False` using an *illustrative parametric sigmoid prior* (`n=400`). Do **not** cite built-in CPR outputs as finite-sample distribution-free guarantees; use `0p` SCOPe40 SVA or a domain-specific empirical CSV instead.
- **Browser pLM constraints:** Sequences longer than `1022 AA` are truncated in the web worker, and `Xenova/esm2_t6_8M_UR50D` exposes 33-dim MLM `logits_profile` rather than hidden representations (`last_hidden_state`). Both limitations trigger an explicit warning banner in the UI.
- **Pure-TS `TM-align` parity:** The browser uses a pure-TypeScript fragment-seeded Kabsch/DP alignment rather than C++ `tmtools`. Consult the automated report in [`benchmarks/`](./benchmarks/README.md) for measured MAE and worst-case deviations.
- **Disordered / multidomain / NMR inputs:** Pairwise rigid superposition degrades on intrinsically disordered regions (low AlphaFold `pLDDT < 50`), hinge-motion multidomain proteins, and multi-model NMR ensembles (only the first model is parsed).
- **Clinical & regulatory scope:** This tool is an exploratory research utility. FAO/WHO rules, `ΔLLR`, and `0p`/CPR probabilities do **not** replace clinical IgE testing, allergenicity assessment by regulatory bodies, or experimental enzymology.
- **External API dependency:** Automatic fetching requires live HTTPS access to UniProt, AlphaFold DB, RCSB PDB, and Hugging Face (local `.pdb`/`.cif` files bypass fetching).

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

# Optional 3D backbone inverse folding (ESM-IF1: fair-esm + torch-geometric + biotite)
pip install "protein-pair-compare[inverse-folding] @ git+https://github.com/KarelBerka/protein-pair-compare.git"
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
# Fast Sequence + 3D + 0p C-alpha + Conformal calibration (no PyTorch needed!) — twilight-zone globins
protein-pair-compare compare P02144 P68871 \
  --no-plm \
  --zerop \
  --conformal \
  --regions "44-46,65-69,93-100" \
  --regions-label "Heme pocket" \
  --out results/myoglobin_vs_hbb

# Pure C-alpha geometry 0p (aa_weight=0.0) + Enzyme catalytic comparison + custom conformal CSV
protein-pair-compare compare P00760 P00766 \
  --no-plm \
  --zerop --zerop-aa-weight 0.0 \
  --conformal --conformal-alpha 0.10 \
  --enzyme \
  --out results/trypsin_vs_chymotrypsin

# 3D Backbone Inverse Folding (ESM-IF1) cross-threading & destabilizing substitutions (requires [inverse-folding])
protein-pair-compare compare P00760 P00766 \
  --no-plm \
  --zerop \
  --esm-if1 \
  --out results/trypsin_vs_chymotrypsin_if1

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
    run_zerop=True,                # Pure-NumPy 0p C-alpha alignment + SCOPe40 SVA/CRC
    zerop_aa_weight=1.4,           # 1.4 (primary) or 0.0 (pure C-alpha geometry)
    include_conformal=True,        # Pure-NumPy Venn-Abers [p0, p1], p-value & FNR/FDR
    conformal_metric="tm_max",     # "tm_max" | "plm_mean_eba" | "seq_identity"
    conformal_alpha=0.10,
    run_esm_if1=False,             # Set True for 3D backbone inverse folding ([inverse-folding])
    include_allergenicity=False,   # Set True for FAO/WHO 80-AA & exact peptide rules
    include_enzyme=False,          # Set True for UniProt EC, Rhea & active-site 3D RMSD
    run_creep=False,               # Set True for Arnold lab CREEP enzyme-reaction cosine
)

print(result.summary_df())
print(result.disruptive_substitutions_df())
print(result.destabilizing_substitutions_df())  # when run_esm_if1=True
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
| `per_residue_profile.csv` & `per_residue_profile_B.csv` | Full per-residue metrics along Protein A and symmetrically along Protein B (SS, RSA %, pLDDT, BLOSUM62, 3D distance, 0p Cα cosine, EBA Z, $\Delta\text{LLR}$, active sites) |
| `candidate_motifs.csv` | Top-5 shared pLM motifs with EBA Z-score, 3D distance, sequence identity, and mean RSA % (when pLM enabled) |
| `disruptive_substitutions.csv` | Top-10 most disruptive zero-shot substitutions ranked by $\Delta\text{LLR}$ with site entropy, 3D distance, and RSA % (when MLM zero-shot enabled) |
| `esm_if1_substitutions.csv` | Top-10 most structurally destabilizing substitutions ranked by 3D backbone-conditioned `ESM-IF1 ΔLLR` (when `--esm-if1` enabled) |
| `comparison_matrices.png`, `comparison_1d_profile.png` & `comparison_1d_profile_B.png` | Publication-ready 300-DPI Matplotlib figures (1D profiles for both Protein A and Protein B with similarity-threshold color coding) |
| `batch_comparison.csv` & `batch_similarity_map.png` | Batch `1 vs. N` screening table and similarity landscape plot |

---

## Development, Testing & Benchmarks

```bash
# Python core + offline tests + lint
pip install -e ".[dev]"
ruff check src tests
pytest -v -m "not network"

# Live network integration smoke tests & independent benchmark suite
pytest -v -m network
python benchmarks/run_validation.py --pairs benchmarks/pairs.json --out benchmarks/out

# Reproducible core CLI container
docker build -t protein-pair-compare:0.5.1 .
docker run --rm protein-pair-compare:0.5.1 --help

# Static web offline tests + build
cd web
npm ci
npm run test:unit
npm run build
```

See [`benchmarks/README.md`](benchmarks/README.md), [`benchmarks/parity_report.md`](benchmarks/parity_report.md), and [`benchmarks/results.csv`](benchmarks/results.csv) for pre-specified evaluation criteria and measured `v0.5.1` NVIDIA GB10 + Node.js validation/parity results.

## Contributors

- **Karel Berka** (Palacký University Olomouc, Department of Physical Chemistry) — lead author, architecture, statistical/structural methods, and maintainer (`karel.berka@upol.cz`).
- **Natálie Housková** (Program Badatel, Palacký University Olomouc) — student researcher, allergen cross-reactivity benchmark design, biological curation, and validation.

Contributions (including AI-assisted PRs) are welcome — please review [`CONTRIBUTING.md`](CONTRIBUTING.md) and [`SECURITY.md`](SECURITY.md).

## Project Status, Maintenance & Deprecation Policy

- **Status:** **Beta (`0.5.1`)** — core sequence, `TM-align`, `0p`, and CPR modules are tested in cross-platform CI (`ubuntu`, `windows`, `macos`) and weekly live benchmark runs. Optional heavy extras (`[plm]`, `[inverse-folding]`, `CREEP`) are tested offline via mocks; see [`CHANGELOG.md`](CHANGELOG.md) for release history.
- **Maintenance:** Bug reports, dependency updates, and security issues are triaged by the maintainer (`karel.berka@upol.cz`) via GitHub Issues. Pinned HuggingFace commit SHAs prevent silent upstream changes for remote-code models.
- **Deprecation criteria:** If active maintenance stops for more than 12 months without a successor, or if required upstream APIs (AlphaFold DB / UniProt / RCSB) undergo breaking removals, the repository will be explicitly marked `Deprecated / Archived` in `README.md`, with a final tagged release preserving offline `.pdb`/`.cif` analysis and the container image.
- **Archiving:** Create a GitHub Release for each tag (e.g., `v0.5.1`) and enable Zenodo GitHub integration to mint a persistent archival DOI.

## Method References

### 1. Sequence Alignment & Allergenicity Screening
- **Needleman–Wunsch global alignment:** Needleman, S. B. & Wunsch, C. D. (1970). A general method applicable to the search for similarities in the amino acid sequence of two proteins. *Journal of Molecular Biology*, 48(3), 443–453. DOI: [10.1016/0022-2836(70)90057-4](https://doi.org/10.1016/0022-2836(70)90057-4)
- **Smith–Waterman local alignment:** Smith, T. F. & Waterman, M. S. (1981). Identification of common molecular subsequences. *Journal of Molecular Biology*, 147(1), 195–197. DOI: [10.1016/0022-2836(81)90087-5](https://doi.org/10.1016/0022-2836(81)90087-5)
- **BLOSUM62 substitution matrix:** Henikoff, S. & Henikoff, J. G. (1992). Amino acid substitution matrices from protein blocks. *PNAS*, 89(22), 10915–10919. DOI: [10.1073/pnas.89.22.10915](https://doi.org/10.1073/pnas.89.22.10915)
- **FAO/WHO & Codex allergenicity rules (`--allergen`):** FAO/WHO (2001) & Codex Alimentarius Commission (2003). *Guideline for the Conduct of Food Safety Assessment of Foods Derived from Recombinant-DNA Plants (CAC/GL 45-2003)*. Joint FAO/WHO Food Standards Programme, Rome.

### 2. 3D Structure, Surface & Databases
- **TM-align & TM-score:** Zhang, Y. & Skolnick, J. (2005). TM-align: a protein structure alignment algorithm based on the TM-score. *Nucleic Acids Research*, 33(7), 2302–2309. DOI: [10.1093/nar/gki524](https://doi.org/10.1093/nar/gki524)
- **TM-score ≥ 0.5 fold threshold:** Xu, J. & Zhang, Y. (2010). How significant is a protein structure similarity with TM-score = 0.5? *Bioinformatics*, 26(7), 889–895. DOI: [10.1093/bioinformatics/btq066](https://doi.org/10.1093/bioinformatics/btq066)
- **0p (zero-parameter C$\alpha$ structural alignment & SCOPe40 SVA/CRC):** Boger, R. S. & Doudna, J. A. (2026). A zero-parameter biophysical model outperforms learned protein structural alignments. *bioRxiv*. DOI: [10.64898/2026.12.03.771265](https://doi.org/10.64898/2026.12.03.771265) (calibration tables adapted under the MIT License from [`ronboger/zerop`](https://github.com/ronboger/zerop), Copyright © 2026 Ron Boger)
- **Conformal Protein Retrieval (CPR):** Boger, R. S., Chithrananda, S., Angelopoulos, A. N., Yoon, P. H., Jordan, M. I., & Doudna, J. A. (2025). Functional protein mining with conformal guarantees. *Nature Communications*, 16, 85. DOI: [10.1038/s41467-024-55676-y](https://doi.org/10.1038/s41467-024-55676-y)
- **Venn–Abers predictors:** Vovk, V. & Petej, I. (2014). Venn–Abers Predictors. *Proceedings of UAI 2014*, 829–838. [arXiv:1211.0025](https://arxiv.org/abs/1211.0025)
- **DSSP secondary structure:** Kabsch, W. & Sander, C. (1983). Dictionary of protein secondary structure: pattern recognition of hydrogen-bonded and geometrical features. *Biopolymers*, 22(12), 2577–2637. DOI: [10.1002/bip.360221211](https://doi.org/10.1002/bip.360221211)
- **Shrake–Rupley SASA:** Shrake, A. & Rupley, J. A. (1973). Environment and exposure to solvent of protein atoms. Lysozyme and insulin. *Journal of Molecular Biology*, 79(2), 351–371. DOI: [10.1016/0022-2836(73)90011-9](https://doi.org/10.1016/0022-2836(73)90011-9)
- **MaxASA for RSA (%):** Tien, M. Z., Meyer, A. G., Sydykova, D. K., Spielman, S. J., & Wilke, C. O. (2013). Maximum allowed solvent accessibilities of residues in proteins. *PLOS ONE*, 8(11), e80635. DOI: [10.1371/journal.pone.0080635](https://doi.org/10.1371/journal.pone.0080635)
- **Biopython:** Cock, P. J. A. et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423. DOI: [10.1093/bioinformatics/btp163](https://doi.org/10.1093/bioinformatics/btp163)
- **AlphaFold DB:** Varadi, M. et al. (2024). AlphaFold Protein Structure Database in 2024: providing structure coverage for over 214 million protein sequences. *Nucleic Acids Research*, 52(D1), D368–D375. DOI: [10.1093/nar/gkad1011](https://doi.org/10.1093/nar/gkad1011)
- **RCSB PDB:** Berman, H. M. et al. (2000). The Protein Data Bank. *Nucleic Acids Research*, 28(1), 235–242. DOI: [10.1093/nar/28.1.235](https://doi.org/10.1093/nar/28.1.235)
- **UniProtKB:** The UniProt Consortium (2025). UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Research*, 53(D1), D609–D617. DOI: [10.1093/nar/gkae1010](https://doi.org/10.1093/nar/gkae1010)

### 3. Protein Language Models & Zero-Shot Scoring
- **ESM-2:** Lin, Z. et al. (2023). Evolutionary-scale prediction of atomic-level protein structure with a language model. *Science*, 379(6637), 1123–1130. DOI: [10.1126/science.ade2574](https://doi.org/10.1126/science.ade2574)
- **ESM-C (ESM Cambrian):** EvolutionaryScale (2024). *ESM Cambrian: Revealing the mysteries of proteins with unsupervised learning*. [evolutionaryscale.ai/blog/esm-cambrian](https://evolutionaryscale.ai/blog/esm-cambrian)
- **ProstT5:** Heinzinger, M., Weissenow, K., Gomez Sanchez, J., Henkel, A., Mirdita, M., Steinegger, M., & Rost, B. (2024). Bilingual language model for protein sequence and structure. *NAR Genomics and Bioinformatics*, 6(4), lqae150. DOI: [10.1093/nargab/lqae150](https://doi.org/10.1093/nargab/lqae150)
- **EBA (Embedding-Based Alignment Z-score):** Pantolini, L., Studer, G., Pereira, J., Durairaj, J., Tauriello, G., & Schwede, T. (2024). Embedding-based alignment: combining protein language models with dynamic programming alignment to detect structural similarities in the twilight-zone. *Bioinformatics*, 40(1), btad786. DOI: [10.1093/bioinformatics/btad786](https://doi.org/10.1093/bioinformatics/btad786)
- **Zero-shot $\Delta\text{LLR}$ mutation effect scoring:** Meier, J., Rao, R., Verkuil, R., Liu, J., Sercu, T., & Rives, A. (2021). Language models enable zero-shot prediction of the effects of mutations on protein function. *NeurIPS 2021*, 34, 29287–29303. DOI: [10.1101/2021.07.09.450648](https://doi.org/10.1101/2021.07.09.450648)
- **ESM-IF1 (3D backbone inverse folding, `--esm-if1`):** Hsu, C., Verkuil, R., Liu, J., Lin, Z., Hie, B., Sercu, T., Lerer, A., & Rives, A. (2022). Learning inverse folding from millions of predicted structures. *ICML 2022* (PMLR 162, 8946–8970). DOI: [10.1101/2022.04.10.487779](https://doi.org/10.1101/2022.04.10.487779)
- **Structure- and evolution-guided protein engineering with ESM-IF1 (Doudna lab):** Skopintsev, P., Esain-Garcia, I., et al. & Doudna, J. A. (2026). Structure- and evolution-guided design of minimal RNA-guided nucleases. *Science*. DOI: [10.1126/science.aed6123](https://doi.org/10.1126/science.aed6123)

### 4. Enzyme & Catalytic Function (`--enzyme` / `--enzyme-creep`)
- **Rhea reaction database:** Bansal, P. et al. (2022). Rhea, the reaction knowledgebase in 2022. *Nucleic Acids Research*, 50(D1), D693–D700. DOI: [10.1093/nar/gkab1016](https://doi.org/10.1093/nar/gkab1016)
- **CARE & CREEP (Arnold lab):** Yang, J., Mora, A., Liu, S., Wittmann, B. J., Anandkumar, A., Arnold, F. H., & Yue, Y. (2024). CARE: a Benchmark Suite for the Classification and Retrieval of Enzymes. *NeurIPS 2024* (Datasets & Benchmarks Track). DOI: [10.48550/arXiv.2406.15669](https://doi.org/10.48550/arXiv.2406.15669)
- **ProtT5-XL (CREEP encoder backbone):** Elnaggar, A. et al. (2022). ProtTrans: Toward Understanding the Language of Life Through Self-Supervised Learning. *IEEE TPAMI*, 44(10), 7112–7127. DOI: [10.1109/TPAMI.2021.3095381](https://doi.org/10.1109/TPAMI.2021.3095381)

### 5. Interactive Visualization
- **PDBe Mol\* & Mol\* Viewer:** Sehnal, D. et al. (2021). Mol\* Viewer: modern web app for 3D visualization and analysis of large biomolecular structures. *Nucleic Acids Research*, 49(W1), W431–W437. DOI: [10.1093/nar/gkab314](https://doi.org/10.1093/nar/gkab314)
- **PDBe-KB:** Varadi, M. et al. (2022). PDBe-KB: collaboratively defining the biological context of structural data. *Nucleic Acids Research*, 50(D1), D534–D542. DOI: [10.1093/nar/gkab988](https://doi.org/10.1093/nar/gkab988)
- **Nightingale / ProtVista:** Salazar, G. A. et al. (2023). Nightingale: web components for protein feature visualization. *Bioinformatics Advances*, 3(1), vbad064. DOI: [10.1093/bioadv/vbad064](https://doi.org/10.1093/bioadv/vbad064)
- **3Dmol.js (`py3Dmol` & web app):** Rego, N. & Koes, D. (2015). 3Dmol.js: molecular visualization with WebGL. *Bioinformatics*, 31(8), 1322–1324. DOI: [10.1093/bioinformatics/btu829](https://doi.org/10.1093/bioinformatics/btu829)

---

## Acknowledgments

We gratefully acknowledge **Google** for granting **research access to Google AI Ultra** (including **Google Antigravity** and **Gemini**) supporting AI-assisted software engineering, testing, and visualization development, as well as **Google Colab** (cloud GPU notebook infrastructure) and **Google DeepMind / EMBL-EBI** for the AlphaFold Protein Structure Database.
