# Porovnání dvojice proteinů: Sekvence vs. 3D struktura vs. pLM (ESM-2)

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/KarelBerka/protein-pair-compare/blob/main/Porovnani_Dvojice_Proteinu_Sekvence_Struktura_pLM.ipynb)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Interaktivní Google Colab notebook pro souběžné porovnání dvojice proteinů na třech nezávislých úrovních a jejich zobrazení v sekvenčním prohlížeči ve stylu **PDBe-KB (ProtVista / Nightingale)** a plnoatomovém 3D překryvu:

1. **Sekvenční podobnost (BLOSUM62 + pravidla FAO/WHO):** globální i lokální zarovnání (`Bio.Align.PairwiseAligner`), symetrický test klouzavého 80-AA okna ($\ge 35\,\%$ včetně interních mezer podle Codex Alimentarius) a vyhledání všech maximálních přesných peptidových shod ($\ge 6$ AA a $\ge 8$ AA).
2. **3D strukturní podobnost a povrchové anotace (TM-align + DSSP + RSA):** prostorový překryv (`tmtools`), TM-skóre, RMSD, odhad sekundární struktury z páteřních H-vazeb (Kabsch–Sander), relativní povrchová dostupnost RSA (`ShrakeRupley`, MaxASA dle Tien et al. 2013) a vyhodnocení RMSD v oblasti známých epitopů.
3. **pLM podobnost (ESM-2 + EBA Z-skóre):** per-residue embeddingy z proteinového jazykového modelu ESM-2 (včetně podpory proteinů delších než 1022 AA přes překryvná okna), globální kosinová podobnost, signálem zvýrazněná matice **EBA Z-skóre** (Pantolini et al., 2024), vektorizované lokální Smith–Waterman zarovnání a žebříček Top 5 kandidátních sdílených motivů (včetně jejich povrchové dostupnosti RSA).
4. **Interaktivní sekvenční prohlížeč ve stylu PDBe-KB:** soběstačný HTML/SVG/JS widget (`sekvencni_prohlizec_pdbe_kb.html`) s navigační minimapou, zoomem, přepínáním zarovnání Protein B (3D / pLM / sekvence), sbalitelnými stopami všech metrik, synchronizovaným zaměřovačem, připínáním reziduí, vyhledáváním motivů a exportem do SVG.

---

### Pairwise Protein Comparison Across Sequence, 3D Structure, and pLM Embeddings

A self-contained Google Colab / Jupyter notebook comparing any two proteins (UniProt ID via AlphaFold DB, RCSB PDB ID + chain, or custom `.pdb`/`.cif` upload) across three complementary layers:

- **Sequence:** `BLOSUM62` global & local alignment, symmetric FAO/WHO / Codex Alimentarius 80-AA sliding-window identity ($\ge 35\,\%$, gap-inclusive denominator), and exact $\ge 6$/$\ge 8$ AA peptide matching.
- **3D Structure & Surface:** `TM-align` superposition, `TM-score`, `RMSD`, pure-NumPy Kabsch–Sander secondary structure assignment, `ShrakeRupley` relative solvent accessibility (RSA %), and epitope-region RMSD.
- **Protein Language Model (`ESM-2`):** per-residue embeddings (with overlapping windowing for proteins $> 1022$ AA), signal-enhanced **EBA Z-score** matrix, vectorized local Smith–Waterman alignment, and Top-5 shared motif ranking.
- **Visualization:** Interactive **PDBe-KB (ProtVista / Nightingale)-style** sequence & feature track viewer (zoomable, searchable, exportable to SVG), 300-DPI comparative heatmaps & 1D profiles, and full-atom `py3Dmol` 3D superposition.

## Rychlé spuštění / Quickstart

### 1. Google Colab (doporučeno)
Klikněte na odkaz **Open in Colab** výše (nebo nahrajte `Porovnani_Dvojice_Proteinu_Sekvence_Struktura_pLM.ipynb` přímo do [Google Colab](https://colab.research.google.com/)), případně zapněte běhové prostředí **T4 GPU** a spusťte všechny buňky.

### 2. Lokální spuštění (Jupyter)
```bash
python -m venv .venv
# Linux/macOS: source .venv/bin/activate
# Windows:     .venv\Scripts\activate
pip install -r requirements.txt
jupyter notebook Porovnani_Dvojice_Proteinu_Sekvence_Struktura_pLM.ipynb
```

## Výstupy notebooku
- `souhrn_metrik.csv` — souhrnná tabulka všech tří vrstev a epitopových statistik
- `kandidatni_motivy.csv` — žebříček Top 5 kandidátních pLM motivů (včetně 3D vzdálenosti, sekvenční identity a průměrné RSA %)
- `profil_po_reziduich.csv` — kompletní tabulka všech metrik po jednotlivých reziduích referenčního proteinu A
- `sekvencni_prohlizec_pdbe_kb.html` — samostatný interaktivní sekvenční prohlížeč ve stylu PDBe-KB (lze otevřít v libovolném prohlížeči a exportovat do SVG)
- `porovnani_3_matice.png` a `porovnani_1d_profil.png` — publikační grafy (300 DPI)
- Interaktivní plnoatomový 3D překryv struktur v `py3Dmol` (včetně volitelného molekulového povrchu, postranních řetězců epitopů a Top-1 pLM motivu)
- `batch_porovnani.csv` a `batch_mapa_podobnosti.png` — bonusové dávkové srovnání `1 vs. N`

## Reference / Citace metod
- **FAO/WHO (2001) & Codex Alimentarius (2003):** Evaluation of allergenicity of genetically modified foods (80-AA $\ge 35\,\%$ & exact peptide rules).
- **Zhang, Y. & Skolnick, J. (2005):** TM-align: a protein structure alignment algorithm based on the TM-score. *Nucleic Acids Research*, 33(7), 2302–2309.
- **Lin, Z. et al. (2023):** Evolutionary-scale prediction of atomic-level protein structure with a language model (ESM-2). *Science*, 379(6637), 1123–1130.
- **Pantolini, L. et al. (2024):** Embedding-based alignment: combining protein language models with dynamic programming alignment to detect structural similarities in the twilight-zone (EBA). *Bioinformatics*, 40(1), btad786.
- **Kabsch, W. & Sander, C. (1983):** Dictionary of protein secondary structure (DSSP). *Biopolymers*, 22(12), 2577–2637.
- **Tien, M. Z. et al. (2013):** Maximum allowed solvent accessibilities of residues in proteins. *PLoS ONE*, 8(11), e80635.
