# Porovnání dvojice proteinů: Sekvence vs. 3D struktura vs. pLM (ESM-2)

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/KarelBerka/protein-pair-compare/blob/colab-protein-pair-compare/Porovnani_Dvojice_Proteinu_Sekvence_Struktura_pLM.ipynb)

Interaktivní Google Colab notebook pro souběžné porovnání dvojice proteinů na třech úrovních:

1. **Sekvenční podobnost (BLOSUM62 + pravidla FAO/WHO):** globální i lokální zarovnání (`Bio.Align.PairwiseAligner`), test klouzavého 80-AA okna ($\ge 35\,\%$) a hledání identických 6–8 AA peptidů.
2. **3D strukturní podobnost (TM-align):** prostorový překryv C$\alpha$ atomů (`tmtools`), TM-skóre, RMSD, matice prostorové blízkosti a vyhodnocení RMSD v oblasti známých epitopů.
3. **pLM podobnost (ESM-2 + EBA Z-skóre):** per-residue embeddingy z proteinového jazykového modelu ESM-2, globální kosinová podobnost, signálem zvýrazněná matice **EBA Z-skóre**, lokální Smith-Waterman zarovnání a žebříček Top 5 kandidátních sdílených motivů.

---

### Pairwise Protein Comparison Across Sequence, 3D Structure, and pLM Embeddings

A self-contained Google Colab notebook comparing any two proteins (UniProt ID via AlphaFold DB, RCSB PDB ID + chain, or custom `.pdb`/`.cif` upload) across three complementary layers: sequence alignment (`BLOSUM62`, FAO/WHO allergenicity rules), 3D structural superposition (`TM-align`), and Protein Language Model embeddings (`ESM-2` with EBA Z-score matrix, local alignment, and `py3Dmol` interactive visualization).

## Výstupy notebooku
- Srovnávací tabulka všech tří vrstev (`souhrn_metrik.csv`) a žebříček kandidátních motivů (`kandidatni_motivy.csv`)
- Trojitá teplotní mapa podobnosti (`porovnani_3_matice.png`) a 1D profil podél referenčního proteinu (`porovnani_1d_profil.png`)
- Interaktivní 3D překryv struktur v `py3Dmol` se zvýrazněním epitopů a Top-1 pLM motivu
- Bonusové dávkové srovnání `1 vs. N` (`batch_porovnani.csv`, `batch_mapa_podobnosti.png`)
