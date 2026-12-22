import type { Lang } from "./i18n";

export function renderDocsHtml(lang: Lang): string {
  if (lang === "cs") {
    return `
      <div class="card docs-hero">
        <h2>Dokumentace aplikace protein-pair-compare</h2>
        <p class="hint">
          Kompletní průvodce metodami, prahy, formáty vstupů a omezeními prohlížečové verze. Veškeré výpočty běží lokálně v prohlížeči (stahují se pouze veřejné struktury z UniProtu, AlphaFold DB, RCSB PDB a ONNX modely z Hugging Face).
        </p>
        <nav class="docs-toc" aria-label="Obsah dokumentace">
          <a href="#docs-quickstart">1. Rychlý start a vstupy</a>
          <a href="#docs-layers">2. Analytické vrstvy</a>
          <a href="#docs-thresholds">3. Barevné prahy</a>
          <a href="#docs-parity">4. Web vs. Python / Colab</a>
          <a href="#docs-refs">5. Citace</a>
        </nav>
      </div>

      <section id="docs-quickstart" class="card docs-section">
        <h3>1. Rychlý start a formáty vstupů</h3>
        <div class="docs-grid">
          <div class="docs-box">
            <h4>Podporované identifikátory</h4>
            <ul>
              <li><strong>UniProt ID</strong> (např. <code>P02754</code>, <code>C6SY43</code>) — stáhne metadata z UniProt REST API a 3D model z AlphaFold DB.</li>
              <li><strong>RCSB PDB + řetězec</strong> (např. <code>2R56:A</code>, <code>1F6S:A</code>) — stáhne experimentální strukturu ve formátu mmCIF/PDB.</li>
              <li><strong>Vlastní soubor</strong> (<code>.pdb</code>, <code>.cif</code>, <code>.mmcif</code>, <code>.ent</code>) — zpracuje se čistě lokálně bez odesílání na server.</li>
            </ul>
          </div>
          <div class="docs-box">
            <h4>Volitelné režimy analýzy</h4>
            <ul>
              <li><strong>Odstranění signálního peptidu</strong> — sjednotí číslování na zralý řetězec (např. 1–162 AA u Bos d 5 místo prekurzoru 1–178 AA).</li>
              <li><strong>Režim epitopů (FAO/WHO)</strong> — 80-AA okno (≥ 35 %), přesné 6/8-AA shody a lokální 3D RMSD epitopů.</li>
              <li><strong>Enzymový režim</strong> — hierarchie EC čísel (L0–L4), sdílené Rhea reakce a 3D RMSD aktivních míst.</li>
              <li><strong>0p Cα &amp; konformní kalibrace (CPR)</strong> — bezparametrické 3D skóre a kalibrovaná pravděpodobnost s možností nahrát vlastní CSV (<code>score,label</code>).</li>
            </ul>
          </div>
        </div>
      </section>

      <section id="docs-layers" class="card docs-section">
        <h3>2. Analytické vrstvy a algoritmy</h3>
        <div class="table-wrap">
          <table>
            <thead>
              <tr>
                <th>Vrstva</th>
                <th>Algoritmus / Model</th>
                <th>Co měří a kdy je klíčová</th>
              </tr>
            </thead>
            <tbody>
              <tr>
                <td><strong>1. Sekvence</strong></td>
                <td>Needleman–Wunsch &amp; Smith–Waterman (<code>BLOSUM62</code>) + FAO/WHO</td>
                <td>Globální/lokální sekvenční identita, posuvné 80-AA okno (≥ 35 %) a exaktní 6–8 AA peptidy.</td>
              </tr>
              <tr>
                <td><strong>2. 3D struktura</strong></td>
                <td><code>TM-align</code> (Cα superpozice v TypeScriptu)</td>
                <td>Zachování globálního 3D záhybu (<code>TM-score</code>), globální RMSD i lokální RMSD v oblasti epitopů / aktivních míst.</td>
              </tr>
              <tr>
                <td><strong>3. 0p Cα &amp; CPR</strong></td>
                <td><code>ca_reflect</code> 55D deskriptory + Gotoh SW (<code>fwd − rev</code>) + SCOPe40 SVA / Venn–Abers</td>
                <td>Bezparametrická biofyzikální detekce vzdálených homologů bez stahování vah modelu (0 MB).</td>
              </tr>
              <tr>
                <td><strong>4. pLM (ESM-2)</strong></td>
                <td><code>@huggingface/transformers</code> ONNX (WebGPU / WASM <code>q8</code>) + <strong>EBA Z-skóre</strong></td>
                <td>Kontextuální per-residue embeddingy, Z-normalizovaná EBA matice, lokální Smith–Waterman zarovnání a Top-5 kandidátních motivů.</td>
              </tr>
              <tr>
                <td><strong>5. Enzymy</strong></td>
                <td>UniProt EC + Rhea + aktivní místa</td>
                <td>Porovnání katalytické funkce (úroveň EC L0–L4) a prostorové konzervace katalytických reziduí.</td>
              </tr>
            </tbody>
          </table>
        </div>
      </section>

      <section id="docs-thresholds" class="card docs-section">
        <h3>3. Barevná škála a prahové hodnoty</h3>
        <div class="table-wrap">
          <table>
            <thead>
              <tr>
                <th>Metrika</th>
                <th>Vysoká shoda (zelená)</th>
                <th>Přechodná / twilight zóna (oranžová)</th>
                <th>Nízká shoda (červená)</th>
              </tr>
            </thead>
            <tbody>
              <tr><td><strong>Sekvenční identita</strong></td><td>≥ 50 %</td><td>25–49 %</td><td>&lt; 25 %</td></tr>
              <tr><td><strong>FAO/WHO 80-AA okno</strong></td><td>≥ 35 % (pozitivní signál)</td><td>25–34 %</td><td>&lt; 25 %</td></tr>
              <tr><td><strong>3D TM-score (max)</strong></td><td>≥ 0,50 (stejný záhyb)</td><td>0,30–0,49</td><td>&lt; 0,30</td></tr>
              <tr><td><strong>RMSD epitopů / aktivních míst</strong></td><td>≤ 2,0 Å</td><td>2,0–4,0 Å</td><td>&gt; 4,0 Å</td></tr>
              <tr><td><strong>pLM EBA Z-skóre</strong></td><td>≥ 2,0</td><td>1,0–1,99</td><td>&lt; 1,0</td></tr>
              <tr><td><strong>0p Cα P(Fold) (SCOPe40)</strong></td><td>≥ 0,80</td><td>0,50–0,79</td><td>&lt; 0,50</td></tr>
            </tbody>
          </table>
        </div>
      </section>

      <section id="docs-parity" class="card docs-section">
        <h3>4. Výběr webového modelu (benchmark) a rozdíly oproti Python / Colab</h3>
        <div class="docs-box">
          <ul>
            <li><strong>Délka sekvence u web pLM:</strong> prohlížečový worker zkracuje sekvence nad <code>1022 AA</code>. Plná Python verze používá překryvná okna.</li>
            <li><strong>Výstup modelů <code>Xenova/esm2_*</code>:</strong> všechny tři repozitáře na Hugging Face vrací <code>33D</code> MLM <code>logits_profile</code> (nikoli plný <code>last_hidden_state</code>). Díky normalizaci <strong>EBA Z-skóre</strong> však <code>35M</code> i <code>150M</code> drží plnou přesnost (Cryptic AUC 1,000), proto je <strong><code>Xenova/esm2_t12_35M_UR50D</code></strong> (~33 MB) nastaven jako doporučený výchozí model.</li>
            <li><strong>Konformní kalibrace (CPR):</strong> bez nahraného empirického CSV souboru (sloupce <code>score,label</code>) používá výchozí ilustrativní prior (<code>n = 400</code>, neempirický). Pro certifikované prahy použijte <code>0p</code> SCOPe40 SVA nebo vlastní kalibrační CSV.</li>
            <li><strong>Pokročilé vrstvy pouze v Pythonu / Colabu:</strong> <code>ESM-C</code>, <code>ProstT5</code>, zero-shot <code>ΔLLR</code>, inverzní skládání <code>ESM-IF1</code>, enzymový enkodér <code>CREEP</code> a dávkové srovnání <code>1 vs. N</code>.</li>
          </ul>
          <div class="table-wrap" style="margin-top: 12px;">
            <table>
              <thead>
                <tr>
                  <th>Model / metoda (Sparky benchmark)</th>
                  <th>Výstup</th>
                  <th>Velikost</th>
                  <th>Cryptic AUC (&lt;35 %)</th>
                  <th>Twilight &lt;20 %</th>
                  <th>TM ρ</th>
                  <th>Teacher ρ</th>
                </tr>
              </thead>
              <tbody>
                <tr><td><code>Xenova/esm2_t6_8M_UR50D</code></td><td>33D logits</td><td>7,7 MB</td><td>0,911</td><td>0,797</td><td>0,826</td><td>0,883</td></tr>
                <tr><td><strong><code>Xenova/esm2_t12_35M_UR50D</code></strong> ★</td><td>33D logits</td><td>33,1 MB</td><td><strong>1,000</strong></td><td><strong>1,000</strong></td><td>0,826</td><td><strong>0,940</strong></td></tr>
                <tr><td><code>Xenova/esm2_t30_150M_UR50D</code></td><td>33D logits</td><td>144,6 MB</td><td>1,000</td><td>1,000</td><td>0,846</td><td>0,957</td></tr>
                <tr><td><code>0p</code> Cα (<code>aa_weight=1.4</code>)</td><td>55D Cα</td><td>0 MB</td><td>1,000</td><td>1,000</td><td><strong>0,906</strong></td><td>—</td></tr>
                <tr><td><code>prott5-xl</code> <em>(Sparky teacher strop)</em></td><td>1024D hidden</td><td>~1,2 GB</td><td>1,000</td><td>1,000</td><td>0,824</td><td>0,978</td></tr>
              </tbody>
            </table>
          </div>
          <p class="docs-links">
            <a href="https://github.com/KarelBerka/protein-pair-compare" target="_blank" rel="noopener noreferrer">GitHub repozitář ↗</a>
            <a href="https://colab.research.google.com/github/KarelBerka/protein-pair-compare/blob/main/Protein_Pair_Comparison_Sequence_Structure_pLM.ipynb" target="_blank" rel="noopener noreferrer">Google Colab notebook ↗</a>
          </p>
        </div>
      </section>

      <section id="docs-refs" class="card docs-section">
        <h3>5. Klíčové citace</h3>
        <ul class="docs-refs-list">
          <li><strong>TM-align:</strong> Zhang, Y. &amp; Skolnick, J. (2005). <em>Nucleic Acids Research</em>. <a href="https://doi.org/10.1093/nar/gki524" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gki524</a></li>
          <li><strong>ESM-2:</strong> Lin, Z. et al. (2023). <em>Science</em>. <a href="https://doi.org/10.1126/science.ade2574" target="_blank" rel="noopener noreferrer">doi:10.1126/science.ade2574</a></li>
          <li><strong>EBA (Embedding-Based Alignment):</strong> Pantolini, L. et al. (2024). <em>Bioinformatics</em>. <a href="https://doi.org/10.1093/bioinformatics/btad786" target="_blank" rel="noopener noreferrer">doi:10.1093/bioinformatics/btad786</a></li>
          <li><strong>0p Cα (zero-parameter alignment):</strong> Boger, R. S. &amp; Doudna, J. A. (2026). <em>bioRxiv</em>. <a href="https://doi.org/10.64898/2026.12.03.771265" target="_blank" rel="noopener noreferrer">doi:10.64898/2026.12.03.771265</a></li>
          <li><strong>Conformal Protein Retrieval (CPR):</strong> Boger, R. S. et al. (2025). <em>Nature Biotechnology</em>. <a href="https://doi.org/10.1038/s41587-025-02764-x" target="_blank" rel="noopener noreferrer">doi:10.1038/s41587-025-02764-x</a></li>
          <li><strong>Foldseek:</strong> van Kempen, M. et al. (2024). <em>Nature Biotechnology</em>. <a href="https://doi.org/10.1038/s41587-023-01773-0" target="_blank" rel="noopener noreferrer">doi:10.1038/s41587-023-01773-0</a></li>
        </ul>
      </section>
    `;
  }

  return `
    <div class="card docs-hero">
      <h2>protein-pair-compare Documentation</h2>
      <p class="hint">
        Complete guide to methods, thresholds, input formats, and browser vs. Python parity. All calculations run locally in your browser (fetching only public structures from UniProt, AlphaFold DB, RCSB PDB, and ONNX weights from Hugging Face).
      </p>
      <nav class="docs-toc" aria-label="Documentation contents">
        <a href="#docs-quickstart">1. Quick Start &amp; Inputs</a>
        <a href="#docs-layers">2. Analytical Layers</a>
        <a href="#docs-thresholds">3. Color Thresholds</a>
        <a href="#docs-parity">4. Web vs. Python / Colab</a>
        <a href="#docs-refs">5. References</a>
      </nav>
    </div>

    <section id="docs-quickstart" class="card docs-section">
      <h3>1. Quick Start &amp; Input Formats</h3>
      <div class="docs-grid">
        <div class="docs-box">
          <h4>Supported Identifiers</h4>
          <ul>
            <li><strong>UniProt ID</strong> (e.g. <code>P02754</code>, <code>C6SY43</code>) — fetches metadata from UniProt REST API and the 3D model from AlphaFold DB.</li>
            <li><strong>RCSB PDB + chain</strong> (e.g. <code>2R56:A</code>, <code>1F6S:A</code>) — downloads experimental coordinates in mmCIF/PDB format.</li>
            <li><strong>Custom local file</strong> (<code>.pdb</code>, <code>.cif</code>, <code>.mmcif</code>, <code>.ent</code>) — parsed client-side without uploading anywhere.</li>
          </ul>
        </div>
        <div class="docs-box">
          <h4>Optional Analysis Modes</h4>
          <ul>
            <li><strong>Trim signal peptide</strong> — aligns numbering to mature chain (e.g. 1–162 AA for Bos d 5 instead of precursor 1–178 AA).</li>
            <li><strong>Epitope mode (FAO/WHO)</strong> — 80-AA sliding window (≥ 35%), exact 6/8-AA peptide hits, and local epitope 3D RMSD.</li>
            <li><strong>Enzyme mode</strong> — EC hierarchy depth (L0–L4), shared Rhea reactions, and catalytic active-site 3D RMSD.</li>
            <li><strong>0p Cα &amp; Conformal Calibration (CPR)</strong> — zero-parameter 3D score plus Venn–Abers intervals with optional empirical CSV upload (<code>score,label</code>).</li>
          </ul>
        </div>
      </div>
    </section>

    <section id="docs-layers" class="card docs-section">
      <h3>2. Analytical Layers &amp; Algorithms</h3>
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th>Layer</th>
              <th>Algorithm / Model</th>
              <th>What It Measures</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <td><strong>1. Sequence</strong></td>
              <td>Needleman–Wunsch &amp; Smith–Waterman (<code>BLOSUM62</code>) + FAO/WHO</td>
              <td>Global/local sequence identity, sliding 80-AA window (≥ 35%), and exact 6–8 AA shared peptides.</td>
            </tr>
            <tr>
              <td><strong>2. 3D Structure</strong></td>
              <td><code>TM-align</code> (pure-TS Cα superposition)</td>
              <td>Global 3D fold conservation (<code>TM-score</code>), backbone RMSD, and epitope / active-site RMSD.</td>
            </tr>
            <tr>
              <td><strong>3. 0p Cα &amp; CPR</strong></td>
              <td><code>ca_reflect</code> 55D descriptors + Gotoh SW (<code>fwd − rev</code>) + SCOPe40 SVA / Venn–Abers</td>
              <td>Training-free biophysical remote-homology detection with zero model download (0 MB).</td>
            </tr>
            <tr>
              <td><strong>4. pLM (ESM-2)</strong></td>
              <td><code>@huggingface/transformers</code> ONNX (WebGPU / WASM <code>q8</code>) + <strong>EBA Z-score</strong></td>
              <td>Contextual per-residue embeddings, row/column Z-scored EBA matrix, local Smith–Waterman alignment, and Top-5 candidate motifs.</td>
            </tr>
            <tr>
              <td><strong>5. Enzymes</strong></td>
              <td>UniProt EC + Rhea + active sites</td>
              <td>Catalytic function comparison (EC depth L0–L4) and 3D conservation of active-site residues.</td>
            </tr>
          </tbody>
        </table>
      </div>
    </section>

    <section id="docs-thresholds" class="card docs-section">
      <h3>3. Color Scale &amp; Interpretation Thresholds</h3>
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th>Metric</th>
              <th>High Similarity (Green)</th>
              <th>Twilight / Moderate (Amber)</th>
              <th>Low Similarity (Red)</th>
            </tr>
          </thead>
          <tbody>
            <tr><td><strong>Sequence Identity</strong></td><td>≥ 50%</td><td>25–49%</td><td>&lt; 25%</td></tr>
            <tr><td><strong>FAO/WHO 80-AA Window</strong></td><td>≥ 35% (positive rule)</td><td>25–34%</td><td>&lt; 25%</td></tr>
            <tr><td><strong>3D TM-score (max)</strong></td><td>≥ 0.50 (same fold)</td><td>0.30–0.49</td><td>&lt; 0.30</td></tr>
            <tr><td><strong>Epitope / Active-site RMSD</strong></td><td>≤ 2.0 Å</td><td>2.0–4.0 Å</td><td>&gt; 4.0 Å</td></tr>
            <tr><td><strong>pLM EBA Z-score</strong></td><td>≥ 2.0</td><td>1.0–1.99</td><td>&lt; 1.0</td></tr>
            <tr><td><strong>0p Cα P(Fold) (SCOPe40)</strong></td><td>≥ 0.80</td><td>0.50–0.79</td><td>&lt; 0.50</td></tr>
          </tbody>
        </table>
      </div>
    </section>

    <section id="docs-parity" class="card docs-section">
      <h3>4. Web Model Selection (Benchmark) &amp; Python / Colab Parity</h3>
      <div class="docs-box">
        <ul>
          <li><strong>Browser pLM length limit:</strong> the Web Worker truncates sequences longer than <code>1022 AA</code>. The Python package handles long proteins via overlapping windows.</li>
          <li><strong><code>Xenova/esm2_*</code> output format:</strong> all three Hugging Face ONNX repos expose <code>33D</code> MLM <code>logits_profile</code> rather than full <code>last_hidden_state</code>. With <strong>EBA Z-score</strong> normalization, <code>35M</code> and <code>150M</code> still retain full accuracy (Cryptic AUC 1.000), so <strong><code>Xenova/esm2_t12_35M_UR50D</code></strong> (~33 MB) is set as the recommended default.</li>
          <li><strong>Conformal calibration (CPR):</strong> without uploading an empirical CSV (<code>score,label</code>), CPR uses an illustrative non-empirical prior (<code>n = 400</code>). Use <code>0p</code> SCOPe40 SVA or your own calibration CSV for empirical guarantees.</li>
          <li><strong>Python / Colab-only layers:</strong> <code>ESM-C</code>, <code>ProstT5</code>, zero-shot <code>ΔLLR</code>, inverse folding <code>ESM-IF1</code>, reaction-enzyme encoder <code>CREEP</code>, and batch <code>1 vs. N</code> screening.</li>
        </ul>
        <div class="table-wrap" style="margin-top: 12px;">
          <table>
            <thead>
              <tr>
                <th>Model / Method (Sparky Benchmark)</th>
                <th>Output</th>
                <th>Size</th>
                <th>Cryptic AUC (&lt;35%)</th>
                <th>Twilight &lt;20%</th>
                <th>TM ρ</th>
                <th>Teacher ρ</th>
              </tr>
            </thead>
            <tbody>
              <tr><td><code>Xenova/esm2_t6_8M_UR50D</code></td><td>33D logits</td><td>7.7 MB</td><td>0.911</td><td>0.797</td><td>0.826</td><td>0.883</td></tr>
              <tr><td><strong><code>Xenova/esm2_t12_35M_UR50D</code></strong> ★</td><td>33D logits</td><td>33.1 MB</td><td><strong>1.000</strong></td><td><strong>1.000</strong></td><td>0.826</td><td><strong>0.940</strong></td></tr>
              <tr><td><code>Xenova/esm2_t30_150M_UR50D</code></td><td>33D logits</td><td>144.6 MB</td><td>1.000</td><td>1.000</td><td>0.846</td><td>0.957</td></tr>
              <tr><td><code>0p</code> Cα (<code>aa_weight=1.4</code>)</td><td>55D Cα</td><td>0 MB</td><td>1.000</td><td>1.000</td><td><strong>0.906</strong></td><td>—</td></tr>
              <tr><td><code>prott5-xl</code> <em>(Sparky teacher ceiling)</em></td><td>1024D hidden</td><td>~1.2 GB</td><td>1.000</td><td>1.000</td><td>0.824</td><td>0.978</td></tr>
            </tbody>
          </table>
        </div>
        <p class="docs-links">
          <a href="https://github.com/KarelBerka/protein-pair-compare" target="_blank" rel="noopener noreferrer">GitHub repository ↗</a>
          <a href="https://colab.research.google.com/github/KarelBerka/protein-pair-compare/blob/main/Protein_Pair_Comparison_Sequence_Structure_pLM.ipynb" target="_blank" rel="noopener noreferrer">Google Colab notebook ↗</a>
        </p>
      </div>
    </section>

    <section id="docs-refs" class="card docs-section">
      <h3>5. Key References</h3>
      <ul class="docs-refs-list">
        <li><strong>TM-align:</strong> Zhang, Y. &amp; Skolnick, J. (2005). <em>Nucleic Acids Research</em>. <a href="https://doi.org/10.1093/nar/gki524" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gki524</a></li>
        <li><strong>ESM-2:</strong> Lin, Z. et al. (2023). <em>Science</em>. <a href="https://doi.org/10.1126/science.ade2574" target="_blank" rel="noopener noreferrer">doi:10.1126/science.ade2574</a></li>
        <li><strong>EBA (Embedding-Based Alignment):</strong> Pantolini, L. et al. (2024). <em>Bioinformatics</em>. <a href="https://doi.org/10.1093/bioinformatics/btad786" target="_blank" rel="noopener noreferrer">doi:10.1093/bioinformatics/btad786</a></li>
        <li><strong>0p Cα (zero-parameter alignment):</strong> Boger, R. S. &amp; Doudna, J. A. (2026). <em>bioRxiv</em>. <a href="https://doi.org/10.64898/2026.12.03.771265" target="_blank" rel="noopener noreferrer">doi:10.64898/2026.12.03.771265</a></li>
        <li><strong>Conformal Protein Retrieval (CPR):</strong> Boger, R. S. et al. (2025). <em>Nature Biotechnology</em>. <a href="https://doi.org/10.1038/s41587-025-02764-x" target="_blank" rel="noopener noreferrer">doi:10.1038/s41587-025-02764-x</a></li>
        <li><strong>Foldseek:</strong> van Kempen, M. et al. (2024). <em>Nature Biotechnology</em>. <a href="https://doi.org/10.1038/s41587-023-01773-0" target="_blank" rel="noopener noreferrer">doi:10.1038/s41587-023-01773-0</a></li>
      </ul>
    </section>
  `;
}
