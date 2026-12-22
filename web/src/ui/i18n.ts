export type Lang = "cs" | "en";

const STORAGE_KEY = "ppc_lang";

export function detectInitialLang(): Lang {
  try {
    const params = new URLSearchParams(window.location.search);
    const q = params.get("lang")?.toLowerCase();
    if (q === "cs" || q === "en") return q;
  } catch {
    // ignore
  }
  try {
    const saved = window.localStorage.getItem(STORAGE_KEY);
    if (saved === "cs" || saved === "en") return saved;
  } catch {
    // ignore
  }
  return "en";
}

export type ExplanationKey =
  | "globalSeqId"
  | "localSeqId"
  | "faoWho80"
  | "tmScore"
  | "rmsd3d"
  | "plmGlobalCos"
  | "plmLocalEba"
  | "corrEbaStruct"
  | "epitopeRmsd"
  | "enzymeEc"
  | "enzymeActiveSite"
  | "zerop0p"
  | "conformalCpr"
  | "motifEbaZ"
  | "motifCos"
  | "motifSeqId"
  | "motifDist3d"
  | "motifEpiOverlap";

export function saveLang(lang: Lang): void {
  try {
    window.localStorage.setItem(STORAGE_KEY, lang);
  } catch {
    // ignore
  }
}

export const I18N = {
  cs: {
    docTitle: "Porovnání dvojice proteinů: Sekvence vs. 3D struktura vs. pLM (ESM-2)",
    eyebrow: "Protein Pair Compare • 100% klientská bioinformatická aplikace",
    heroTitle: "Porovnání dvojice proteinů: Sekvence vs. 3D struktura vs. pLM (ESM-2)",
    heroSubtitle:
      "Souběžná analýza na třech vrstvách přímo v prohlížeči: BLOSUM62 + pravidla FAO/WHO, 3D superpozice TM-align a ESM-2 + EBA Z-skóre.",
    openColab: "Otevřít v Google Colab ↗",
    tabCompare: "Porovnání",
    tabDocs: "Dokumentace",

    presetsHeading: "Předpřipravené testovací dvojice (Alergeny & Enzymy)",
    presetsHint: "Kliknutím načtete parametry dvojice i odpovídající přepínače",
    moreExamples: (n: number) => `Další příklady (+${n})`,
    lessExamples: "Zobrazit méně příkladů",

    inputsHeading: "1. Zadání proteinů a parametrů výpočtu",
    inputsHintHtml:
      'UniProt ID (AlphaFold DB), PDB kód s řetězcem (např. <code>2R56:A</code>) nebo vlastní <code>.pdb</code>/<code>.cif</code>',
    protAHeading: "Protein A (referenční)",
    protBHeading: "Protein B (porovnávaný)",
    labelIdent: "Identifikátor (UniProt / PDB:řetězec)",
    labelProtAName: "Popisek proteinu A",
    labelProtBName: "Popisek proteinu B",
    namePlaceholder: "Načte se automaticky ze souboru / UniProtu",
    nameLoadingPlaceholder: "Načítám název ze souboru…",
    labelLocalFile: "Volitelný vlastní soubor (.pdb / .cif)",
    noFile: "Žádný soubor (stáhne se automaticky)",
    loadedFile: (name: string, kb: number) => `Načteno: ${name} (${kb} kB)`,
    modeEpitopeLabel: "Hledání epitopů & alergenicita (FAO/WHO)",
    modeEpitopeHint: "80-AA okno (≥35 %), přesné 6/8-AA peptidy a 3D RMSD epitopů",
    modeEnzymeLabel: "Hledání enzymů (UniProt EC, Rhea & aktivní místa)",
    modeEnzymeHint: "Hierarchie EC (L0–L4), sdílené Rhea reakce a 3D RMSD katalytických reziduí",
    modeZeropLabel: "0p Cα & Konformní kalibrace (Doudna lab)",
    modeZeropHint: "Bezparametrický 0p Cα model (SCOPe40 P(Fold/Sfam)) + Venn–Abers interval & p-hodnota",
    labelEpitopesA: "Epitopy na Protein A (1-based úseky)",
    labelMotifWindow: "Délka okna motivu (AA)",
    labelPlmModel: "pLM model v prohlížeči (ESM-2 ONNX)",
    modelOpts: {
      t6: "Xenova/esm2_t6_8M_UR50D (Rychlý, ~8 MB)",
      t12: "Xenova/esm2_t12_35M_UR50D (Doporučený, ~33 MB)",
      t30: "Xenova/esm2_t30_150M_UR50D (Přesný, ~145 MB – WebGPU)",
      off: "Vypnuto (jen Sekvence + 3D struktura)",
    },
    labelTrimSignal: "Odstranit signální peptid dle UniProtu (zralý řetězec)",
    runBtn: "Spustit trojvrstvé porovnání",

    statusFetching: "Stahuji a parsuji 3D struktury (UniProt / AlphaFold / RCSB)…",
    statusSeqStruct: "Počítám Vrstvu 1 (BLOSUM62 + FAO/WHO) a Vrstvu 2 (TM-align)…",
    statusDoneNoPlm: "Hotovo (Vrstvy 1 a 2 dokončeny; pLM je vypnutý).",
    statusInitWorker: (model: string) => `Inicializuji pLM Worker (${model})…`,
    statusPlmErr: (msg: string) =>
      `pLM výpočet (ESM-2) selhal: ${msg}. Sekvenční a 3D analýza zůstává platná.`,
    statusDonePlmErr: "Dokončeno s chybou v pLM vrstvě.",
    statusDoneAll: (backend: string) => `Hotovo (všechny 3 vrstvy dokončeny • ${backend}).`,
    statusAborted: "Výpočet přerušen chybou.",

    secInfoHeading: "2. Načtené struktury a interpretace",
    roleA: "Protein A (referenční)",
    roleB: "Protein B (porovnávaný)",
    metaSource: "Zdroj:",
    metaOrganism: "Organismus:",
    metaChainLen: "Řetězec / délka:",
    metaSignal: "Signální peptid:",
    metaSignalRemoved: (n: number) => `odstraněno ${n} AA`,
    metaNo: "Ne",
    metaPlddt: "Prům. pLDDT / B:",
    metaEc: "EC číslo:",
    metaActiveSites: "Aktivní místa (UniProt):",
    metaNone: "—",

    kpiSeqLabel: "Sekvenční identita",
    kpiSeqSub: (pct: number, pos: boolean) => `FAO/WHO 80-AA: ${pct.toFixed(1)} % (${pos ? "POZ." : "neg."})`,
    kpiSeqSubGeneral: (localPct: number, score: number) => `Lokální SW: ${localPct.toFixed(1)} % (skóre ${score.toFixed(0)})`,
    kpiTmLabel: "3D TM-score (max)",
    kpiTmSub: (rmsd: number, len: number) => `RMSD ${rmsd.toFixed(2)} Å • ${len} AA`,
    kpiPlmLabel: "pLM EBA Z-skóre (lokální)",
    kpiPlmWaiting: "Čeká se na ESM-2 / vypnuto",
    kpiPlmCorr: (r: number) => `r vs 3D = ${Number.isNaN(r) ? "N/A" : r.toFixed(3)}`,
    kpiEpiLabel: "3D RMSD epitopů A",
    kpiEpiNone: "Epitopy nezadány",
    kpiEpiSub: (aligned: number, total: number, pct3: number) =>
      `${aligned}/${total} rez. (${pct3.toFixed(0)} % <= 3 Å)`,
    kpiEcLabel: "Enzymová shoda EC",
    kpiEcUnannotated: "EC neanotováno",
    kpiEcSub: (pair: string, sharedRhea: number) => `${pair} • ${sharedRhea} sdíl. Rhea`,
    kpiActLabel: "Aktivní místa 3D RMSD",
    kpiActNone: "Bez UniProt aktivních míst",
    kpiActSub: (cons: number, aligned: number, pct: number) => `${cons}/${aligned} konzerv. (${pct.toFixed(0)} %)`,
    kpiZeropLabel: "0p Cα P(Fold) / SCOPe40",
    kpiZeropSub: (sfamP: number, lddt: number, sw: number) => `Sfam ${(sfamP * 100).toFixed(1)} % • LDDT ${lddt.toFixed(2)} • ${sw.toFixed(0)}`,
    kpiCprLabel: "Konformní P (Venn–Abers)",
    kpiCprSub: (p0: number, p1: number, pval: number) => `[${p0.toFixed(2)}–${p1.toFixed(2)}] • p=${pval.toFixed(3)}`,
    ecMatchLabel: (level: number | null, topClassCode: string | null) => {
      if (level === null) return "Neanotováno (chybí EC u jednoho nebo obou proteinů)";
      const names: Record<number, string> = {
        4: "Přesná shoda EC (Úroveň 4/4)",
        3: "Stejná pod-podtřída (Úroveň 3/4)",
        2: "Stejná podtřída (Úroveň 2/4)",
        1: "Stejná třída EC (Úroveň 1/4)",
        0: "Odlišná třída EC (Úroveň 0/4)",
      };
      const clsNames: Record<string, string> = {
        "1": "Oxidoreduktázy",
        "2": "Transferázy",
        "3": "Hydrolázy",
        "4": "Lyázy",
        "5": "Izomerázy",
        "6": "Ligázy",
        "7": "Translokázy",
      };
      const base = names[level] ?? "Neznámé";
      return level >= 1 && topClassCode && clsNames[topClassCode] ? `${base} — ${clsNames[topClassCode]}` : base;
    },

    secSummaryHeading: "3. Souhrnná srovnávací tabulka všech aktivních vrstev",
    exportSummaryBtn: "Export CSV (souhrn_metrik.csv)",
    summaryCsvName: "souhrn_metrik.csv",
    summaryCols: ["Vrstva", "Metrika", "Hodnota", "Interpretace"],

    secViewerHeading: "4. Interaktivní 3D překryv struktur (TM-align superpozice)",
    toggleEpitopes: "Epitopy A",
    toggleActiveSites: "Aktivní místa A",
    toggleMotif: "Aktivní pLM motiv",
    reset3dBtn: "Vycentrovat",
    downloadPdbBtn: "Stáhnout superponované PDB",
    legendProtA: "Protein A",
    legendProtB: "Protein B",
    legendEpiA: (n: number) => `Epitopy A (${n} rez.)`,
    legendActiveSitesA: (n: number) => `Aktivní místa A (${n} rez.)`,
    legendMotifA: (rank: number, span: string) => `Motiv #${rank} A (${span})`,
    legendMotifB: (rank: number, span: string) => `Motiv #${rank} B (${span})`,

    secMotifsHeading: "5. Top-5 kandidátních sdílených motivů (EBA Z-skóre)",
    secMotifsHint: "Kliknutím na řádek zvýrazníte vybraný motiv přímo v 3D prohlížeči výše.",
    exportMotifsBtn: "Export CSV (kandidatni_motivy.csv)",
    motifsCsvName: "kandidatni_motivy.csv",
    motifsCols: [
      "#",
      "Úsek A",
      "Sekvence A",
      "Úsek B",
      "Sekvence B",
      "Prům. EBA Z",
      "Kosinus",
      "Sekv. id. (%)",
      "3D vzdál. (Å)",
      "Epitop A",
    ],
    motifsCsvCols: [
      "Pořadí",
      "Úsek A",
      "Sekvence A",
      "Úsek B",
      "Sekvence B",
      "Prům. EBA Z-skóre",
      "Prům. kosinová pod.",
      "Sekv. identita (%)",
      "Prům. 3D vzdálenost (Å)",
      "Překryv s epitopem A",
    ],
    motifsOffMsg: "pLM analýza je vypnutá (přepněte model ESM-2 pro výpočet motivů).",
    motifsRunningMsg: (model: string) => `Spouštím ESM-2 model (${model}) v prohlížeči…`,
    motifsNotComputed: "pLM vrstva zatím nebyla spočítána.",
    motifsErrMsg: (err: string) => `ESM-2 chyba: ${err}`,
    motifsMetaLine: (model: string, kind: string, backend: string) =>
      `Model ${model} • ${kind} • ${backend}. Kliknutím na řádek zvýrazníte motiv v 3D náhledu.`,
    kindHidden: (dim: number) => `hidden state (${dim}-dim)`,
    kindLogits: (dim: number) => `ONNX MLM log-odds profil (${dim}-dim)`,

    secMatricesHeading: "6. Tři matice podobnosti (Sekvence × 3D struktura × pLM EBA)",
    secMatricesHint: "Najeďte kurzorem na libovolnou buňku pro synchronizovaný odečet všech tří vrstev.",
    downloadMatricesBtn: "Stáhnout PNG (porovnani_3_matice.png)",
    matricesPngName: "porovnani_3_matice.png",
    matTitles: {
      seq: "1. Sekvence (BLOSUM62)",
      seqSub: (pct: number) => `Glob. identita: ${pct.toFixed(1)} %`,
      seqPath: "Lokální SW",
      struct: "2. 3D Struktura (TM-align)",
      structSub: (tm: number, rmsd: number) => `TM-score: ${tm.toFixed(3)}, RMSD: ${rmsd.toFixed(2)} Å`,
      structPath: "TM-align cesta",
      plm: "3. pLM Embeddingy (ESM-2 EBA)",
      plmSub: (eba: number) => `Prům. EBA Z: ${eba.toFixed(2)}`,
      plmWaiting: "Čeká se na ESM-2 / vypnuto",
      plmPath: "Lokální pLM",
      plmEmptyBox: "pLM vrstva zatím není k dispozici",
      axisB: (id: string) => `Protein B: ${id} (rezidua)`,
      axisA: (id: string) => `Protein A: ${id} (rezidua)`,
      tipEpi: " • Epitop A",
      tipActiveSite: " • ⚡ Aktivní místo A",
      tipBody: (blosum: string, dist: string, eba: string) =>
        `BLOSUM62: <b>${blosum}</b> | 3D vzdálenost: <b>${dist} Å</b> | pLM EBA Z: <b>${eba}</b>`,
    },

    thresholdLegendHtml:
      '<strong>Barevná škála prahů podobnosti:</strong> ' +
      '<span><i class="tier-swatch" style="background:#059669"></i>Vysoká / nad prahem (Seq ≥ 35 %, TM ≥ 0,50, RMSD ≤ 2,5 Å, 0p/CPR P ≥ 80 %, EBA Z ≥ 2,0, EC L3–4)</span> ' +
      '<span><i class="tier-swatch" style="background:#d97706"></i>Střední / twilight (Seq 20–35 %, TM 0,17–0,50, RMSD 2,5–4,5 Å, P 50–80 %, Z 1,0–2,0)</span> ' +
      '<span><i class="tier-swatch" style="background:#dc2626"></i>Nízká / pod prahem</span>',

    secProfileHeading: "7. 1D profil podobnosti podél Protein A (vůči Protein B)",
    secProfileHint:
      "Barvy křivek a pásem odrážejí prahy podobnosti jednotlivých metrik (zelená = vysoká, oranžová = střední/twilight, červená = nízká). Zlaté pruhy značí epitopy Protein A.",
    downloadProfileBtn: "Stáhnout PNG (porovnani_1d_profil_A.png)",
    profilePngName: "porovnani_1d_profil_A.png",
    secProfileBHeading: "8. 1D profil podobnosti podél Protein B (porovnání vůči Protein A)",
    secProfileBHint:
      "Symetrický profil podél sekvenční osy Protein B vůči Protein A s barevným odlišením prahů podobnosti. Zlaté pruhy vyznačují TM-align promítnuté epitopy z A; přerušované čáry vyznačují aktivní místa Protein B.",
    downloadProfileBBtn: "Stáhnout PNG (porovnani_1d_profil_B.png)",
    profileBPngName: "porovnani_1d_profil_B.png",
    profText: {
      title: (idA: string, idB: string, hasEpi: boolean) =>
        `1D profil podél Protein A (${idA}) vůči ${idB}${hasEpi ? " (zlatě = epitopy A)" : ""}`,
      titleB: (idB: string, idA: string, hasMappedEpi: boolean) =>
        `1D profil podél Protein B (${idB}) vůči ${idA}${hasMappedEpi ? " (zlatě = promítnuté epitopy A)" : ""}`,
      tierHighLegend: "Vysoká podobnost (nad prahem)",
      tierMidLegend: "Střední / twilight zóna",
      tierLowLegend: "Nízká / pod prahem",
      maxEnvelopeLegend: (partnerId: string) => `Max. v ${partnerId}`,
      ySeq: "BLOSUM62",
      yStruct: "3D blízkost (0–1)",
      yZerop: "0p Cα cos",
      yPlm: "pLM EBA Z",
      s1SeqIn: (p: string) => `Max. BLOSUM62 v ${p}`,
      s2Seq: "Zarovnaná pozice (SW)",
      s1StructIn: (p: string) => `Nejbližší Cα v ${p}`,
      s2Struct: "TM-align pár",
      s1ZeropIn: (p: string) => `Max. 0p Cα cos v ${p}`,
      s2Zerop: "0p Cα pár",
      s1PlmIn: (p: string) => `Max. EBA Z v ${p}`,
      s2Plm: "Lokální pLM zarovnání",
      plmEmpty: "pLM vrstva není aktivní nebo se počítá…",
      xAxis: (idA: string) => `Pozice rezidua v Protein A (${idA})`,
      xAxisB: (idB: string) => `Pozice rezidua v Protein B (${idB})`,
      tipHead: (aa: string, rn: number) => `Pozice A: ${aa}${rn}`,
      tipHeadB: (aa: string, rn: number) => `Pozice B: ${aa}${rn}`,
      tipMappedEpi: " • Epitop A (3D pár)",
      tipActiveSiteB: " • ⚡ Aktivní místo B",
      tipBody: (bMax: string, sSim: string, dNear: string, eba: string) =>
        `BLOSUM62: <b>${bMax}</b> | 3D blízkost: <b>${sSim}</b> (${dNear} Å) | pLM EBA Z: <b>${eba}</b>`,
    },

    summaryText: {
      l1: "1. Sekvence (BLOSUM62)",
      m1: "Globální sekvenční identita (vůči kratšímu)",
      i1: "Klasická shoda celé délky řetězců",
      m2: "Lokální sekvenční identita (Smith-Waterman)",
      i2: (score: number, sim: number) => `Skóre ${score.toFixed(1)}, podobnost ${sim.toFixed(1)} %`,
      l1fao: "1. Sekvence (FAO/WHO)",
      m3: "Max. identita v 80-AA okně / nejdelší shoda",
      i3: (pos: boolean, cnt6: number) =>
        `${pos ? "SPLŇUJE FAO/WHO (>=35 %)" : "NESPLŇUJE FAO/WHO (<35 %)"}; 6-AA shod: ${cnt6}`,
      l2: "2. 3D Struktura (TM-align)",
      m4: "TM-score (max / norm. A / norm. B)",
      i4: (same: boolean) => (same ? "Stejný 3D záhyb (>= 0.5)" : "Odlišný globální 3D záhyb (< 0.5)"),
      m5: "RMSD / zarovnaná délka / sekv. identita v 3D",
      i5: "Průměrná odchylka C-alfa atomů po překryvu",
      l3: "3. pLM (ESM-2)",
      m6: "Globální kosinová podobnost (mean-pooled)",
      l3eba: "3. pLM (ESM-2 / EBA)",
      m7: "Lokální pLM zarovnání (délka / EBA Z / kosinus)",
      i7: (spanA: string, spanB: string, ident: number) =>
        `Úsek A ${spanA}, B ${spanB} (sekv. identita ${ident.toFixed(1)} %)`,
      lCross: "Křížové srovnání",
      m8: "Korelace pLM EBA Z-skóre vs. 3D blízkost",
      i8: "Shoda jazykového modelu se skutečnou 3D geometrií",
      lEpi: "Epitopy Protein A",
      m9: "3D RMSD epitopů / podíl do 3 Å",
      i9: (aligned: number, total: number) => `Zarovnáno ${aligned} z ${total} epitopových reziduí`,
      l4Ec: "4. Enzym (UniProt EC/Rhea)",
      m10Ec: "Hierarchie EC / sdílené Rhea reakce",
      l4Act: "4. Enzym (Aktivní místa)",
      m11Act: "3D RMSD aktivních míst / konzervace AA",
      i11Act: (aligned: number, total: number) => `Zarovnáno ${aligned} z ${total} UniProt katalytických reziduí v A`,
      l2Zerop: "2b. 0p Cα (Boger & Doudna)",
      m12Zerop: "swrev3d / Cα LDDT / TM-path (zarovnání 0p)",
      i12Zerop: (foldP: number, sfamP: number, famP: number, passCrc: boolean) =>
        `SCOPe40 SVA: Fold ${(foldP * 100).toFixed(1)} %, Sfam ${(sfamP * 100).toFixed(1)} %, Fam ${(famP * 100).toFixed(1)} % • CRC α=0.10: ${passCrc ? "PROŠEL" : "pod prahem"}`,
      lCpr: "Konformní kalibrace (CPR)",
      m13Cpr: "Venn–Abers P(stejný záhyb) [p0–p1] / p-hodnota",
      i13Cpr: (passFdr: boolean, passFnr: boolean, lamFdr: number, isEmpirical = false) =>
        `${passFdr ? "VYSOKÁ JISTOTA (FDR ≤ 10 %)" : passFnr ? "KANDIDÁTNÍ ZÁSAH (FNR ≤ 10 %)" : "Pod prahem"} • λ_FDR=${Number.isFinite(lamFdr) ? lamFdr.toFixed(3) : "—"} • ${isEmpirical ? "empirické CSV" : "ilustrativní prior (neempirický)"}`,
    },

    limitsHeading: "Rozsah a známá omezení (Web vs. Python)",
    limitsHtml: `
      <div class="limits-grid">
        <ul>
          <li><strong>Pure-TS TM-align aproximace:</strong> Webová 3D superpozice používá vlastní TypeScript implementaci fragment-seeded Kabsch/DP zarovnání, nikoli nativní C++ <code>tmtools</code>. Viz <code>benchmarks/</code> pro měřenou shodu.</li>
          <li><strong>0p Cα tabulka:</strong> Prohlížeč používá 73-uzlovou tabulku SCOPe40 SVA pro <code>aa_weight=1.4</code>. Pro čistě geometrický režim (<code>aa_weight=0.0</code>) použijte Python CLI / Google Colab.</li>
          <li><strong>ESM-2 ONNX (<code>&gt;1022 AA</code> &amp; <code>logits_profile</code>):</strong> Sekvence delší než 1022 AA se ve webové verzi oříznou na prvních 1022 AA (Python používá překrývající se okna). Kompaktní model <code>Xenova/esm2_t6_8M_UR50D</code> vrací 33-dim MLM <code>logits</code> místo skrytých reprezentací (<code>last_hidden_state</code>).</li>
          <li><strong>Konformní kalibrace (CPR):</strong> Výchozí vestavěný prior je <em>ilustrativní parametrická křivka</em> (<code>n=400</code>), nikoli empirický benchmark. Distribučně nezávislé garance vyžadují nahrání vlastního empirického CSV (<code>score,label</code>).</li>
          <li><strong>Strukturní a API omezení:</strong> Predikce pro neuspořádané oblasti (IDRs / nízké pLDDT &lt; 50), multidoménové komplexy a NMR multi-modelové soubory mají omezenou platnost. Načítání závisí na dostupnosti externích API (UniProt, AlphaFold DB, RCSB PDB, Hugging Face).</li>
          <li><strong>Plná funkcionalita:</strong> Pro <code>ESM-C</code>, <code>ProstT5</code>, <code>ESM-IF1</code>, <code>CREEP</code>, dávkový screening a vlastní <code>0p</code> režimy použijte Python balík nebo <a href="https://colab.research.google.com/github/KarelBerka/protein-pair-compare/blob/main/Protein_Pair_Comparison_Sequence_Structure_pLM.ipynb" target="_blank" rel="noopener noreferrer">Google Colab notebook</a>.</li>
        </ul>
      </div>
    `,
    conformalCalLabel: "Volitelné empirické kalibrační CSV pro CPR (score,label)",
    conformalCalNone: "Výchozí ilustrativní prior (neempirický, n=400)",
    conformalCalLoaded: (name: string, n: number) => `Empirické CSV: ${name} (n=${n})`,
    limWarnTruncate: (lenA: number, lenB: number) =>
      `Omezení ESM-2 (web): Sekvence překračuje 1022 AA (A: ${lenA} AA, B: ${lenB} AA). Webový model vyhodnotil pouze prvních 1022 AA; pro plnou sekvenci s oknováním použijte Python CLI / Colab.`,
    limWarnLogits: (dim: number) =>
      `Poznámka k pLM (web): Vybraný ONNX model poskytuje ${dim}-dim MLM logits profil (nikoli skryté vrstvy last_hidden_state), proto se hodnoty EBA mohou lišit od plné Python verze.`,
    limWarnPrior:
      "Poznámka ke CPR: Konformní pravděpodobnosti používají ilustrativní parametrický prior (neempirický). Pro distribučně nezávislé garance nahrajte vlastní CSV (score,label).",

    interp: {
      crypticBadge: "KRYPTICKÁ 3D PODOBNOST",
      crypticText:
        "Podle pravidel FAO/WHO (< 35 % v 80 AA) jde o sekvenčně vzdálené proteiny, ale 3D struktura (TM-score >= 0.5) potvrzuje shodný prostorový záhyb. Zkontrolujte povrchové epitopy a sdílené motivy níže.",
      familyBadge: "SHODNÁ RODINA NA VŠECH ÚROVNÍCH",
      familyText:
        "Proteiny si jsou blízce podobné sekvenčně i strukturně. Pro posouzení klinické tolerance (např. oslí/velbloudí mléko vs. kravské) je klíčové sledovat lokální rozdíly přímo v epitopových smyčkách.",
      twilightBadge: "VZDÁLENÁ STRUKTURNÍ HOMOLOGIE (TWILIGHT ZONE)",
      twilightText:
        "Nízká globální sekvenční identita (< 30 %), avšak 3D superpozice (TM-score >= 0.5) potvrzuje konzervovaný prostorový záhyb.",
      homologBadge: "KONZERVOVANÉ HOMOLOGY",
      homologText:
        "Vysoká sekvenční i 3D strukturní podobnost (TM-score >= 0.5). Zkontrolujte lokální odchylky smyček a funkční rezidua v profilu níže.",
      plmBadge: "LOKÁLNÍ pLM MOTIV BEZ GLOBÁLNÍHO 3D ZÁHYBU",
      plmText:
        "Globální 3D struktura je odlišná (nebo je protein neuspořádaný), ale jazykový model ESM-2 detekuje lokálně podobné sekvenčně-biochemické motivy.",
      lowBadge: "NÍZKÁ GLOBÁLNÍ PODOBNOST",
      lowText:
        "Nízká globální podobnost napříč vrstvami; zaměřte se případně na jednotlivé lokální motivy v tabulce níže.",
      enzymeEcNote: (lbl: string) => `Enzym EC: ${lbl}.`,
      enzymeActNote: (cons: number, aligned: number, rmsd: number) =>
        `Geometrie aktivního místa: ${cons}/${aligned} konzervovaných reziduí (RMSD ${rmsd.toFixed(2)} Å).`,
      zeropNote: (foldP: number, sfamP: number, cprP: number, pval: number) =>
        `0p Cα SCOPe40: P(Fold)=${(foldP * 100).toFixed(1)} %, P(Sfam)=${(sfamP * 100).toFixed(1)} %; konformní CPR P=${cprP.toFixed(3)} (p=${pval.toFixed(3)}).`,
    },

    refsHeading: "Reference metod a databází (16 citací)",
    refsHtml: `
      <div class="refs-grid">
        <div>
          <h4>1. Sekvenční zarovnání &amp; FAO/WHO</h4>
          <ul>
            <li><strong>Needleman–Wunsch:</strong> Needleman, S. B. &amp; Wunsch, C. D. (1970). <em>J. Mol. Biol.</em>, 48(3), 443–453. <a href="https://doi.org/10.1016/0022-2836(70)90057-4" target="_blank" rel="noopener noreferrer">doi:10.1016/0022-2836(70)90057-4</a></li>
            <li><strong>Smith–Waterman:</strong> Smith, T. F. &amp; Waterman, M. S. (1981). <em>J. Mol. Biol.</em>, 147(1), 195–197. <a href="https://doi.org/10.1016/0022-2836(81)90087-5" target="_blank" rel="noopener noreferrer">doi:10.1016/0022-2836(81)90087-5</a></li>
            <li><strong>BLOSUM62:</strong> Henikoff, S. &amp; Henikoff, J. G. (1992). <em>PNAS</em>, 89(22), 10915–10919. <a href="https://doi.org/10.1073/pnas.89.22.10915" target="_blank" rel="noopener noreferrer">doi:10.1073/pnas.89.22.10915</a></li>
            <li><strong>FAO/WHO &amp; Codex (80-AA ≥35 %):</strong> FAO/WHO (2001) &amp; Codex Alimentarius Commission (2003), <code>CAC/GL 45-2003</code>.</li>
          </ul>
        </div>
        <div>
          <h4>2. 3D struktura, 0p Cα, CPR &amp; pLM</h4>
          <ul>
            <li><strong>TM-align &amp; TM-score:</strong> Zhang, Y. &amp; Skolnick, J. (2005). <em>Nucleic Acids Res.</em>, 33(7), 2302–2309. <a href="https://doi.org/10.1093/nar/gki524" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gki524</a></li>
            <li><strong>Práh TM-score ≥ 0,5:</strong> Xu, J. &amp; Zhang, Y. (2010). <em>Bioinformatics</em>, 26(7), 889–895. <a href="https://doi.org/10.1093/bioinformatics/btq066" target="_blank" rel="noopener noreferrer">doi:10.1093/bioinformatics/btq066</a></li>
            <li><strong>0p (zero-parameter Cα alignment):</strong> Boger, R. S. &amp; Doudna, J. A. (2026). <em>bioRxiv</em>. <a href="https://doi.org/10.64898/2026.12.03.771265" target="_blank" rel="noopener noreferrer">doi:10.64898/2026.12.03.771265</a></li>
            <li><strong>Conformal Protein Retrieval (CPR):</strong> Boger, R. S. et al. &amp; Doudna, J. A. (2025). <em>Nature Communications</em>, 16, 85. <a href="https://doi.org/10.1038/s41467-024-55676-y" target="_blank" rel="noopener noreferrer">doi:10.1038/s41467-024-55676-y</a></li>
            <li><strong>Venn–Abers prediktory:</strong> Vovk, V. &amp; Petej, I. (2014). <em>UAI 2014</em>. <a href="https://arxiv.org/abs/1211.0025" target="_blank" rel="noopener noreferrer">arXiv:1211.0025</a></li>
            <li><strong>ESM-2:</strong> Lin, Z. et al. (2023). <em>Science</em>, 379(6637), 1123–1130. <a href="https://doi.org/10.1126/science.ade2574" target="_blank" rel="noopener noreferrer">doi:10.1126/science.ade2574</a></li>
            <li><strong>EBA Z-skóre:</strong> Pantolini, L. et al. (2024). <em>Bioinformatics</em>, 40(1), btad786. <a href="https://doi.org/10.1093/bioinformatics/btad786" target="_blank" rel="noopener noreferrer">doi:10.1093/bioinformatics/btad786</a></li>
          </ul>
        </div>
        <div>
          <h4>3. Databáze &amp; vizualizace</h4>
          <ul>
            <li><strong>AlphaFold DB:</strong> Varadi, M. et al. (2024). <em>Nucleic Acids Res.</em>, 52(D1), D368–D375. <a href="https://doi.org/10.1093/nar/gkad1011" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gkad1011</a></li>
            <li><strong>UniProtKB:</strong> The UniProt Consortium (2025). <em>Nucleic Acids Res.</em>, 53(D1), D609–D617. <a href="https://doi.org/10.1093/nar/gkae1010" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gkae1010</a></li>
            <li><strong>Rhea (enzymové reakce):</strong> Bansal, P. et al. (2022). <em>Nucleic Acids Res.</em>, 50(D1), D693–D700. <a href="https://doi.org/10.1093/nar/gkab1016" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gkab1016</a></li>
            <li><strong>RCSB PDB:</strong> Berman, H. M. et al. (2000). <em>Nucleic Acids Res.</em>, 28(1), 235–242. <a href="https://doi.org/10.1093/nar/28.1.235" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/28.1.235</a></li>
            <li><strong>3Dmol.js:</strong> Rego, N. &amp; Koes, D. (2015). <em>Bioinformatics</em>, 31(8), 1322–1324. <a href="https://doi.org/10.1093/bioinformatics/btu829" target="_blank" rel="noopener noreferrer">doi:10.1093/bioinformatics/btu829</a></li>
          </ul>
        </div>
      </div>
    `,

    footerHtml:
      'Projekt <strong>protein-pair-compare</strong> • Výpočty probíhají lokálně ve vašem prohlížeči (data z UniProt, AlphaFold DB, RCSB PDB a Hugging Face ONNX). Pro velké modely (<code>esm2_t33_650M</code>) a dávkový screening využijte <a href="https://colab.research.google.com/github/KarelBerka/protein-pair-compare/blob/main/Protein_Pair_Comparison_Sequence_Structure_pLM.ipynb" target="_blank" rel="noopener noreferrer">Google Colab notebook</a>.<br />Poděkování společnosti <strong>Google</strong> za udělení <strong>výzkumného přístupu ke Google AI Ultra</strong> (Google Antigravity / Gemini) a za <strong>Google Colab</strong>, a také <strong>Google DeepMind / EMBL-EBI</strong> (AlphaFold DB).',

    explanations: {
      globalSeqId: {
        title: "Globální sekvenční identita",
        body: "Podíl shodných aminokyselin z globálního zarovnání Needleman–Wunsch (BLOSUM62, open=-10, extend=-0.5) vztažený k délce kratšího proteinu.",
      },
      localSeqId: {
        title: "Lokální sekvenční identita (SW)",
        body: "Identita v nejlépe skórujícím souvislém úseku podle Smith–Watermanova algoritmu (BLOSUM62). Odhalí konzervovanou doménu i u jinak odlišných proteinů.",
      },
      faoWho80: {
        title: "Pravidlo FAO/WHO (80-AA okno) a k-mery",
        body: "Regulační test zkřížené reaktivity alergenů (FAO/WHO 2001, Codex 2003): shoda >= 35 % v libovolném klouzavém 80-AA okně (včetně mezer ve jmenovateli) a přesné shody 6–8 AA peptidů.",
      },
      tmScore: {
        title: "3D strukturní TM-score",
        body: "Délkově nezávislá míra shody 3D záhybu (Zhang & Skolnick 2005), normalizovaná vůči A i B. < 0.17 = náhodná shoda, >= 0.50 = stejný globální 3D záhyb, 1.00 = totožná struktura.",
      },
      rmsd3d: {
        title: "3D RMSD a zarovnaná délka",
        body: "Střední kvadratická odchylka Cα atomů (Å) přes TM-align zarovnané páry reziduí. Menší RMSD při vysoké zarovnané délce znamená těsnější prostorové překrytí páteře.",
      },
      plmGlobalCos: {
        title: "Globální pLM kosinová podobnost",
        body: "Kosinová podobnost průměrovaných per-residue vektorů z ESM-2. Veřejné Xenova ONNX exporty vrací 33-dim MLM log-odds profil (má vysoký globální základ; lokální shodu vyostří až EBA Z-skóre).",
      },
      plmLocalEba: {
        title: "Lokální pLM zarovnání (EBA Z-skóre)",
        body: "Smith–Watermanovo zarovnání nad maticí EBA Z-skóre (Pantolini et al. 2024), které normalizuje řádkové i sloupcové pozadí a odhaluje motivy v tzv. twilight zóně (Z >= 2.0 silný signál).",
      },
      corrEbaStruct: {
        title: "Korelace pLM EBA vs. 3D blízkost",
        body: "Pearsonův korelační koeficient r mezi strukturní blízkostí 1/(1+(d/5)²) a EBA Z-skóre na TM-align párech. Měří, nakolik čistě sekvenční ESM-2 vystihl reálnou 3D geometrii.",
      },
      epitopeRmsd: {
        title: "3D RMSD epitopů Protein A",
        body: "Prostorová odchylka Cα atomů (Å) a podíl reziduí do 3 Å specificky v oblasti vyznačených IgE epitopů. Klíčové pro odlišení klinické zkřížené reaktivity od tolerance.",
      },
      enzymeEc: {
        title: "Enzymová klasifikace EC a reakce Rhea",
        body: "Porovnání hierarchie EC čísel (úrovně L0–L4: třída až konkrétní substrát) a sdílených biochemických reakcí Rhea z UniProtu mezi Proteinem A a B.",
      },
      enzymeActiveSite: {
        title: "3D geometrie aktivního místa",
        body: "Cα RMSD (Å) a procento konzervovaných aminokyselin v UniProtem anotovaných katalytických / aktivních místech po 3D superpozici TM-align.",
      },
      zerop0p: {
        title: "0p bezparametrické Cα zarovnání (Boger & Doudna 2026)",
        body: "Netrénované 55D geometrické deskriptory pouze z Cα atomů, afinní Smith–Waterman s obráceným dotazem (decoy) a 3D přeskórování swrev3d = max(0, fwd−rev)·√(LDDT·TM) kalibrované na SCOPe40 SVA (pravděpodobnost Fold / Superfamily / Family) a Stage-2 CRC.",
      },
      conformalCpr: {
        title: "Konformní kalibrace (CPR / Venn–Abers, Doudna lab 2025)",
        body: "Venn–Abers interval spolehlivosti [p0, p1], konformní p-hodnota vůči negativům a striktní Learn-Then-Test (LTT) práh pro FDR / FNR ≤ 10 %. Bez nahraného empirického CSV jde pouze o ilustrativní parametrický prior (neempirický).",
      },
      motifEbaZ: {
        title: "Průměrné EBA Z-skóre motivu",
        body: "Průměrná hodnota EBA Z-skóre podél diagonálního okna kandidátního motivu. Vyšší hodnota znamená výraznější kontextovou podobnost v prostoru jazykového modelu ESM-2.",
      },
      motifCos: {
        title: "Průměrná kosinová podobnost",
        body: "Průměrná kosinová podobnost vektorů ESM-2 na spárovaných pozicích uvnitř tohoto okna motivu.",
      },
      motifSeqId: {
        title: "Sekvenční identita v motivu",
        body: "Procento přesně shodných aminokyselin mezi úsekem A a úsekem B v tomto okně motivu.",
      },
      motifDist3d: {
        title: "Průměrná 3D vzdálenost v motivu",
        body: "Průměrná vzdálenost Cα atomů (Å) mezi odpovídajícími pozicemi motivu po 3D superpozici TM-align. Hodnoty pod 3 Å značí těsný prostorový překryv.",
      },
      motifEpiOverlap: {
        title: "Překryv motivu s epitopy A",
        body: "Počet reziduí v úseku Protein A, která spadají do zadaných epitopových oblastí.",
      },
    } satisfies Record<ExplanationKey, { title: string; body: string }>,
  },

  en: {
    docTitle: "Pairwise Protein Comparison: Sequence vs. 3D Structure vs. pLM (ESM-2)",
    eyebrow: "Protein Pair Compare • 100% Client-Side Bioinformatics App",
    heroTitle: "Pairwise Protein Comparison: Sequence vs. 3D Structure vs. pLM (ESM-2)",
    heroSubtitle:
      "Concurrent three-layer analysis directly in your browser: BLOSUM62 + FAO/WHO rules, 3D TM-align superposition, and ESM-2 + EBA Z-score.",
    openColab: "Open in Google Colab ↗",
    tabCompare: "Compare",
    tabDocs: "Documentation",

    presetsHeading: "Benchmark Protein Pairs (Allergens & Enzymes)",
    presetsHint: "Click to load pair parameters and matching mode switches",
    moreExamples: (n: number) => `More examples (+${n})`,
    lessExamples: "Show fewer examples",

    inputsHeading: "1. Protein Inputs & Parameters",
    inputsHintHtml:
      'UniProt ID (AlphaFold DB), PDB code + chain (e.g. <code>2R56:A</code>), or custom <code>.pdb</code>/<code>.cif</code> upload',
    protAHeading: "Protein A (reference)",
    protBHeading: "Protein B (target)",
    labelIdent: "Identifier (UniProt / PDB:chain)",
    labelProtAName: "Protein A label",
    labelProtBName: "Protein B label",
    namePlaceholder: "Auto-loaded from file / UniProt",
    nameLoadingPlaceholder: "Loading name from file…",
    labelLocalFile: "Optional local file (.pdb / .cif)",
    noFile: "No file (fetched automatically)",
    loadedFile: (name: string, kb: number) => `Loaded: ${name} (${kb} kB)`,
    modeEpitopeLabel: "Epitope & Allergenicity mode (FAO/WHO)",
    modeEpitopeHint: "80-AA window (≥35%), exact 6/8-AA peptides, and epitope 3D RMSD",
    modeEnzymeLabel: "Enzyme mode (UniProt EC, Rhea & active sites)",
    modeEnzymeHint: "EC hierarchy depth (L0–L4), shared Rhea reactions, and catalytic-site 3D RMSD",
    modeZeropLabel: "0p Cα & Conformal Calibration (Doudna lab)",
    modeZeropHint: "Zero-parameter 0p Cα model (SCOPe40 P(Fold/Sfam)) + Venn–Abers interval & p-value",
    labelEpitopesA: "Epitopes on Protein A (1-based ranges)",
    labelMotifWindow: "Motif window length (AA)",
    labelPlmModel: "In-browser pLM model (ESM-2 ONNX)",
    modelOpts: {
      t6: "Xenova/esm2_t6_8M_UR50D (Fast, ~8 MB)",
      t12: "Xenova/esm2_t12_35M_UR50D (Recommended, ~33 MB)",
      t30: "Xenova/esm2_t30_150M_UR50D (High accuracy, ~145 MB – WebGPU)",
      off: "Disabled (Sequence + 3D structure only)",
    },
    labelTrimSignal: "Trim UniProt signal peptide (mature chain numbering)",
    runBtn: "Run 3-Layer Comparison",

    statusFetching: "Fetching and parsing 3D structures (UniProt / AlphaFold / RCSB)…",
    statusSeqStruct: "Computing Layer 1 (BLOSUM62 + FAO/WHO) and Layer 2 (TM-align)…",
    statusDoneNoPlm: "Done (Layers 1 and 2 finished; pLM is disabled).",
    statusInitWorker: (model: string) => `Initializing pLM Worker (${model})…`,
    statusPlmErr: (msg: string) =>
      `pLM computation (ESM-2) failed: ${msg}. Sequence and 3D results remain valid.`,
    statusDonePlmErr: "Completed with an error in the pLM layer.",
    statusDoneAll: (backend: string) => `Done (all 3 layers completed • ${backend}).`,
    statusAborted: "Computation aborted due to an error.",

    secInfoHeading: "2. Loaded Structures & Interpretation",
    roleA: "Protein A (reference)",
    roleB: "Protein B (target)",
    metaSource: "Source:",
    metaOrganism: "Organism:",
    metaChainLen: "Chain / length:",
    metaSignal: "Signal peptide:",
    metaSignalRemoved: (n: number) => `trimmed ${n} AA`,
    metaNo: "No",
    metaPlddt: "Mean pLDDT / B:",
    metaEc: "EC number:",
    metaActiveSites: "Active sites (UniProt):",
    metaNone: "—",

    kpiSeqLabel: "Sequence identity",
    kpiSeqSub: (pct: number, pos: boolean) => `FAO/WHO 80-AA: ${pct.toFixed(1)}% (${pos ? "POS." : "neg."})`,
    kpiSeqSubGeneral: (localPct: number, score: number) => `Local SW: ${localPct.toFixed(1)}% (score ${score.toFixed(0)})`,
    kpiTmLabel: "3D TM-score (max)",
    kpiTmSub: (rmsd: number, len: number) => `RMSD ${rmsd.toFixed(2)} Å • ${len} AA`,
    kpiPlmLabel: "pLM EBA Z-score (local)",
    kpiPlmWaiting: "Waiting for ESM-2 / off",
    kpiPlmCorr: (r: number) => `r vs 3D = ${Number.isNaN(r) ? "N/A" : r.toFixed(3)}`,
    kpiEpiLabel: "Epitope 3D RMSD (A)",
    kpiEpiNone: "No epitopes specified",
    kpiEpiSub: (aligned: number, total: number, pct3: number) =>
      `${aligned}/${total} res. (${pct3.toFixed(0)}% <= 3 Å)`,
    kpiEcLabel: "Enzyme EC match",
    kpiEcUnannotated: "EC unannotated",
    kpiEcSub: (pair: string, sharedRhea: number) => `${pair} • ${sharedRhea} shared Rhea`,
    kpiActLabel: "Active-site 3D RMSD",
    kpiActNone: "No UniProt active sites",
    kpiActSub: (cons: number, aligned: number, pct: number) => `${cons}/${aligned} conserved (${pct.toFixed(0)}%)`,
    kpiZeropLabel: "0p Cα P(Fold) / SCOPe40",
    kpiZeropSub: (sfamP: number, lddt: number, sw: number) => `Sfam ${(sfamP * 100).toFixed(1)}% • LDDT ${lddt.toFixed(2)} • ${sw.toFixed(0)}`,
    kpiCprLabel: "Conformal P (Venn–Abers)",
    kpiCprSub: (p0: number, p1: number, pval: number) => `[${p0.toFixed(2)}–${p1.toFixed(2)}] • p=${pval.toFixed(3)}`,
    ecMatchLabel: (level: number | null, topClassCode: string | null) => {
      if (level === null) return "Unannotated (EC missing for one or both proteins)";
      const names: Record<number, string> = {
        4: "Exact EC match (Level 4/4)",
        3: "Same sub-subclass (Level 3/4)",
        2: "Same subclass (Level 2/4)",
        1: "Same EC class (Level 1/4)",
        0: "Different EC class (Level 0/4)",
      };
      const clsNames: Record<string, string> = {
        "1": "Oxidoreductases",
        "2": "Transferases",
        "3": "Hydrolases",
        "4": "Lyases",
        "5": "Isomerases",
        "6": "Ligases",
        "7": "Translocases",
      };
      const base = names[level] ?? "Unknown";
      return level >= 1 && topClassCode && clsNames[topClassCode] ? `${base} — ${clsNames[topClassCode]}` : base;
    },

    secSummaryHeading: "3. Multi-Layer Comparative Summary Table",
    exportSummaryBtn: "Export CSV (metrics_summary.csv)",
    summaryCsvName: "metrics_summary.csv",
    summaryCols: ["Layer", "Metric", "Value", "Interpretation"],

    secViewerHeading: "4. Interactive 3D Structural Overlay (TM-align Superposition)",
    toggleEpitopes: "Epitopes A",
    toggleActiveSites: "Active sites A",
    toggleMotif: "Active pLM motif",
    reset3dBtn: "Reset view",
    downloadPdbBtn: "Download superposed PDB",
    legendProtA: "Protein A",
    legendProtB: "Protein B",
    legendEpiA: (n: number) => `Epitopes A (${n} res.)`,
    legendActiveSitesA: (n: number) => `Active sites A (${n} res.)`,
    legendMotifA: (rank: number, span: string) => `Motif #${rank} A (${span})`,
    legendMotifB: (rank: number, span: string) => `Motif #${rank} B (${span})`,

    secMotifsHeading: "5. Top-5 Candidate Shared Motifs (EBA Z-Score)",
    secMotifsHint: "Click any row to highlight that motif directly in the 3D viewer above.",
    exportMotifsBtn: "Export CSV (candidate_motifs.csv)",
    motifsCsvName: "candidate_motifs.csv",
    motifsCols: [
      "#",
      "Span A",
      "Sequence A",
      "Span B",
      "Sequence B",
      "Mean EBA Z",
      "Cosine",
      "Seq. id. (%)",
      "3D dist. (Å)",
      "Epitope A",
    ],
    motifsCsvCols: [
      "Rank",
      "Span A",
      "Sequence A",
      "Span B",
      "Sequence B",
      "Mean EBA Z-score",
      "Mean Cosine Sim.",
      "Seq. Identity (%)",
      "Mean 3D Distance (Å)",
      "Epitope A Overlap",
    ],
    motifsOffMsg: "pLM analysis is disabled (select an ESM-2 model to compute motifs).",
    motifsRunningMsg: (model: string) => `Running ESM-2 model (${model}) in browser…`,
    motifsNotComputed: "pLM layer has not been computed yet.",
    motifsErrMsg: (err: string) => `ESM-2 error: ${err}`,
    motifsMetaLine: (model: string, kind: string, backend: string) =>
      `Model ${model} • ${kind} • ${backend}. Click a row to highlight the motif in the 3D viewer.`,
    kindHidden: (dim: number) => `hidden state (${dim}-dim)`,
    kindLogits: (dim: number) => `ONNX MLM log-odds profile (${dim}-dim)`,

    secMatricesHeading: "6. Three Similarity Matrices (Sequence × 3D Structure × pLM EBA)",
    secMatricesHint: "Hover over any cell for a synchronized readout across all three layers.",
    downloadMatricesBtn: "Download PNG (comparison_3_matrices.png)",
    matricesPngName: "comparison_3_matrices.png",
    matTitles: {
      seq: "1. Sequence (BLOSUM62)",
      seqSub: (pct: number) => `Global identity: ${pct.toFixed(1)}%`,
      seqPath: "Local SW",
      struct: "2. 3D Structure (TM-align)",
      structSub: (tm: number, rmsd: number) => `TM-score: ${tm.toFixed(3)}, RMSD: ${rmsd.toFixed(2)} Å`,
      structPath: "TM-align path",
      plm: "3. pLM Embeddings (ESM-2 EBA)",
      plmSub: (eba: number) => `Mean EBA Z: ${eba.toFixed(2)}`,
      plmWaiting: "Waiting for ESM-2 / disabled",
      plmPath: "Local pLM",
      plmEmptyBox: "pLM layer is not available yet",
      axisB: (id: string) => `Protein B: ${id} (residues)`,
      axisA: (id: string) => `Protein A: ${id} (residues)`,
      tipEpi: " • Epitope A",
      tipActiveSite: " • ⚡ Active site A",
      tipBody: (blosum: string, dist: string, eba: string) =>
        `BLOSUM62: <b>${blosum}</b> | 3D distance: <b>${dist} Å</b> | pLM EBA Z: <b>${eba}</b>`,
    },

    thresholdLegendHtml:
      '<strong>Similarity threshold color scale:</strong> ' +
      '<span><i class="tier-swatch" style="background:#059669"></i>High / above threshold (Seq ≥ 35%, TM ≥ 0.50, RMSD ≤ 2.5 Å, 0p/CPR P ≥ 80%, EBA Z ≥ 2.0, EC L3–4)</span> ' +
      '<span><i class="tier-swatch" style="background:#d97706"></i>Moderate / twilight (Seq 20–35%, TM 0.17–0.50, RMSD 2.5–4.5 Å, P 50–80%, Z 1.0–2.0)</span> ' +
      '<span><i class="tier-swatch" style="background:#dc2626"></i>Low / below threshold</span>',

    secProfileHeading: "7. 1D Similarity Profile Along Protein A (vs. Protein B)",
    secProfileHint:
      "Curve colors and shaded bands reflect each metric's similarity thresholds (green = high, amber = moderate/twilight, red = low). Gold bands mark Protein A epitopes.",
    downloadProfileBtn: "Download PNG (comparison_1d_profile_A.png)",
    profilePngName: "comparison_1d_profile_A.png",
    secProfileBHeading: "8. 1D Similarity Profile Along Protein B (Comparison vs. Protein A)",
    secProfileBHint:
      "Symmetric per-residue view along Protein B's sequence axis against Protein A, colored by similarity thresholds. Gold bands show TM-aligned Protein A epitopes; dashed amber lines show Protein B UniProt active sites.",
    downloadProfileBBtn: "Download PNG (comparison_1d_profile_B.png)",
    profileBPngName: "comparison_1d_profile_B.png",
    profText: {
      title: (idA: string, idB: string, hasEpi: boolean) =>
        `1D profile along Protein A (${idA}) vs. ${idB}${hasEpi ? " (gold = Protein A epitopes)" : ""}`,
      titleB: (idB: string, idA: string, hasMappedEpi: boolean) =>
        `1D profile along Protein B (${idB}) vs. ${idA}${hasMappedEpi ? " (gold = mapped Protein A epitopes)" : ""}`,
      tierHighLegend: "High similarity (above cutoff)",
      tierMidLegend: "Moderate / twilight zone",
      tierLowLegend: "Low / below cutoff",
      maxEnvelopeLegend: (partnerId: string) => `Max in ${partnerId}`,
      ySeq: "BLOSUM62",
      yStruct: "3D proximity (0–1)",
      yZerop: "0p Cα cos",
      yPlm: "pLM EBA Z",
      s1SeqIn: (p: string) => `Max BLOSUM62 in ${p}`,
      s2Seq: "Aligned position (SW)",
      s1StructIn: (p: string) => `Nearest Cα in ${p}`,
      s2Struct: "TM-align pair",
      s1ZeropIn: (p: string) => `Max 0p Cα cos in ${p}`,
      s2Zerop: "0p Cα pair",
      s1PlmIn: (p: string) => `Max EBA Z in ${p}`,
      s2Plm: "Local pLM alignment",
      plmEmpty: "pLM layer is inactive or computing…",
      xAxis: (idA: string) => `Residue position in Protein A (${idA})`,
      xAxisB: (idB: string) => `Residue position in Protein B (${idB})`,
      tipHead: (aa: string, rn: number) => `Position A: ${aa}${rn}`,
      tipHeadB: (aa: string, rn: number) => `Position B: ${aa}${rn}`,
      tipMappedEpi: " • Epitope A (3D pair)",
      tipActiveSiteB: " • ⚡ Active site B",
      tipBody: (bMax: string, sSim: string, dNear: string, eba: string) =>
        `BLOSUM62: <b>${bMax}</b> | 3D proximity: <b>${sSim}</b> (${dNear} Å) | pLM EBA Z: <b>${eba}</b>`,
    },

    summaryText: {
      l1: "1. Sequence (BLOSUM62)",
      m1: "Global sequence identity (vs. shorter)",
      i1: "Full-length sequence identity",
      m2: "Local sequence identity (Smith-Waterman)",
      i2: (score: number, sim: number) => `Score ${score.toFixed(1)}, similarity ${sim.toFixed(1)}%`,
      l1fao: "1. Sequence (FAO/WHO)",
      m3: "Max 80-AA window identity / longest exact match",
      i3: (pos: boolean, cnt6: number) =>
        `${pos ? "MEETS FAO/WHO (>=35%)" : "BELOW FAO/WHO (<35%)"}; 6-AA matches: ${cnt6}`,
      l2: "2. 3D Structure (TM-align)",
      m4: "TM-score (max / norm. A / norm. B)",
      i4: (same: boolean) => (same ? "Same 3D fold (>= 0.5)" : "Different global 3D fold (< 0.5)"),
      m5: "RMSD / aligned length / 3D seq. identity",
      i5: "Mean C-alpha deviation after superposition",
      l3: "3. pLM (ESM-2)",
      m6: "Global cosine similarity (mean-pooled)",
      l3eba: "3. pLM (ESM-2 / EBA)",
      m7: "Local pLM alignment (length / EBA Z / cosine)",
      i7: (spanA: string, spanB: string, ident: number) =>
        `Span A ${spanA}, B ${spanB} (seq. identity ${ident.toFixed(1)}%)`,
      lCross: "Cross-layer",
      m8: "Correlation: pLM EBA Z-score vs. 3D proximity",
      i8: "Agreement of language model with 3D geometry",
      lEpi: "Protein A Epitopes",
      m9: "Epitope 3D RMSD / fraction <= 3 Å",
      i9: (aligned: number, total: number) => `Aligned ${aligned} of ${total} epitope residues`,
      l4Ec: "4. Enzyme (UniProt EC/Rhea)",
      m10Ec: "EC hierarchy match / shared Rhea reactions",
      l4Act: "4. Enzyme (Active Sites)",
      m11Act: "Active-site 3D RMSD / AA conservation",
      i11Act: (aligned: number, total: number) => `Aligned ${aligned} of ${total} UniProt catalytic residues in A`,
      l2Zerop: "2b. 0p Cα (Boger & Doudna)",
      m12Zerop: "swrev3d / Cα LDDT / TM-path (0p alignment)",
      i12Zerop: (foldP: number, sfamP: number, famP: number, passCrc: boolean) =>
        `SCOPe40 SVA: Fold ${(foldP * 100).toFixed(1)}%, Sfam ${(sfamP * 100).toFixed(1)}%, Fam ${(famP * 100).toFixed(1)}% • CRC α=0.10: ${passCrc ? "PASS" : "below threshold"}`,
      lCpr: "Conformal Calibration (CPR)",
      m13Cpr: "Venn–Abers P(same fold) [p0–p1] / p-value",
      i13Cpr: (passFdr: boolean, passFnr: boolean, lamFdr: number, isEmpirical = false) =>
        `${passFdr ? "HIGH-CONFIDENCE HIT (FDR ≤ 10%)" : passFnr ? "CANDIDATE HIT (FNR ≤ 10%)" : "Below threshold"} • λ_FDR=${Number.isFinite(lamFdr) ? lamFdr.toFixed(3) : "—"} • ${isEmpirical ? "empirical CSV" : "illustrative prior (non-empirical)"}`,
    },

    limitsHeading: "Scope & Known Limitations (Web vs. Python)",
    limitsHtml: `
      <div class="limits-grid">
        <ul>
          <li><strong>Pure-TS TM-align approximation:</strong> Browser 3D superposition uses a TypeScript fragment-seeded Kabsch/DP heuristic rather than C++ <code>tmtools</code>. See <code>benchmarks/</code> for measured parity metrics.</li>
          <li><strong>0p Cα table:</strong> The web app uses a compact 73-knot SCOPe40 SVA lookup for <code>aa_weight=1.4</code>. For pure geometry mode (<code>aa_weight=0.0</code>), use the Python CLI / Google Colab.</li>
          <li><strong>ESM-2 ONNX (<code>&gt;1022 AA</code> &amp; <code>logits_profile</code>):</strong> Sequences longer than 1022 AA are truncated in the browser (Python uses overlapping windows). Compact model <code>Xenova/esm2_t6_8M_UR50D</code> outputs 33-dim MLM <code>logits</code> instead of <code>last_hidden_state</code>.</li>
          <li><strong>Conformal Calibration (CPR):</strong> The built-in default prior is an <em>illustrative parametric curve</em> (<code>n=400</code>), not an empirical benchmark. Distribution-free finite-sample guarantees require uploading an empirical calibration CSV (<code>score,label</code>).</li>
          <li><strong>Structural &amp; API boundaries:</strong> Accuracy degrades on intrinsically disordered regions (low pLDDT &lt; 50), multidomain rearrangements, and multi-model NMR ensembles. Fetching depends on live external APIs (UniProt, AlphaFold DB, RCSB PDB, Hugging Face).</li>
          <li><strong>Full feature set:</strong> For <code>ESM-C</code>, <code>ProstT5</code>, <code>ESM-IF1</code>, <code>CREEP</code>, batch screening, and full zero-shot ΔLLR, use the Python package or <a href="https://colab.research.google.com/github/KarelBerka/protein-pair-compare/blob/main/Protein_Pair_Comparison_Sequence_Structure_pLM.ipynb" target="_blank" rel="noopener noreferrer">Google Colab notebook</a>.</li>
        </ul>
      </div>
    `,
    conformalCalLabel: "Optional empirical CPR calibration CSV (score,label)",
    conformalCalNone: "Default illustrative prior (non-empirical, n=400)",
    conformalCalLoaded: (name: string, n: number) => `Empirical CSV: ${name} (n=${n})`,
    limWarnTruncate: (lenA: number, lenB: number) =>
      `ESM-2 web limitation: Input exceeds 1022 AA (A: ${lenA} AA, B: ${lenB} AA). Only the first 1022 AA were embedded in-browser; use Python CLI / Colab for windowed full-length embeddings.`,
    limWarnLogits: (dim: number) =>
      `pLM web note: Selected ONNX model exposes a ${dim}-dim MLM logits profile (not last_hidden_state), so EBA Z-scores may differ from the Python package.`,
    limWarnPrior:
      "CPR note: Conformal probabilities currently use the illustrative parametric prior (non-empirical). Upload a domain-specific calibration CSV (score,label) for distribution-free guarantees.",

    interp: {
      crypticBadge: "CRYPTIC 3D SIMILARITY",
      crypticText:
        "According to FAO/WHO rules (< 35% in 80 AA) these proteins are sequence-divergent, yet 3D structure (TM-score >= 0.5) confirms a shared spatial fold. Inspect surface epitopes and candidate shared motifs below.",
      familyBadge: "CONSERVED FAMILY ACROSS ALL LAYERS",
      familyText:
        "The proteins share high sequence and 3D structural similarity. To evaluate clinical cross-reactivity vs. tolerance (e.g., donkey/camel vs. cow milk), focus on local substitutions within the epitope loops.",
      twilightBadge: "TWILIGHT-ZONE / REMOTE 3D HOMOLOGY",
      twilightText:
        "Low global sequence identity (< 30%), yet 3D superposition (TM-score >= 0.5) confirms a conserved spatial fold.",
      homologBadge: "CONSERVED HOMOLOGS",
      homologText:
        "High sequence and 3D structural similarity (TM-score >= 0.5). Inspect local loop deviations and functional residues along the profile below.",
      plmBadge: "LOCAL pLM MOTIF WITHOUT GLOBAL 3D FOLD",
      plmText:
        "Global 3D fold differs (or the protein is intrinsically disordered), yet the ESM-2 language model detects locally conserved sequence-biochemical motifs.",
      lowBadge: "LOW GLOBAL SIMILARITY",
      lowText:
        "Low global similarity across layers; inspect individual local motifs in the table below if relevant.",
      enzymeEcNote: (lbl: string) => `Enzyme EC: ${lbl}.`,
      enzymeActNote: (cons: number, aligned: number, rmsd: number) =>
        `Active-site geometry: ${cons}/${aligned} conserved residues (RMSD ${rmsd.toFixed(2)} Å).`,
      zeropNote: (foldP: number, sfamP: number, cprP: number, pval: number) =>
        `0p Cα SCOPe40: P(Fold)=${(foldP * 100).toFixed(1)}%, P(Sfam)=${(sfamP * 100).toFixed(1)}%; Conformal CPR P=${cprP.toFixed(3)} (p=${pval.toFixed(3)}).`,
    },

    refsHeading: "Method & Database References (16 citations)",
    refsHtml: `
      <div class="refs-grid">
        <div>
          <h4>1. Sequence Alignment &amp; FAO/WHO</h4>
          <ul>
            <li><strong>Needleman–Wunsch:</strong> Needleman, S. B. &amp; Wunsch, C. D. (1970). <em>J. Mol. Biol.</em>, 48(3), 443–453. <a href="https://doi.org/10.1016/0022-2836(70)90057-4" target="_blank" rel="noopener noreferrer">doi:10.1016/0022-2836(70)90057-4</a></li>
            <li><strong>Smith–Waterman:</strong> Smith, T. F. &amp; Waterman, M. S. (1981). <em>J. Mol. Biol.</em>, 147(1), 195–197. <a href="https://doi.org/10.1016/0022-2836(81)90087-5" target="_blank" rel="noopener noreferrer">doi:10.1016/0022-2836(81)90087-5</a></li>
            <li><strong>BLOSUM62:</strong> Henikoff, S. &amp; Henikoff, J. G. (1992). <em>PNAS</em>, 89(22), 10915–10919. <a href="https://doi.org/10.1073/pnas.89.22.10915" target="_blank" rel="noopener noreferrer">doi:10.1073/pnas.89.22.10915</a></li>
            <li><strong>FAO/WHO &amp; Codex (80-AA ≥35%):</strong> FAO/WHO (2001) &amp; Codex Alimentarius Commission (2003), <code>CAC/GL 45-2003</code>.</li>
          </ul>
        </div>
        <div>
          <h4>2. 3D Structure, 0p Cα, CPR &amp; pLM</h4>
          <ul>
            <li><strong>TM-align &amp; TM-score:</strong> Zhang, Y. &amp; Skolnick, J. (2005). <em>Nucleic Acids Res.</em>, 33(7), 2302–2309. <a href="https://doi.org/10.1093/nar/gki524" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gki524</a></li>
            <li><strong>TM-score ≥ 0.5 threshold:</strong> Xu, J. &amp; Zhang, Y. (2010). <em>Bioinformatics</em>, 26(7), 889–895. <a href="https://doi.org/10.1093/bioinformatics/btq066" target="_blank" rel="noopener noreferrer">doi:10.1093/bioinformatics/btq066</a></li>
            <li><strong>0p (zero-parameter Cα alignment):</strong> Boger, R. S. &amp; Doudna, J. A. (2026). <em>bioRxiv</em>. <a href="https://doi.org/10.64898/2026.12.03.771265" target="_blank" rel="noopener noreferrer">doi:10.64898/2026.12.03.771265</a></li>
            <li><strong>Conformal Protein Retrieval (CPR):</strong> Boger, R. S. et al. &amp; Doudna, J. A. (2025). <em>Nature Communications</em>, 16, 85. <a href="https://doi.org/10.1038/s41467-024-55676-y" target="_blank" rel="noopener noreferrer">doi:10.1038/s41467-024-55676-y</a></li>
            <li><strong>Venn–Abers Predictors:</strong> Vovk, V. &amp; Petej, I. (2014). <em>UAI 2014</em>. <a href="https://arxiv.org/abs/1211.0025" target="_blank" rel="noopener noreferrer">arXiv:1211.0025</a></li>
            <li><strong>ESM-2:</strong> Lin, Z. et al. (2023). <em>Science</em>, 379(6637), 1123–1130. <a href="https://doi.org/10.1126/science.ade2574" target="_blank" rel="noopener noreferrer">doi:10.1126/science.ade2574</a></li>
            <li><strong>EBA Z-score:</strong> Pantolini, L. et al. (2024). <em>Bioinformatics</em>, 40(1), btad786. <a href="https://doi.org/10.1093/bioinformatics/btad786" target="_blank" rel="noopener noreferrer">doi:10.1093/bioinformatics/btad786</a></li>
          </ul>
        </div>
        <div>
          <h4>3. Databases &amp; Visualization</h4>
          <ul>
            <li><strong>AlphaFold DB:</strong> Varadi, M. et al. (2024). <em>Nucleic Acids Res.</em>, 52(D1), D368–D375. <a href="https://doi.org/10.1093/nar/gkad1011" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gkad1011</a></li>
            <li><strong>UniProtKB:</strong> The UniProt Consortium (2025). <em>Nucleic Acids Res.</em>, 53(D1), D609–D617. <a href="https://doi.org/10.1093/nar/gkae1010" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gkae1010</a></li>
            <li><strong>Rhea (enzyme reactions):</strong> Bansal, P. et al. (2022). <em>Nucleic Acids Res.</em>, 50(D1), D693–D700. <a href="https://doi.org/10.1093/nar/gkab1016" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gkab1016</a></li>
            <li><strong>RCSB PDB:</strong> Berman, H. M. et al. (2000). <em>Nucleic Acids Res.</em>, 28(1), 235–242. <a href="https://doi.org/10.1093/nar/28.1.235" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/28.1.235</a></li>
            <li><strong>3Dmol.js:</strong> Rego, N. &amp; Koes, D. (2015). <em>Bioinformatics</em>, 31(8), 1322–1324. <a href="https://doi.org/10.1093/bioinformatics/btu829" target="_blank" rel="noopener noreferrer">doi:10.1093/bioinformatics/btu829</a></li>
          </ul>
        </div>
      </div>
    `,

    footerHtml:
      'Project <strong>protein-pair-compare</strong> • All computations run locally in your browser (fetching from UniProt, AlphaFold DB, RCSB PDB, and Hugging Face ONNX). For larger models (<code>esm2_t33_650M</code>) and batch screening, use the <a href="https://colab.research.google.com/github/KarelBerka/protein-pair-compare/blob/main/Protein_Pair_Comparison_Sequence_Structure_pLM.ipynb" target="_blank" rel="noopener noreferrer">Google Colab notebook</a>.<br />Acknowledgments: We gratefully acknowledge <strong>Google</strong> for granting <strong>research access to Google AI Ultra</strong> (Google Antigravity / Gemini) and <strong>Google Colab</strong>, as well as <strong>Google DeepMind / EMBL-EBI</strong> (AlphaFold DB).',

    explanations: {
      globalSeqId: {
        title: "Global Sequence Identity",
        body: "Fraction of identical residues from global Needleman–Wunsch alignment (BLOSUM62, gap open=-10, extend=-0.5), normalized by the shorter sequence length.",
      },
      localSeqId: {
        title: "Local Sequence Identity (SW)",
        body: "Identity within the highest-scoring contiguous segment found by Smith–Waterman local alignment (BLOSUM62). Highlights conserved domains even in divergent proteins.",
      },
      faoWho80: {
        title: "FAO/WHO 80-AA Rule & Exact k-mers",
        body: "Allergenicity screening criterion (FAO/WHO 2001, Codex Alimentarius 2003): >= 35% identity across any sliding 80-AA window (gap-inclusive denominator) plus exact 6–8 AA peptide matches.",
      },
      tmScore: {
        title: "3D Structural TM-score",
        body: "Length-independent fold similarity (Zhang & Skolnick 2005), normalized to A and B. < 0.17 indicates random similarity, >= 0.50 indicates the same global 3D fold, and 1.00 is identical.",
      },
      rmsd3d: {
        title: "3D Cα RMSD & Aligned Length",
        body: "Root-mean-square deviation (Å) of Cα atoms across TM-aligned residue pairs. Lower RMSD over a large aligned core indicates tighter backbone superposition.",
      },
      plmGlobalCos: {
        title: "Global pLM Cosine Similarity",
        body: "Cosine similarity of mean-pooled per-residue ESM-2 vectors. Public Xenova ONNX exports output a 33-dim contextual MLM log-odds profile (high baseline cosine; EBA Z-score isolates local signals).",
      },
      plmLocalEba: {
        title: "Local pLM Alignment (EBA Z-score)",
        body: "Smith–Waterman alignment over the Embedding-Based Alignment Z-score matrix (Pantolini et al. 2024), normalizing row and column background to reveal twilight-zone motifs (Z >= 2.0 strong).",
      },
      corrEbaStruct: {
        title: "pLM EBA vs. 3D Proximity Correlation",
        body: "Pearson correlation r between 3D spatial proximity 1/(1+(d/5)²) and pLM EBA Z-score at TM-aligned residue pairs, measuring how well sequence-only ESM-2 reflects 3D geometry.",
      },
      epitopeRmsd: {
        title: "Protein A Epitope 3D RMSD",
        body: "3D Cα RMSD (Å) and fraction of residues within 3 Å specifically across the highlighted Protein A epitope regions — crucial for distinguishing clinical cross-reactivity from tolerance.",
      },
      enzymeEc: {
        title: "Enzyme EC Hierarchy & Rhea Reactions",
        body: "Comparison of UniProt EC classification depth (Levels 0–4: enzyme class through substrate specificity) and shared catalytic Rhea reaction IDs between Protein A and Protein B.",
      },
      enzymeActiveSite: {
        title: "Active-Site 3D Geometry",
        body: "Cα RMSD (Å) and amino-acid conservation across UniProt-annotated catalytic/active-site residues after TM-align 3D superposition.",
      },
      zerop0p: {
        title: "0p Zero-Parameter Cα Alignment (Boger & Doudna 2026)",
        body: "Training-free 55D Cα-only geometric descriptors, affine Smith–Waterman with reverse-query decoy subtraction, and 3D rescoring swrev3d = max(0, fwd−rev)·√(LDDT·TM) calibrated on SCOPe40 SVA (Fold / Superfamily / Family probability) and Stage-2 CRC.",
      },
      conformalCpr: {
        title: "Conformal Calibration (CPR / Venn–Abers, Doudna lab 2025)",
        body: "Venn–Abers probability interval [p0, p1], split conformal p-value against negatives, and strict Learn-Then-Test (LTT) threshold for FDR / FNR ≤ 10%. Without an uploaded empirical CSV, uses an illustrative parametric prior (non-empirical).",
      },
      motifEbaZ: {
        title: "Motif Mean EBA Z-score",
        body: "Average EBA Z-score along the candidate motif's diagonal window. Higher values indicate stronger contextual similarity in ESM-2 space.",
      },
      motifCos: {
        title: "Mean Cosine Similarity",
        body: "Average per-residue cosine similarity between ESM-2 vectors across the paired positions in this motif window.",
      },
      motifSeqId: {
        title: "Motif Sequence Identity",
        body: "Percentage of exact amino-acid matches between the Protein A and Protein B segments inside this motif window.",
      },
      motifDist3d: {
        title: "Mean 3D Distance in Motif",
        body: "Average Cα–Cα distance (Å) between paired motif residues after TM-align 3D superposition. Values < 3 Å indicate tight spatial overlap.",
      },
      motifEpiOverlap: {
        title: "Protein A Epitope Overlap",
        body: "Number of Protein A residues in this candidate motif window that fall within the specified epitope ranges.",
      },
    } satisfies Record<ExplanationKey, { title: string; body: string }>,
  },
} as const;
