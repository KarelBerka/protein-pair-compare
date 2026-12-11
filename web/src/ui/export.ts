import type { MotifRow, PlmLayerResult, ProteinData, SequenceLayerResult, StructureLayerResult } from "../bio/types";

function escapeCsvCell(val: string | number): string {
  const s = String(val);
  if (s.includes(",") || s.includes('"') || s.includes("\n")) {
    return `"${s.replace(/"/g, '""')}"`;
  }
  return s;
}

export function downloadBlob(blob: Blob, filename: string): void {
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

export function downloadText(content: string, filename: string, mime = "text/plain;charset=utf-8"): void {
  downloadBlob(new Blob([content], { type: mime }), filename);
}

export function downloadCanvasPng(canvas: HTMLCanvasElement, filename: string): void {
  canvas.toBlob((blob) => {
    if (blob) downloadBlob(blob, filename);
  }, "image/png");
}

export interface SummaryRow {
  layer: string;
  metric: string;
  value: string;
  interpretation: string;
}

export function buildSummaryRows(
  seqRes: SequenceLayerResult,
  structRes: StructureLayerResult,
  plmRes: PlmLayerResult | null,
): SummaryRow[] {
  const rows: SummaryRow[] = [
    {
      layer: "1. Sekvence (BLOSUM62)",
      metric: "Globální sekvenční identita (vůči kratšímu)",
      value: `${seqRes.globalIdentityMinlenPct.toFixed(1)} %`,
      interpretation: "Klasická shoda celé délky řetězců",
    },
    {
      layer: "1. Sekvence (BLOSUM62)",
      metric: "Lokální sekvenční identita (Smith-Waterman)",
      value: `${seqRes.localIdentityPct.toFixed(1)} % (A ${seqRes.localSpanA ? `${seqRes.localSpanA[0]}–${seqRes.localSpanA[1]}` : "—"}, B ${seqRes.localSpanB ? `${seqRes.localSpanB[0]}–${seqRes.localSpanB[1]}` : "—"})`,
      interpretation: `Skóre ${seqRes.localScore.toFixed(1)}, podobnost ${seqRes.localSimilarityPct.toFixed(1)} %`,
    },
    {
      layer: "1. Sekvence (FAO/WHO)",
      metric: "Max. identita v 80-AA okně / nejdelší shoda",
      value: `${seqRes.fao80.max80aaIdentityPct.toFixed(1)} % / ${seqRes.kmers.longestExactLen} AA`,
      interpretation:
        (seqRes.fao80.faoWho80aaPositive
          ? "SPLŇUJE FAO/WHO (>=35 %)"
          : "NESPLŇUJE FAO/WHO (<35 %)") + `; 6-AA shod: ${seqRes.kmers.exact6aaCount}`,
    },
    {
      layer: "2. 3D Struktura (TM-align)",
      metric: "TM-score (max / norm. A / norm. B)",
      value: `${structRes.tmMax.toFixed(3)} (${structRes.tmNormA.toFixed(3)} / ${structRes.tmNormB.toFixed(3)})`,
      interpretation:
        structRes.tmMax >= 0.5 ? "Stejný 3D záhyb (>= 0.5)" : "Odlišný globální 3D záhyb (< 0.5)",
    },
    {
      layer: "2. 3D Struktura (TM-align)",
      metric: "RMSD / zarovnaná délka / sekv. identita v 3D",
      value: `${structRes.rmsdA.toFixed(2)} Å / ${structRes.alignedLen} AA / ${structRes.structSeqIdentityPct.toFixed(1)} %`,
      interpretation: "Průměrná odchylka C-alfa atomů po překryvu",
    },
  ];

  if (plmRes) {
    const kindLabel =
      plmRes.embeddingKind === "last_hidden_state"
        ? `hidden state ${plmRes.embeddingDim}-dim`
        : `ONNX MLM profil ${plmRes.embeddingDim}-dim`;
    rows.push(
      {
        layer: "3. pLM (ESM-2)",
        metric: "Globální kosinová podobnost (mean-pooled)",
        value: `${plmRes.globalCosine.toFixed(3)}`,
        interpretation: `${plmRes.modelName} (${kindLabel}, ${plmRes.backend})`,
      },
      {
        layer: "3. pLM (ESM-2 / EBA)",
        metric: "Lokální pLM zarovnání (délka / EBA Z / kosinus)",
        value: `${plmRes.plmAlnLen} AA / Z=${plmRes.plmMeanEba.toFixed(2)} / cos=${plmRes.plmMeanCos.toFixed(3)}`,
        interpretation: `Úsek A ${plmRes.plmSpanA ? `${plmRes.plmSpanA[0]}–${plmRes.plmSpanA[1]}` : "—"}, B ${plmRes.plmSpanB ? `${plmRes.plmSpanB[0]}–${plmRes.plmSpanB[1]}` : "—"} (sekv. identita ${plmRes.plmIdentPct.toFixed(1)} %)`,
      },
      {
        layer: "Křížové srovnání",
        metric: "Korelace pLM EBA Z-skóre vs. 3D blízkost",
        value: Number.isNaN(plmRes.corrEbaStruct) ? "N/A" : `r = ${plmRes.corrEbaStruct.toFixed(3)}`,
        interpretation: "Shoda jazykového modelu se skutečnou 3D geometrií",
      },
    );
  }

  if (structRes.epitopeStats) {
    const es = structRes.epitopeStats;
    rows.push({
      layer: "Epitopy Protein A",
      metric: "3D RMSD epitopů / podíl do 3 Å",
      value: `${Number.isNaN(es.epitopeRmsdA) ? "N/A" : `${es.epitopeRmsdA.toFixed(2)} Å`} / ${es.epitopeWithin3APct.toFixed(1)} %`,
      interpretation: `Zarovnáno ${es.epitopeAlignedRes} z ${es.epitopeTotalRes} epitopových reziduí`,
    });
  }

  return rows;
}

export function exportSummaryCsv(rows: SummaryRow[]): void {
  const header = ["Vrstva", "Metrika", "Hodnota", "Interpretace"];
  const lines = [
    header.map(escapeCsvCell).join(","),
    ...rows.map((r) => [r.layer, r.metric, r.value, r.interpretation].map(escapeCsvCell).join(",")),
  ];
  downloadText("\uFEFF" + lines.join("\n"), "souhrn_metrik.csv", "text/csv;charset=utf-8");
}

export function exportMotifsCsv(motifs: MotifRow[]): void {
  const header = [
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
  ];
  const lines = [
    header.map(escapeCsvCell).join(","),
    ...motifs.map((m) =>
      [
        m.rank,
        m.spanA,
        m.seqA,
        m.spanB,
        m.seqB,
        m.meanEbaZ,
        m.meanCos,
        m.seqIdentityPct,
        m.meanDistA,
        m.epitopeOverlap,
      ]
        .map(escapeCsvCell)
        .join(","),
    ),
  ];
  downloadText("\uFEFF" + lines.join("\n"), "kandidatni_motivy.csv", "text/csv;charset=utf-8");
}

export function buildInterpretation(
  seqRes: SequenceLayerResult,
  structRes: StructureLayerResult,
  plmRes: PlmLayerResult | null,
): { badge: string; tone: "cryptic" | "family" | "plm" | "low"; text: string } {
  if (!seqRes.fao80.faoWho80aaPositive && structRes.tmMax >= 0.5) {
    return {
      badge: "KRYPTICKÁ 3D PODOBNOST",
      tone: "cryptic",
      text: "Podle pravidel FAO/WHO (< 35 % v 80 AA) jde o sekvenčně vzdálené proteiny, ale 3D struktura (TM-score >= 0.5) potvrzuje shodný prostorový záhyb. Zkontrolujte povrchové epitopy a sdílené motivy níže.",
    };
  }
  if (seqRes.fao80.faoWho80aaPositive && structRes.tmMax >= 0.5) {
    return {
      badge: "SHODNÁ RODINA NA VŠECH ÚROVNÍCH",
      tone: "family",
      text: "Proteiny si jsou blízce podobné sekvenčně i strukturně. Pro posouzení klinické tolerance (např. oslí/velbloudí mléko vs. kravské) je klíčové sledovat lokální rozdíly přímo v epitopových smyčkách.",
    };
  }
  if (structRes.tmMax < 0.5 && plmRes && plmRes.plmMeanEba >= 2.0) {
    return {
      badge: "LOKÁLNÍ pLM MOTIV BEZ GLOBÁLNÍHO 3D ZÁHYBU",
      tone: "plm",
      text: "Globální 3D struktura je odlišná (nebo je protein neuspořádaný), ale jazykový model ESM-2 detekuje lokálně podobné sekvenčně-biochemické motivy.",
    };
  }
  return {
    badge: "NÍZKÁ GLOBÁLNÍ PODOBNOST",
    tone: "low",
    text: "Nízká globální podobnost napříč vrstvami; zaměřte se případně na jednotlivé lokální motivy v tabulce níže.",
  };
}

export function formatSuperposedPdbPair(protA: ProteinData, protB: ProteinData, structRes: StructureLayerResult): string {
  const aa1To3: Record<string, string> = {
    A: "ALA", R: "ARG", N: "ASN", D: "ASP", C: "CYS",
    Q: "GLN", E: "GLU", G: "GLY", H: "HIS", I: "ILE",
    L: "LEU", K: "LYS", M: "MET", F: "PHE", P: "PRO",
    S: "SER", T: "THR", W: "TRP", Y: "TYR", V: "VAL",
  };
  const lines: string[] = [];
  let serial = 1;
  const r0 = structRes.rotMatrix[0];
  const r1 = structRes.rotMatrix[1];
  const r2 = structRes.rotMatrix[2];
  const [tx, ty, tz] = structRes.translation;

  const appendChain = (prot: ProteinData, chainChar: string, transform: boolean) => {
    for (let i = 0; i < prot.seq.length; i++) {
      const res3 = aa1To3[prot.seq[i]] ?? "UNK";
      let rn = prot.resnums[i];
      if (rn < -999 || rn > 9999) rn = ((rn - 1) % 9999) + 1;
      const bb = prot.backboneAtoms[i];
      const atomNames: Array<"N" | "CA" | "C" | "O"> = ["N", "CA", "C", "O"];
      for (const atomName of atomNames) {
        const pt = bb?.[atomName] ?? (atomName === "CA" ? [prot.coords[i * 3], prot.coords[i * 3 + 1], prot.coords[i * 3 + 2]] : undefined);
        if (!pt) continue;
        let x = pt[0], y = pt[1], z = pt[2];
        if (transform) {
          const nx = r0[0] * x + r0[1] * y + r0[2] * z + tx;
          const ny = r1[0] * x + r1[1] * y + r1[2] * z + ty;
          const nz = r2[0] * x + r2[1] * y + r2[2] * z + tz;
          x = nx; y = ny; z = nz;
        }
        const serStr = String(((serial - 1) % 99999) + 1).padStart(5, " ");
        const atomStr = atomName.padEnd(4, " ");
        const resStr = res3.padStart(3, " ");
        const rnStr = String(rn).padStart(4, " ");
        const xs = x.toFixed(3).padStart(8, " ");
        const ys = y.toFixed(3).padStart(8, " ");
        const zs = z.toFixed(3).padStart(8, " ");
        lines.push(`ATOM  ${serStr} ${atomStr} ${resStr} ${chainChar}${rnStr}    ${xs}${ys}${zs}  1.00 50.00           ${atomName[0]}`);
        serial++;
      }
    }
    lines.push("TER");
  };

  appendChain(protA, "A", true);
  appendChain(protB, "B", false);
  lines.push("END");
  return lines.join("\n");
}
