import type {
  ConformalLayerResult,
  EnzymeLayerResult,
  MotifRow,
  PlmLayerResult,
  ProteinData,
  SequenceLayerResult,
  StructureLayerResult,
  ZeropLayerResult,
} from "../bio/types";
import { I18N, type ExplanationKey, type Lang } from "./i18n";
import {
  tierConformal,
  tierCorrR,
  tierEcLevel,
  tierFao80,
  tierPlmCos,
  tierPlmEba,
  tierRmsdActiveSite,
  tierRmsdEpitope,
  tierRmsdGlobal,
  tierSeqIdentity,
  tierTmScore,
  tierZeropFoldProb,
  type ThresholdTier,
} from "./thresholds";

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
  tipKey: ExplanationKey;
  tier: ThresholdTier;
}

export interface SummaryDisplayOptions {
  includeEpitope?: boolean;
  enzymeRes?: EnzymeLayerResult | null;
  zeropRes?: ZeropLayerResult | null;
  conformalRes?: ConformalLayerResult | null;
}

export function buildSummaryRows(
  seqRes: SequenceLayerResult,
  structRes: StructureLayerResult,
  plmRes: PlmLayerResult | null,
  lang: Lang = "en",
  opts: SummaryDisplayOptions = {},
): SummaryRow[] {
  const t = I18N[lang];
  const st = t.summaryText;
  const pctSuffix = lang === "cs" ? " %" : "%";
  const includeEpitope = opts.includeEpitope ?? true;
  const enzymeRes = opts.enzymeRes ?? null;
  const zeropRes = opts.zeropRes ?? null;
  const conformalRes = opts.conformalRes ?? null;

  const rows: SummaryRow[] = [
    {
      layer: st.l1,
      metric: st.m1,
      value: `${seqRes.globalIdentityMinlenPct.toFixed(1)}${pctSuffix}`,
      interpretation: st.i1,
      tipKey: "globalSeqId",
      tier: tierSeqIdentity(seqRes.globalIdentityMinlenPct),
    },
    {
      layer: st.l1,
      metric: st.m2,
      value: `${seqRes.localIdentityPct.toFixed(1)}${pctSuffix} (A ${seqRes.localSpanA ? `${seqRes.localSpanA[0]}–${seqRes.localSpanA[1]}` : "—"}, B ${seqRes.localSpanB ? `${seqRes.localSpanB[0]}–${seqRes.localSpanB[1]}` : "—"})`,
      interpretation: st.i2(seqRes.localScore, seqRes.localSimilarityPct),
      tipKey: "localSeqId",
      tier: tierSeqIdentity(seqRes.localIdentityPct),
    },
  ];

  if (includeEpitope) {
    rows.push({
      layer: st.l1fao,
      metric: st.m3,
      value: `${seqRes.fao80.max80aaIdentityPct.toFixed(1)}${pctSuffix} / ${seqRes.kmers.longestExactLen} AA`,
      interpretation: st.i3(seqRes.fao80.faoWho80aaPositive, seqRes.kmers.exact6aaCount),
      tipKey: "faoWho80",
      tier: tierFao80(seqRes.fao80.max80aaIdentityPct),
    });
  }

  rows.push(
    {
      layer: st.l2,
      metric: st.m4,
      value: `${structRes.tmMax.toFixed(3)} (${structRes.tmNormA.toFixed(3)} / ${structRes.tmNormB.toFixed(3)})`,
      interpretation: st.i4(structRes.tmMax >= 0.5),
      tipKey: "tmScore",
      tier: tierTmScore(structRes.tmMax),
    },
    {
      layer: st.l2,
      metric: st.m5,
      value: `${structRes.rmsdA.toFixed(2)} Å / ${structRes.alignedLen} AA / ${structRes.structSeqIdentityPct.toFixed(1)}${pctSuffix}`,
      interpretation: st.i5,
      tipKey: "rmsd3d",
      tier: tierRmsdGlobal(structRes.rmsdA),
    },
  );

  if (zeropRes) {
    rows.push({
      layer: st.l2Zerop,
      metric: st.m12Zerop,
      value: `${zeropRes.swrev3d.toFixed(1)} / ${zeropRes.lddt.toFixed(3)} / ${zeropRes.tmPath.toFixed(3)} (${zeropRes.alnLen} AA)`,
      interpretation: st.i12Zerop(
        zeropRes.sva.fold.p,
        zeropRes.sva.sfam.p,
        zeropRes.sva.fam.p,
        zeropRes.passesCrcSfam,
      ),
      tipKey: "zerop0p",
      tier: tierZeropFoldProb(zeropRes.sva.fold.p),
    });
  }

  if (conformalRes) {
    rows.push({
      layer: st.lCpr,
      metric: st.m13Cpr,
      value: `${conformalRes.pCalibrated.toFixed(3)} [${conformalRes.p0.toFixed(3)}–${conformalRes.p1.toFixed(3)}] / p=${conformalRes.pValue.toFixed(4)}`,
      interpretation: st.i13Cpr(
        conformalRes.passesFdr,
        conformalRes.passesFnr,
        conformalRes.lambdaFdr,
        conformalRes.isEmpirical,
      ),
      tipKey: "conformalCpr",
      tier: tierConformal(conformalRes.pCalibrated, conformalRes.passesFdr, conformalRes.passesFnr),
    });
  }

  if (plmRes) {
    const kindLabel =
      plmRes.embeddingKind === "last_hidden_state"
        ? t.kindHidden(plmRes.embeddingDim)
        : t.kindLogits(plmRes.embeddingDim);
    const spanA = plmRes.plmSpanA ? `${plmRes.plmSpanA[0]}–${plmRes.plmSpanA[1]}` : "—";
    const spanB = plmRes.plmSpanB ? `${plmRes.plmSpanB[0]}–${plmRes.plmSpanB[1]}` : "—";
    rows.push(
      {
        layer: st.l3,
        metric: st.m6,
        value: `${plmRes.globalCosine.toFixed(3)}`,
        interpretation: `${plmRes.modelName} (${kindLabel}, ${plmRes.backend})`,
        tipKey: "plmGlobalCos",
        tier: tierPlmCos(plmRes.globalCosine),
      },
      {
        layer: st.l3eba,
        metric: st.m7,
        value: `${plmRes.plmAlnLen} AA / Z=${plmRes.plmMeanEba.toFixed(2)} / cos=${plmRes.plmMeanCos.toFixed(3)}`,
        interpretation: st.i7(spanA, spanB, plmRes.plmIdentPct),
        tipKey: "plmLocalEba",
        tier: tierPlmEba(plmRes.plmMeanEba),
      },
      {
        layer: st.lCross,
        metric: st.m8,
        value: Number.isNaN(plmRes.corrEbaStruct) ? "N/A" : `r = ${plmRes.corrEbaStruct.toFixed(3)}`,
        interpretation: st.i8,
        tipKey: "corrEbaStruct",
        tier: tierCorrR(plmRes.corrEbaStruct),
      },
    );
  }

  if (includeEpitope && structRes.epitopeStats) {
    const es = structRes.epitopeStats;
    rows.push({
      layer: st.lEpi,
      metric: st.m9,
      value: `${Number.isNaN(es.epitopeRmsdA) ? "N/A" : `${es.epitopeRmsdA.toFixed(2)} Å`} / ${es.epitopeWithin3APct.toFixed(1)}${pctSuffix}`,
      interpretation: st.i9(es.epitopeAlignedRes, es.epitopeTotalRes),
      tipKey: "epitopeRmsd",
      tier: tierRmsdEpitope(es.epitopeRmsdA),
    });
  }

  if (enzymeRes) {
    const ecATxt = enzymeRes.ec.ecA.length ? enzymeRes.ec.ecA.join(", ") : "—";
    const ecBTxt = enzymeRes.ec.ecB.length ? enzymeRes.ec.ecB.join(", ") : "—";
    rows.push({
      layer: st.l4Ec,
      metric: st.m10Ec,
      value: `A:${ecATxt} vs B:${ecBTxt} / ${enzymeRes.sharedRhea.length} Rhea`,
      interpretation: t.ecMatchLabel(enzymeRes.ec.maxMatchLevel, enzymeRes.ec.topClassCode),
      tipKey: "enzymeEc",
      tier: tierEcLevel(enzymeRes.ec.maxMatchLevel),
    });
    if (enzymeRes.activeSiteStats) {
      const act = enzymeRes.activeSiteStats;
      const rmsdTxt = Number.isNaN(act.rmsdA) ? "N/A" : `${act.rmsdA.toFixed(2)} Å`;
      rows.push({
        layer: st.l4Act,
        metric: st.m11Act,
        value: `${rmsdTxt} / ${act.conservedAa}/${act.alignedRes} (${act.conservedPct.toFixed(0)}${pctSuffix})`,
        interpretation: st.i11Act(act.alignedRes, act.totalRes),
        tipKey: "enzymeActiveSite",
        tier: tierRmsdActiveSite(act.rmsdA),
      });
    }
  }

  return rows;
}

export function exportSummaryCsv(rows: SummaryRow[], lang: Lang = "en"): void {
  const t = I18N[lang];
  const header = [...t.summaryCols];
  const lines = [
    header.map(escapeCsvCell).join(","),
    ...rows.map((r) => [r.layer, r.metric, r.value, r.interpretation].map(escapeCsvCell).join(",")),
  ];
  downloadText("\uFEFF" + lines.join("\n"), t.summaryCsvName, "text/csv;charset=utf-8");
}

export function exportMotifsCsv(motifs: MotifRow[], lang: Lang = "en"): void {
  const t = I18N[lang];
  const header = [...t.motifsCsvCols];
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
  downloadText("\uFEFF" + lines.join("\n"), t.motifsCsvName, "text/csv;charset=utf-8");
}

export function buildInterpretation(
  seqRes: SequenceLayerResult,
  structRes: StructureLayerResult,
  plmRes: PlmLayerResult | null,
  lang: Lang = "en",
  opts: SummaryDisplayOptions = {},
): { badge: string; tone: "cryptic" | "family" | "plm" | "low"; text: string } {
  const tr = I18N[lang];
  const ti = tr.interp;
  const includeEpitope = opts.includeEpitope ?? true;
  const enzymeRes = opts.enzymeRes ?? null;
  const zeropRes = opts.zeropRes ?? null;
  const conformalRes = opts.conformalRes ?? null;

  let res: { badge: string; tone: "cryptic" | "family" | "plm" | "low"; text: string };
  if (includeEpitope && !seqRes.fao80.faoWho80aaPositive && structRes.tmMax >= 0.5) {
    res = { badge: ti.crypticBadge, tone: "cryptic", text: ti.crypticText };
  } else if (includeEpitope && seqRes.fao80.faoWho80aaPositive && structRes.tmMax >= 0.5) {
    res = { badge: ti.familyBadge, tone: "family", text: ti.familyText };
  } else if (!includeEpitope && seqRes.globalIdentityMinlenPct < 30.0 && structRes.tmMax >= 0.5) {
    res = { badge: ti.twilightBadge, tone: "cryptic", text: ti.twilightText };
  } else if (!includeEpitope && seqRes.globalIdentityMinlenPct >= 30.0 && structRes.tmMax >= 0.5) {
    res = { badge: ti.homologBadge, tone: "family", text: ti.homologText };
  } else if (structRes.tmMax < 0.5 && plmRes && plmRes.plmMeanEba >= 2.0) {
    res = { badge: ti.plmBadge, tone: "plm", text: ti.plmText };
  } else {
    res = { badge: ti.lowBadge, tone: "low", text: ti.lowText };
  }

  if (enzymeRes) {
    const notes: string[] = [];
    if (enzymeRes.ec.maxMatchLevel !== null) {
      notes.push(ti.enzymeEcNote(tr.ecMatchLabel(enzymeRes.ec.maxMatchLevel, enzymeRes.ec.topClassCode)));
    }
    const act = enzymeRes.activeSiteStats;
    if (act && act.alignedRes > 0 && !Number.isNaN(act.rmsdA)) {
      notes.push(ti.enzymeActNote(act.conservedAa, act.alignedRes, act.rmsdA));
    }
    if (notes.length > 0) {
      res = { ...res, text: `${res.text} ${notes.join(" ")}` };
    }
  }

  if (zeropRes && conformalRes) {
    res = {
      ...res,
      text: `${res.text} ${ti.zeropNote(zeropRes.sva.fold.p, zeropRes.sva.sfam.p, conformalRes.pCalibrated, conformalRes.pValue)}`,
    };
  }

  return res;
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
