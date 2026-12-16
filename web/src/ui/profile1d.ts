import type {
  PlmLayerResult,
  ProteinData,
  SequenceLayerResult,
  StructureLayerResult,
  ZeropLayerResult,
} from "../bio/types";
import { I18N, type Lang } from "./i18n";
import {
  TIER_BAND_BG,
  TIER_HEX,
  tierBlosum,
  tierPlmEba,
  tierStructProx,
  tierZeropCos,
  type ThresholdTier,
} from "./thresholds";

export interface Profile1dController {
  redraw: (hoverIdx?: number | null) => void;
  setPlm: (plmRes: PlmLayerResult | null) => void;
  setZerop: (zeropRes: ZeropLayerResult | null) => void;
  setLang: (lang: Lang) => void;
  setOverlaySets: (nextEpitopeSet: Set<number>, nextActiveSiteSet: Set<number>) => void;
}

export interface Profile1dOptions {
  reference?: "A" | "B";
  zeropRes?: ZeropLayerResult | null;
}

interface TrackSpec {
  id: "seq" | "struct" | "zerop" | "plm";
  label: string;
  yMin: number;
  yMax: number;
  ticks: number[];
  midCut: number;
  highCut: number;
  cutLabels: [string, string];
  maxData: Float32Array;
  alnData: Float32Array;
  maxName: string;
  alnName: string;
  tierFn: (v: number) => ThresholdTier;
  emptyMsg?: string;
}

export function renderProfile1d(
  canvas: HTMLCanvasElement,
  tooltipEl: HTMLElement,
  protA: ProteinData,
  protB: ProteinData,
  seqRes: SequenceLayerResult,
  structRes: StructureLayerResult,
  initialPlmRes: PlmLayerResult | null,
  initialHighlightSet: Set<number>,
  initialLang: Lang = "en",
  initialActiveSiteSet: Set<number> = new Set(),
  options: Profile1dOptions = {},
): Profile1dController {
  const ref: "A" | "B" = options.reference ?? "A";
  const refProt = ref === "A" ? protA : protB;
  const partnerProt = ref === "A" ? protB : protA;
  const nRef = refProt.seq.length;
  const la = protA.seq.length;
  const lb = protB.seq.length;

  let plmRes = initialPlmRes;
  let zeropRes: ZeropLayerResult | null = options.zeropRes ?? null;
  let lang: Lang = initialLang;
  let highlightSet = initialHighlightSet;
  let activeSiteSet = initialActiveSiteSet;

  // 1. Sequence track (BLOSUM62)
  const blosumMax = new Float32Array(nRef);
  const blosumAln = new Float32Array(nRef).fill(Number.NaN);
  if (ref === "A") {
    for (let i = 0; i < la; i++) {
      let m = -Infinity;
      const off = i * lb;
      for (let j = 0; j < lb; j++) {
        if (seqRes.seqMatrix[off + j] > m) m = seqRes.seqMatrix[off + j];
      }
      blosumMax[i] = m;
    }
    for (const [i, j] of seqRes.localPairs) {
      if (i < la && j < lb) blosumAln[i] = seqRes.seqMatrix[i * lb + j];
    }
  } else {
    for (let j = 0; j < lb; j++) {
      let m = -Infinity;
      for (let i = 0; i < la; i++) {
        const v = seqRes.seqMatrix[i * lb + j];
        if (v > m) m = v;
      }
      blosumMax[j] = m;
    }
    for (const [i, j] of seqRes.localPairs) {
      if (i < la && j < lb) blosumAln[j] = seqRes.seqMatrix[i * lb + j];
    }
  }

  // 2. 3D Structure proximity track 1 / (1 + (d/5)^2)
  const nearestDistRef = ref === "A" ? structRes.nearestDist1d : structRes.nearestDist1dB;
  const alignedDistRef = ref === "A" ? structRes.alignedDist1d : structRes.alignedDist1dB;
  const structNearest = new Float32Array(nRef);
  const structAln = new Float32Array(nRef).fill(Number.NaN);
  for (let k = 0; k < nRef; k++) {
    const dNear = nearestDistRef[k];
    structNearest[k] = Number.isFinite(dNear) ? 1 / (1 + (dNear / 5.0) * (dNear / 5.0)) : 0;
    const dAln = alignedDistRef[k];
    if (!Number.isNaN(dAln) && Number.isFinite(dAln)) {
      structAln[k] = 1 / (1 + (dAln / 5.0) * (dAln / 5.0));
    }
  }

  // 3. Optional 0p C-alpha descriptor cosine track
  let zeropMax = new Float32Array(nRef).fill(Number.NaN);
  let zeropAln = new Float32Array(nRef).fill(Number.NaN);
  const rebuildZeropTracks = () => {
    zeropMax = new Float32Array(nRef).fill(Number.NaN);
    zeropAln = new Float32Array(nRef).fill(Number.NaN);
    if (!zeropRes) return;
    if (ref === "A") {
      for (let i = 0; i < Math.min(la, zeropRes.la); i++) {
        let m = -Infinity;
        const off = i * zeropRes.lb;
        for (let j = 0; j < zeropRes.lb; j++) {
          if (zeropRes.cosMatrix[off + j] > m) m = zeropRes.cosMatrix[off + j];
        }
        zeropMax[i] = m;
      }
      for (const [i, j] of zeropRes.pairs) {
        if (i < zeropRes.la && j < zeropRes.lb) zeropAln[i] = zeropRes.cosMatrix[i * zeropRes.lb + j];
      }
    } else {
      for (let j = 0; j < Math.min(lb, zeropRes.lb); j++) {
        let m = -Infinity;
        for (let i = 0; i < zeropRes.la; i++) {
          const v = zeropRes.cosMatrix[i * zeropRes.lb + j];
          if (v > m) m = v;
        }
        zeropMax[j] = m;
      }
      for (const [i, j] of zeropRes.pairs) {
        if (i < zeropRes.la && j < zeropRes.lb) zeropAln[j] = zeropRes.cosMatrix[i * zeropRes.lb + j];
      }
    }
  };
  rebuildZeropTracks();

  // 4. pLM EBA Z-score track
  let ebaMax = new Float32Array(nRef).fill(Number.NaN);
  let ebaAln = new Float32Array(nRef).fill(Number.NaN);
  const rebuildPlmTracks = () => {
    ebaMax = new Float32Array(nRef).fill(Number.NaN);
    ebaAln = new Float32Array(nRef).fill(Number.NaN);
    if (!plmRes) return;
    if (ref === "A") {
      for (let i = 0; i < Math.min(la, plmRes.la); i++) {
        let m = -Infinity;
        const off = i * plmRes.lb;
        for (let j = 0; j < plmRes.lb; j++) {
          if (plmRes.ebaMatrix[off + j] > m) m = plmRes.ebaMatrix[off + j];
        }
        ebaMax[i] = m;
      }
      for (const [i, j] of plmRes.plmAln.pairs) {
        if (i < plmRes.la && j < plmRes.lb) ebaAln[i] = plmRes.ebaMatrix[i * plmRes.lb + j];
      }
    } else {
      for (let j = 0; j < Math.min(lb, plmRes.lb); j++) {
        let m = -Infinity;
        for (let i = 0; i < plmRes.la; i++) {
          const v = plmRes.ebaMatrix[i * plmRes.lb + j];
          if (v > m) m = v;
        }
        ebaMax[j] = m;
      }
      for (const [i, j] of plmRes.plmAln.pairs) {
        if (i < plmRes.la && j < plmRes.lb) ebaAln[j] = plmRes.ebaMatrix[i * plmRes.lb + j];
      }
    }
  };
  rebuildPlmTracks();

  const cssWidth = 1140;
  const padLeft = 68;
  const padRight = 24;
  const padTop = 44;
  const padBottom = 42;
  const trackGap = 22;
  const trackW = cssWidth - padLeft - padRight;
  const trackH = 132;

  const getTrackCount = () => (zeropRes ? 4 : 3);
  const getCssHeight = () => {
    const nt = getTrackCount();
    return padTop + nt * trackH + (nt - 1) * trackGap + padBottom;
  };

  const mapY = (v: number, yTop: number, yMin: number, yMax: number): number => {
    const clamped = Math.max(yMin, Math.min(yMax, v));
    return yTop + trackH - ((clamped - yMin) / Math.max(yMax - yMin, 1e-6)) * trackH;
  };

  const drawEnvelopeLine = (
    ctx: CanvasRenderingContext2D,
    values: Float32Array,
    yTop: number,
    yMin: number,
    yMax: number,
  ) => {
    ctx.save();
    ctx.strokeStyle = "#475569";
    ctx.lineWidth = 1.25;
    ctx.globalAlpha = 0.42;
    ctx.beginPath();
    let started = false;
    for (let i = 0; i < nRef; i++) {
      const v = values[i];
      if (Number.isNaN(v)) {
        started = false;
        continue;
      }
      const x = padLeft + (nRef > 1 ? (i / (nRef - 1)) * trackW : trackW / 2);
      const y = mapY(v, yTop, yMin, yMax);
      if (!started) {
        ctx.moveTo(x, y);
        started = true;
      } else {
        ctx.lineTo(x, y);
      }
    }
    ctx.stroke();
    ctx.restore();
  };

  const drawThresholdColoredSeries = (
    ctx: CanvasRenderingContext2D,
    values: Float32Array,
    yTop: number,
    yMin: number,
    yMax: number,
    tierFn: (v: number) => ThresholdTier,
  ) => {
    ctx.save();
    ctx.lineWidth = 2.2;
    ctx.lineCap = "round";
    for (let i = 0; i < nRef - 1; i++) {
      const v0 = values[i];
      const v1 = values[i + 1];
      if (Number.isNaN(v0) || Number.isNaN(v1)) continue;
      const x0 = padLeft + (i / Math.max(nRef - 1, 1)) * trackW;
      const x1 = padLeft + ((i + 1) / Math.max(nRef - 1, 1)) * trackW;
      const y0 = mapY(v0, yTop, yMin, yMax);
      const y1 = mapY(v1, yTop, yMin, yMax);
      const midVal = 0.5 * (v0 + v1);
      ctx.strokeStyle = TIER_HEX[tierFn(midVal)];
      ctx.beginPath();
      ctx.moveTo(x0, y0);
      ctx.lineTo(x1, y1);
      ctx.stroke();
    }
    // Isolated points (where neighbors are NaN) still show clearly
    for (let i = 0; i < nRef; i++) {
      const v = values[i];
      if (Number.isNaN(v)) continue;
      const prevNaN = i === 0 || Number.isNaN(values[i - 1]);
      const nextNaN = i === nRef - 1 || Number.isNaN(values[i + 1]);
      if (prevNaN && nextNaN) {
        const x = padLeft + (nRef > 1 ? (i / (nRef - 1)) * trackW : trackW / 2);
        const y = mapY(v, yTop, yMin, yMax);
        ctx.fillStyle = TIER_HEX[tierFn(v)];
        ctx.beginPath();
        ctx.arc(x, y, 2.5, 0, Math.PI * 2);
        ctx.fill();
      }
    }
    ctx.restore();
  };

  const draw = (hoverIdx?: number | null) => {
    const cssHeight = getCssHeight();
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    canvas.width = cssWidth * dpr;
    canvas.height = cssHeight * dpr;
    canvas.style.width = "100%";
    canvas.style.height = "auto";

    const ctx = canvas.getContext("2d")!;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = "#ffffff";
    ctx.fillRect(0, 0, cssWidth, cssHeight);

    const pt = I18N[lang].profText;
    ctx.fillStyle = "#0f172a";
    ctx.font = "600 13px system-ui, -apple-system, sans-serif";
    ctx.textAlign = "center";
    const titleStr =
      ref === "A"
        ? pt.title(protA.id, protB.id, highlightSet.size > 0)
        : pt.titleB(protB.id, protA.id, highlightSet.size > 0);
    ctx.fillText(titleStr, padLeft + trackW / 2, 18);

    // Compact threshold color legend right below title
    const legItems: Array<{ col: string; label: string }> = [
      { col: TIER_HEX.high, label: pt.tierHighLegend },
      { col: TIER_HEX.mid, label: pt.tierMidLegend },
      { col: TIER_HEX.low, label: pt.tierLowLegend },
      { col: "#64748b", label: pt.maxEnvelopeLegend(partnerProt.id) },
    ];
    ctx.font = "500 10.5px system-ui, -apple-system, sans-serif";
    let totalW = 0;
    const widths = legItems.map((it) => ctx.measureText(it.label).width + 24);
    for (const w of widths) totalW += w;
    let lx = padLeft + (trackW - totalW) / 2;
    for (let k = 0; k < legItems.length; k++) {
      ctx.fillStyle = legItems[k].col;
      ctx.fillRect(lx, 27, 11, 3.5);
      ctx.fillStyle = "#334155";
      ctx.textAlign = "left";
      ctx.fillText(legItems[k].label, lx + 15, 32);
      lx += widths[k];
    }

    let ebaMin = -1.5;
    let ebaMaxVal = 4.2;
    if (plmRes) {
      for (let i = 0; i < nRef; i++) {
        if (!Number.isNaN(ebaMax[i])) {
          if (ebaMax[i] > ebaMaxVal) ebaMaxVal = ebaMax[i] + 0.5;
          if (ebaMax[i] < ebaMin) ebaMin = ebaMax[i] - 0.3;
        }
        if (!Number.isNaN(ebaAln[i]) && ebaAln[i] < ebaMin) {
          ebaMin = ebaAln[i] - 0.3;
        }
      }
    }

    const partnerLetter = ref === "A" ? "B" : "A";
    const tracks: TrackSpec[] = [
      {
        id: "seq",
        label: pt.ySeq,
        yMin: -4,
        yMax: 11,
        ticks: [-2, 0, 4, 8],
        midCut: 0,
        highCut: 4,
        cutLabels: ["0", "4"],
        maxData: blosumMax,
        alnData: blosumAln,
        maxName: pt.s1SeqIn(partnerLetter),
        alnName: pt.s2Seq,
        tierFn: tierBlosum,
      },
      {
        id: "struct",
        label: pt.yStruct,
        yMin: 0,
        yMax: 1.05,
        ticks: [0, 0.25, 0.5, 0.75, 1.0],
        midCut: 0.5,
        highCut: 0.735,
        cutLabels: ["5 Å (0.50)", "3 Å (0.74)"],
        maxData: structNearest,
        alnData: structAln,
        maxName: pt.s1StructIn(partnerLetter),
        alnName: pt.s2Struct,
        tierFn: tierStructProx,
      },
    ];

    if (zeropRes) {
      tracks.push({
        id: "zerop",
        label: pt.yZerop,
        yMin: -0.2,
        yMax: 1.05,
        ticks: [0, 0.2, 0.5, 0.8, 1.0],
        midCut: 0.2,
        highCut: 0.5,
        cutLabels: ["0.20", "0.50"],
        maxData: zeropMax,
        alnData: zeropAln,
        maxName: pt.s1ZeropIn(partnerLetter),
        alnName: pt.s2Zerop,
        tierFn: tierZeropCos,
      });
    }

    tracks.push({
      id: "plm",
      label: pt.yPlm,
      yMin: ebaMin,
      yMax: ebaMaxVal,
      ticks: [0, 1, 2, 4],
      midCut: 1.0,
      highCut: 2.0,
      cutLabels: ["Z=1.0", "Z=2.0"],
      maxData: ebaMax,
      alnData: ebaAln,
      maxName: pt.s1PlmIn(partnerLetter),
      alnName: pt.s2Plm,
      tierFn: tierPlmEba,
      emptyMsg: !plmRes ? pt.plmEmpty : undefined,
    });

    tracks.forEach((trSpec, idx) => {
      const yTop = padTop + idx * (trackH + trackGap);

      // Subtle threshold background bands (high / mid / low)
      const yHighTop = yTop;
      const yHighBot = mapY(trSpec.highCut, yTop, trSpec.yMin, trSpec.yMax);
      const yMidBot = mapY(trSpec.midCut, yTop, trSpec.yMin, trSpec.yMax);
      const yLowBot = yTop + trackH;

      if (yHighBot > yHighTop) {
        ctx.fillStyle = TIER_BAND_BG.high;
        ctx.fillRect(padLeft, yHighTop, trackW, yHighBot - yHighTop);
      }
      if (yMidBot > yHighBot) {
        ctx.fillStyle = TIER_BAND_BG.mid;
        ctx.fillRect(padLeft, yHighBot, trackW, yMidBot - yHighBot);
      }
      if (yLowBot > yMidBot) {
        ctx.fillStyle = TIER_BAND_BG.low;
        ctx.fillRect(padLeft, yMidBot, trackW, yLowBot - yMidBot);
      }

      // Highlighted epitope bands (or mapped epitopes on Protein B)
      if (highlightSet.size > 0) {
        ctx.fillStyle = "rgba(250, 204, 21, 0.24)";
        const sliceW = Math.max(2, trackW / Math.max(nRef - 1, 1));
        for (let i = 0; i < nRef; i++) {
          if (highlightSet.has(refProt.resnums[i])) {
            const x = padLeft + (nRef > 1 ? (i / (nRef - 1)) * trackW : trackW / 2);
            ctx.fillRect(x - sliceW / 2, yTop, sliceW, trackH);
          }
        }
      }

      // UniProt catalytic active-site vertical amber markers
      if (activeSiteSet.size > 0) {
        ctx.save();
        ctx.strokeStyle = "#d97706";
        ctx.lineWidth = 1.6;
        ctx.setLineDash([3, 2]);
        for (let i = 0; i < nRef; i++) {
          if (activeSiteSet.has(refProt.resnums[i])) {
            const x = padLeft + (nRef > 1 ? (i / (nRef - 1)) * trackW : trackW / 2);
            ctx.beginPath();
            ctx.moveTo(x, yTop);
            ctx.lineTo(x, yTop + trackH);
            ctx.stroke();
          }
        }
        ctx.restore();
      }

      // Horizontal grid & ticks
      ctx.strokeStyle = "rgba(148, 163, 184, 0.35)";
      ctx.lineWidth = 1;
      for (const tk of trSpec.ticks) {
        if (tk < trSpec.yMin || tk > trSpec.yMax) continue;
        const gy = mapY(tk, yTop, trSpec.yMin, trSpec.yMax);
        ctx.beginPath();
        ctx.moveTo(padLeft, gy);
        ctx.lineTo(padLeft + trackW, gy);
        ctx.stroke();

        ctx.fillStyle = "#475569";
        ctx.font = "10px system-ui, -apple-system, sans-serif";
        ctx.textAlign = "right";
        ctx.fillText(String(tk), padLeft - 6, gy + 3);
      }

      // Dashed colored threshold boundary lines (mid & high)
      const drawCutLine = (val: number, col: string, lbl: string) => {
        if (val < trSpec.yMin || val > trSpec.yMax) return;
        const ry = mapY(val, yTop, trSpec.yMin, trSpec.yMax);
        ctx.save();
        ctx.strokeStyle = col;
        ctx.lineWidth = 1.1;
        ctx.setLineDash([4, 3]);
        ctx.beginPath();
        ctx.moveTo(padLeft, ry);
        ctx.lineTo(padLeft + trackW, ry);
        ctx.stroke();
        ctx.fillStyle = col;
        ctx.font = "600 9.5px system-ui, -apple-system, sans-serif";
        ctx.textAlign = "left";
        ctx.fillText(lbl, padLeft + 4, Math.max(yTop + 10, ry - 3));
        ctx.restore();
      };
      drawCutLine(trSpec.midCut, TIER_HEX.mid, trSpec.cutLabels[0]);
      drawCutLine(trSpec.highCut, TIER_HEX.high, trSpec.cutLabels[1]);

      if (trSpec.emptyMsg) {
        ctx.fillStyle = "#64748b";
        ctx.font = "12px system-ui, -apple-system, sans-serif";
        ctx.textAlign = "center";
        ctx.fillText(trSpec.emptyMsg, padLeft + trackW / 2, yTop + trackH / 2);
      } else {
        drawEnvelopeLine(ctx, trSpec.maxData, yTop, trSpec.yMin, trSpec.yMax);
        drawThresholdColoredSeries(ctx, trSpec.alnData, yTop, trSpec.yMin, trSpec.yMax, trSpec.tierFn);
      }

      ctx.strokeStyle = "#94a3b8";
      ctx.lineWidth = 1;
      ctx.strokeRect(padLeft, yTop, trackW, trackH);

      // Y label
      ctx.save();
      ctx.translate(16, yTop + trackH / 2);
      ctx.rotate(-Math.PI / 2);
      ctx.fillStyle = "#334155";
      ctx.font = "600 11px system-ui, -apple-system, sans-serif";
      ctx.textAlign = "center";
      ctx.fillText(trSpec.label, 0, 0);
      ctx.restore();

      // Compact track tag top-right
      ctx.font = "10px system-ui, -apple-system, sans-serif";
      const tagText = `${trSpec.alnName}  |  ${trSpec.maxName}`;
      const tagW = Math.min(340, ctx.measureText(tagText).width + 16);
      ctx.fillStyle = "rgba(255,255,255,0.88)";
      ctx.fillRect(padLeft + trackW - tagW - 4, yTop + 4, tagW, 17);
      ctx.strokeStyle = "#cbd5e1";
      ctx.strokeRect(padLeft + trackW - tagW - 4, yTop + 4, tagW, 17);
      ctx.fillStyle = "#334155";
      ctx.textAlign = "right";
      ctx.fillText(tagText, padLeft + trackW - 10, yTop + 16);

      // Hover line
      if (hoverIdx !== null && hoverIdx !== undefined && hoverIdx >= 0 && hoverIdx < nRef) {
        const hx = padLeft + (nRef > 1 ? (hoverIdx / (nRef - 1)) * trackW : trackW / 2);
        ctx.save();
        ctx.strokeStyle = "rgba(15, 23, 42, 0.72)";
        ctx.setLineDash([3, 3]);
        ctx.beginPath();
        ctx.moveTo(hx, yTop);
        ctx.lineTo(hx, yTop + trackH);
        ctx.stroke();
        ctx.restore();
      }
    });

    // Bottom X ticks
    const nt = tracks.length;
    const bottomY = padTop + (nt - 1) * (trackH + trackGap) + trackH;
    const step = nRef > 300 ? 50 : 20;
    ctx.fillStyle = "#334155";
    ctx.font = "10px system-ui, -apple-system, sans-serif";
    ctx.textAlign = "center";
    for (let i = 0; i < nRef; i += step) {
      const tx = padLeft + (nRef > 1 ? (i / (nRef - 1)) * trackW : trackW / 2);
      ctx.beginPath();
      ctx.moveTo(tx, bottomY);
      ctx.lineTo(tx, bottomY + 4);
      ctx.stroke();
      ctx.fillText(String(refProt.resnums[i]), tx, bottomY + 15);
    }
    ctx.fillStyle = "#475569";
    ctx.font = "11px system-ui, -apple-system, sans-serif";
    ctx.fillText(
      ref === "A" ? pt.xAxis(protA.id) : pt.xAxisB(protB.id),
      padLeft + trackW / 2,
      bottomY + 32,
    );
  };

  draw(null);

  canvas.onmousemove = (ev) => {
    const rect = canvas.getBoundingClientRect();
    const scaleX = cssWidth / rect.width;
    const x = (ev.clientX - rect.left) * scaleX;
    if (x < padLeft || x > padLeft + trackW) {
      tooltipEl.style.display = "none";
      draw(null);
      return;
    }
    const idx = Math.min(nRef - 1, Math.max(0, Math.round(((x - padLeft) / trackW) * Math.max(nRef - 1, 1))));
    draw(idx);

    const bVal = !Number.isNaN(blosumAln[idx]) ? blosumAln[idx].toFixed(0) : blosumMax[idx].toFixed(0);
    const sSim = (!Number.isNaN(structAln[idx]) ? structAln[idx] : structNearest[idx]).toFixed(2);
    const dVal = (!Number.isNaN(alignedDistRef[idx]) ? alignedDistRef[idx] : nearestDistRef[idx]).toFixed(2);
    const zpStr = zeropRes
      ? !Number.isNaN(zeropAln[idx])
        ? zeropAln[idx].toFixed(2)
        : !Number.isNaN(zeropMax[idx])
          ? zeropMax[idx].toFixed(2)
          : "—"
      : null;
    const ebaStr = !Number.isNaN(ebaAln[idx])
      ? ebaAln[idx].toFixed(2)
      : !Number.isNaN(ebaMax[idx])
        ? ebaMax[idx].toFixed(2)
        : "—";

    const pt = I18N[lang].profText;
    const isHl = highlightSet.has(refProt.resnums[idx])
      ? ref === "A"
        ? I18N[lang].matTitles.tipEpi
        : pt.tipMappedEpi
      : "";
    const isAct = activeSiteSet.has(refProt.resnums[idx])
      ? ref === "A"
        ? I18N[lang].matTitles.tipActiveSite
        : pt.tipActiveSiteB
      : "";
    const head =
      ref === "A"
        ? pt.tipHead(protA.seq[idx], protA.resnums[idx])
        : pt.tipHeadB(protB.seq[idx], protB.resnums[idx]);
    const zpPart = zpStr !== null ? ` | 0p Cα cos: <b>${zpStr}</b>` : "";
    tooltipEl.style.display = "block";
    tooltipEl.innerHTML = `
      <strong>${head}</strong>${isHl}${isAct}<br/>
      ${pt.tipBody(bVal, sSim, dVal, ebaStr)}${zpPart}
    `;
  };

  canvas.onmouseleave = () => {
    tooltipEl.style.display = "none";
    draw(null);
  };

  return {
    redraw: draw,
    setPlm: (nextPlm) => {
      plmRes = nextPlm;
      rebuildPlmTracks();
      draw(null);
    },
    setZerop: (nextZerop) => {
      zeropRes = nextZerop;
      rebuildZeropTracks();
      draw(null);
    },
    setLang: (nextLang) => {
      lang = nextLang;
      draw(null);
    },
    setOverlaySets: (nextHighlightSet, nextActiveSiteSet) => {
      highlightSet = nextHighlightSet;
      activeSiteSet = nextActiveSiteSet;
      draw(null);
    },
  };
}
