import type { PlmLayerResult, ProteinData, SequenceLayerResult, StructureLayerResult } from "../bio/types";
import { I18N, type Lang } from "./i18n";

export interface Profile1dController {
  redraw: (hoverIdx?: number | null) => void;
  setPlm: (plmRes: PlmLayerResult | null) => void;
  setLang: (lang: Lang) => void;
  setOverlaySets: (nextEpitopeSetA: Set<number>, nextActiveSiteSetA: Set<number>) => void;
}

export function renderProfile1d(
  canvas: HTMLCanvasElement,
  tooltipEl: HTMLElement,
  protA: ProteinData,
  protB: ProteinData,
  seqRes: SequenceLayerResult,
  structRes: StructureLayerResult,
  initialPlmRes: PlmLayerResult | null,
  initialEpitopeSetA: Set<number>,
  initialLang: Lang = "cs",
  initialActiveSiteSetA: Set<number> = new Set(),
): Profile1dController {
  let plmRes = initialPlmRes;
  let lang: Lang = initialLang;
  let epitopeSetA = initialEpitopeSetA;
  let activeSiteSetA = initialActiveSiteSetA;
  const la = protA.seq.length;
  const lb = protB.seq.length;

  // Precompute 1D tracks
  const blosumMax = new Float32Array(la);
  const blosumAln = new Float32Array(la).fill(Number.NaN);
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

  const structNearest = new Float32Array(la);
  const structAln = new Float32Array(la).fill(Number.NaN);
  for (let i = 0; i < la; i++) {
    const dNear = structRes.nearestDist1d[i];
    structNearest[i] = 1 / (1 + (dNear / 5.0) * (dNear / 5.0));
    const dAln = structRes.alignedDist1d[i];
    if (!Number.isNaN(dAln)) {
      structAln[i] = 1 / (1 + (dAln / 5.0) * (dAln / 5.0));
    }
  }

  let ebaMax = new Float32Array(la).fill(Number.NaN);
  let ebaAln = new Float32Array(la).fill(Number.NaN);
  const rebuildPlmTracks = () => {
    ebaMax = new Float32Array(la).fill(Number.NaN);
    ebaAln = new Float32Array(la).fill(Number.NaN);
    if (!plmRes) return;
    for (let i = 0; i < Math.min(la, plmRes.la); i++) {
      let m = -Infinity;
      const off = i * plmRes.lb;
      for (let j = 0; j < plmRes.lb; j++) {
        if (plmRes.ebaMatrix[off + j] > m) m = plmRes.ebaMatrix[off + j];
      }
      ebaMax[i] = m;
    }
    for (const [i, j] of plmRes.plmAln.pairs) {
      if (i < plmRes.la && j < plmRes.lb) {
        ebaAln[i] = plmRes.ebaMatrix[i * plmRes.lb + j];
      }
    }
  };
  rebuildPlmTracks();

  const cssWidth = 1140;
  const cssHeight = 520;
  const padLeft = 64;
  const padRight = 24;
  const padTop = 34;
  const padBottom = 42;
  const trackGap = 24;
  const trackW = cssWidth - padLeft - padRight;
  const trackH = Math.floor((cssHeight - padTop - padBottom - 2 * trackGap) / 3);

  const drawPolyline = (
    ctx: CanvasRenderingContext2D,
    values: Float32Array,
    yTop: number,
    yMin: number,
    yMax: number,
    color: string,
    lineWidth: number,
    alpha = 1,
  ) => {
    ctx.save();
    ctx.strokeStyle = color;
    ctx.lineWidth = lineWidth;
    ctx.globalAlpha = alpha;
    ctx.beginPath();
    let started = false;
    const span = Math.max(yMax - yMin, 1e-6);

    for (let i = 0; i < la; i++) {
      const v = values[i];
      if (Number.isNaN(v)) {
        started = false;
        continue;
      }
      const x = padLeft + (la > 1 ? (i / (la - 1)) * trackW : trackW / 2);
      const y = yTop + trackH - ((v - yMin) / span) * trackH;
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

  const draw = (hoverIdx?: number | null) => {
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
    ctx.fillText(
      pt.title(protA.id, protB.id, epitopeSetA.size > 0),
      padLeft + trackW / 2,
      20,
    );

    let ebaMin = -1.5;
    let ebaMaxVal = 4.0;
    if (plmRes) {
      for (let i = 0; i < la; i++) {
        if (!Number.isNaN(ebaMax[i])) {
          if (ebaMax[i] > ebaMaxVal) ebaMaxVal = ebaMax[i] + 0.5;
          if (ebaMax[i] < ebaMin) ebaMin = ebaMax[i] - 0.3;
        }
        if (!Number.isNaN(ebaAln[i])) {
          if (ebaAln[i] < ebaMin) ebaMin = ebaAln[i] - 0.3;
        }
      }
    }

    const tracks = [
      {
        label: pt.ySeq,
        yMin: -4,
        yMax: 11,
        ticks: [-2, 0, 4, 8],
        series1: { data: blosumMax, color: "#4682b4", alpha: 0.48, lw: 1.4, name: pt.s1Seq },
        series2: { data: blosumAln, color: "#1e3a8a", alpha: 1, lw: 2.0, name: pt.s2Seq },
        refLine: null as number | null,
      },
      {
        label: pt.yStruct,
        yMin: 0,
        yMax: 1.05,
        ticks: [0, 0.25, 0.5, 0.75, 1.0],
        series1: { data: structNearest, color: "#3cb371", alpha: 0.5, lw: 1.4, name: pt.s1Struct },
        series2: { data: structAln, color: "#065f46", alpha: 1, lw: 2.0, name: pt.s2Struct },
        refLine: 0.5,
      },
      {
        label: pt.yPlm,
        yMin: ebaMin,
        yMax: ebaMaxVal,
        ticks: [0, 2, 4],
        series1: { data: ebaMax, color: "#da70d6", alpha: 0.55, lw: 1.4, name: pt.s1Plm },
        series2: { data: ebaAln, color: "#6b21a8", alpha: 1, lw: 2.0, name: pt.s2Plm },
        refLine: 2.0,
      },
    ];

    tracks.forEach((t, idx) => {
      const yTop = padTop + idx * (trackH + trackGap);

      // Epitope gold shading bounded strictly to resnums present in Protein A
      if (epitopeSetA.size > 0) {
        ctx.fillStyle = "rgba(250, 204, 21, 0.25)";
        const sliceW = Math.max(2, trackW / Math.max(la - 1, 1));
        for (let i = 0; i < la; i++) {
          if (epitopeSetA.has(protA.resnums[i])) {
            const x = padLeft + (la > 1 ? (i / (la - 1)) * trackW : trackW / 2);
            ctx.fillRect(x - sliceW / 2, yTop, sliceW, trackH);
          }
        }
      }

      // UniProt catalytic active-site vertical amber markers
      if (activeSiteSetA.size > 0) {
        ctx.save();
        ctx.strokeStyle = "#d97706";
        ctx.lineWidth = 1.6;
        ctx.setLineDash([3, 2]);
        for (let i = 0; i < la; i++) {
          if (activeSiteSetA.has(protA.resnums[i])) {
            const x = padLeft + (la > 1 ? (i / (la - 1)) * trackW : trackW / 2);
            ctx.beginPath();
            ctx.moveTo(x, yTop);
            ctx.lineTo(x, yTop + trackH);
            ctx.stroke();
          }
        }
        ctx.restore();
      }

      // Horizontal grid & ticks
      ctx.strokeStyle = "#e2e8f0";
      ctx.lineWidth = 1;
      const span = Math.max(t.yMax - t.yMin, 1e-6);
      for (const tk of t.ticks) {
        if (tk < t.yMin || tk > t.yMax) continue;
        const gy = yTop + trackH - ((tk - t.yMin) / span) * trackH;
        ctx.beginPath();
        ctx.moveTo(padLeft, gy);
        ctx.lineTo(padLeft + trackW, gy);
        ctx.stroke();

        ctx.fillStyle = "#475569";
        ctx.font = "10px system-ui, -apple-system, sans-serif";
        ctx.textAlign = "right";
        ctx.fillText(String(tk), padLeft - 6, gy + 3);
      }

      if (t.refLine !== null && t.refLine >= t.yMin && t.refLine <= t.yMax) {
        const ry = yTop + trackH - ((t.refLine - t.yMin) / span) * trackH;
        ctx.save();
        ctx.strokeStyle = "#64748b";
        ctx.setLineDash([4, 4]);
        ctx.beginPath();
        ctx.moveTo(padLeft, ry);
        ctx.lineTo(padLeft + trackW, ry);
        ctx.stroke();
        ctx.restore();
      }

      if (idx === 2 && !plmRes) {
        ctx.fillStyle = "#64748b";
        ctx.font = "12px system-ui, -apple-system, sans-serif";
        ctx.textAlign = "center";
        ctx.fillText(pt.plmEmpty, padLeft + trackW / 2, yTop + trackH / 2);
      } else {
        drawPolyline(ctx, t.series1.data, yTop, t.yMin, t.yMax, t.series1.color, t.series1.lw, t.series1.alpha);
        drawPolyline(ctx, t.series2.data, yTop, t.yMin, t.yMax, t.series2.color, t.series2.lw, t.series2.alpha);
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
      ctx.fillText(t.label, 0, 0);
      ctx.restore();

      // Legend top-right
      ctx.fillStyle = "rgba(255,255,255,0.88)";
      ctx.fillRect(padLeft + trackW - 295, yTop + 5, 290, 18);
      ctx.strokeStyle = "#cbd5e1";
      ctx.strokeRect(padLeft + trackW - 295, yTop + 5, 290, 18);

      ctx.fillStyle = t.series1.color;
      ctx.fillRect(padLeft + trackW - 288, yTop + 13, 12, 2.5);
      ctx.fillStyle = "#0f172a";
      ctx.font = "10px system-ui, -apple-system, sans-serif";
      ctx.textAlign = "left";
      ctx.fillText(t.series1.name, padLeft + trackW - 272, yTop + 17);

      ctx.fillStyle = t.series2.color;
      ctx.fillRect(padLeft + trackW - 150, yTop + 13, 12, 2.5);
      ctx.fillStyle = "#0f172a";
      ctx.fillText(t.series2.name, padLeft + trackW - 134, yTop + 17);

      // Hover line
      if (hoverIdx !== null && hoverIdx !== undefined && hoverIdx >= 0 && hoverIdx < la) {
        const hx = padLeft + (la > 1 ? (hoverIdx / (la - 1)) * trackW : trackW / 2);
        ctx.save();
        ctx.strokeStyle = "rgba(15, 23, 42, 0.7)";
        ctx.setLineDash([3, 3]);
        ctx.beginPath();
        ctx.moveTo(hx, yTop);
        ctx.lineTo(hx, yTop + trackH);
        ctx.stroke();
        ctx.restore();
      }
    });

    // Bottom X ticks
    const bottomY = padTop + 2 * (trackH + trackGap) + trackH;
    const step = la > 300 ? 50 : 20;
    ctx.fillStyle = "#334155";
    ctx.font = "10px system-ui, -apple-system, sans-serif";
    ctx.textAlign = "center";
    for (let i = 0; i < la; i += step) {
      const tx = padLeft + (la > 1 ? (i / (la - 1)) * trackW : trackW / 2);
      ctx.beginPath();
      ctx.moveTo(tx, bottomY);
      ctx.lineTo(tx, bottomY + 4);
      ctx.stroke();
      ctx.fillText(String(protA.resnums[i]), tx, bottomY + 15);
    }
    ctx.fillStyle = "#475569";
    ctx.font = "11px system-ui, -apple-system, sans-serif";
    ctx.fillText(pt.xAxis(protA.id), padLeft + trackW / 2, bottomY + 32);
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
    const idx = Math.min(la - 1, Math.max(0, Math.round(((x - padLeft) / trackW) * Math.max(la - 1, 1))));
    draw(idx);

    const bMax = blosumMax[idx].toFixed(0);
    const sSim = structNearest[idx].toFixed(2);
    const dNear = structRes.nearestDist1d[idx].toFixed(2);
    const ebaStr = !Number.isNaN(ebaMax[idx]) ? ebaMax[idx].toFixed(2) : "—";
    const pt = I18N[lang].profText;
    const isEpi = epitopeSetA.has(protA.resnums[idx]) ? I18N[lang].matTitles.tipEpi : "";
    const isAct = activeSiteSetA.has(protA.resnums[idx]) ? I18N[lang].matTitles.tipActiveSite : "";
    tooltipEl.style.display = "block";
    tooltipEl.innerHTML = `
      <strong>${pt.tipHead(protA.seq[idx], protA.resnums[idx])}</strong>${isEpi}${isAct}<br/>
      ${pt.tipBody(bMax, sSim, dNear, ebaStr)}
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
    setLang: (nextLang) => {
      lang = nextLang;
      draw(null);
    },
    setOverlaySets: (nextEpitopeSetA, nextActiveSiteSetA) => {
      epitopeSetA = nextEpitopeSetA;
      activeSiteSetA = nextActiveSiteSetA;
      draw(null);
    },
  };
}
