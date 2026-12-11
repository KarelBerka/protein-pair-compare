import type { PlmLayerResult, ProteinData, SequenceLayerResult, StructureLayerResult } from "../bio/types";

type Rgb = [number, number, number];

function lerpColor(a: Rgb, b: Rgb, t: number): Rgb {
  return [
    Math.round(a[0] + (b[0] - a[0]) * t),
    Math.round(a[1] + (b[1] - a[1]) * t),
    Math.round(a[2] + (b[2] - a[2]) * t),
  ];
}

function samplePalette(stops: Rgb[], t: number): Rgb {
  const clamped = Math.max(0, Math.min(1, t));
  const scaled = clamped * (stops.length - 1);
  const idx = Math.min(Math.floor(scaled), stops.length - 2);
  return lerpColor(stops[idx], stops[idx + 1], scaled - idx);
}

const COOLWARM_STOPS: Rgb[] = [
  [59, 76, 192],
  [124, 159, 249],
  [221, 221, 221],
  [244, 152, 122],
  [180, 4, 38],
];

const VIRIDIS_STOPS: Rgb[] = [
  [68, 1, 84],
  [59, 82, 139],
  [33, 145, 140],
  [94, 201, 98],
  [253, 231, 37],
];

const MAGMA_STOPS: Rgb[] = [
  [0, 0, 4],
  [81, 18, 124],
  [183, 55, 121],
  [252, 137, 97],
  [252, 253, 191],
];

function buildHeatmapImageData(
  matrix: Float32Array,
  la: number,
  lb: number,
  matLa: number,
  matLb: number,
  vmin: number,
  vmax: number,
  stops: Rgb[],
): HTMLCanvasElement {
  const off = document.createElement("canvas");
  off.width = lb;
  off.height = la;
  const octx = off.getContext("2d")!;
  const img = octx.createImageData(lb, la);
  const data = img.data;
  const span = Math.max(vmax - vmin, 1e-6);

  // Fill background with soft slate for >1022 AA uncomputed regions
  for (let p = 0; p < data.length; p += 4) {
    data[p] = 241;
    data[p + 1] = 245;
    data[p + 2] = 249;
    data[p + 3] = 255;
  }

  const rows = Math.min(la, matLa);
  const cols = Math.min(lb, matLb);
  for (let i = 0; i < rows; i++) {
    // origin="lower": row i=0 at bottom -> canvas y = la - 1 - i
    const cy = la - 1 - i;
    const matRow = i * matLb;
    const imgRow = cy * lb;
    for (let j = 0; j < cols; j++) {
      const val = matrix[matRow + j];
      const [r, g, b] = samplePalette(stops, (val - vmin) / span);
      const px = (imgRow + j) * 4;
      data[px] = r;
      data[px + 1] = g;
      data[px + 2] = b;
      data[px + 3] = 255;
    }
  }
  octx.putImageData(img, 0, 0);
  return off;
}

function quantile(arr: Float32Array, q: number): number {
  const copy = Float32Array.from(arr);
  copy.sort();
  const idx = Math.min(copy.length - 1, Math.max(0, Math.floor(q * (copy.length - 1))));
  return copy[idx];
}

export interface MatricesController {
  redraw: (hoverPos?: { i: number; j: number } | null) => void;
  setPlm: (plmRes: PlmLayerResult | null) => void;
}

export function renderSimilarityMatrices(
  canvas: HTMLCanvasElement,
  tooltipEl: HTMLElement,
  protA: ProteinData,
  protB: ProteinData,
  seqRes: SequenceLayerResult,
  structRes: StructureLayerResult,
  initialPlmRes: PlmLayerResult | null,
  epitopeSetA: Set<number>,
): MatricesController {
  let plmRes = initialPlmRes;

  const la = protA.seq.length;
  const lb = protB.seq.length;

  const seqBitmap = buildHeatmapImageData(seqRes.seqMatrix, la, lb, la, lb, -4, 8, COOLWARM_STOPS);
  const structBitmap = buildHeatmapImageData(
    structRes.structSimMatrix,
    la,
    lb,
    la,
    lb,
    0,
    1,
    VIRIDIS_STOPS,
  );

  let plmBitmap: HTMLCanvasElement | null = null;
  let vmaxEba = 3.5;

  const rebuildPlmBitmap = () => {
    if (plmRes) {
      vmaxEba = Math.max(3.5, quantile(plmRes.ebaMatrix, 0.995));
      plmBitmap = buildHeatmapImageData(
        plmRes.ebaMatrix,
        la,
        lb,
        plmRes.la,
        plmRes.lb,
        -1.5,
        vmaxEba,
        MAGMA_STOPS,
      );
    } else {
      plmBitmap = null;
    }
  };
  rebuildPlmBitmap();

  const cssWidth = 1140;
  const cssHeight = 380;
  const panelLayouts: Array<{ x: number; y: number; w: number; h: number }> = [];

  const draw = (hoverPos?: { i: number; j: number } | null) => {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    canvas.width = cssWidth * dpr;
    canvas.height = cssHeight * dpr;
    canvas.style.width = "100%";
    canvas.style.height = "auto";

    const ctx = canvas.getContext("2d")!;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = "#ffffff";
    ctx.fillRect(0, 0, cssWidth, cssHeight);

    const padLeft = 58;
    const padTop = 52;
    const padBottom = 46;
    const panelGap = 62;
    const cbWidth = 12;
    const cbGap = 6;
    const panelW = Math.floor((cssWidth - padLeft - 24 - 2 * panelGap - 3 * (cbWidth + cbGap + 30)) / 3);
    const panelH = cssHeight - padTop - padBottom;

    panelLayouts.length = 0;

    const panels = [
      {
        title: "1. Sekvence (BLOSUM62)",
        subtitle: `Glob. identita: ${seqRes.globalIdentityMinlenPct.toFixed(1)} %`,
        bitmap: seqBitmap,
        stops: COOLWARM_STOPS,
        vmin: -4,
        vmax: 8,
        cbLabel: "BLOSUM62",
        path: seqRes.localPairs,
        pathColor: "#0f172a",
        pathLabel: "Lokální SW",
        hasData: true,
      },
      {
        title: "2. 3D Struktura (TM-align)",
        subtitle: `TM-score: ${structRes.tmMax.toFixed(3)}, RMSD: ${structRes.rmsdA.toFixed(2)} Å`,
        bitmap: structBitmap,
        stops: VIRIDIS_STOPS,
        vmin: 0,
        vmax: 1,
        cbLabel: "3D blízkost",
        path: structRes.alignedPairs,
        pathColor: "#ef4444",
        pathLabel: "TM-align cesta",
        hasData: true,
      },
      {
        title: "3. pLM Embeddingy (ESM-2 EBA)",
        subtitle: plmRes ? `Prům. EBA Z: ${plmRes.plmMeanEba.toFixed(2)}` : "Čeká se na ESM-2 / vypnuto",
        bitmap: plmBitmap,
        stops: MAGMA_STOPS,
        vmin: -1.5,
        vmax: vmaxEba,
        cbLabel: "EBA Z-skóre",
        path: plmRes?.plmAln.pairs ?? [],
        pathColor: "#22d3ee",
        pathLabel: "Lokální pLM",
        hasData: Boolean(plmBitmap),
      },
    ];

    panels.forEach((p, idx) => {
      const px = padLeft + idx * (panelW + panelGap + cbWidth + cbGap + 30);
      const py = padTop;
      panelLayouts.push({ x: px, y: py, w: panelW, h: panelH });

      // Title & subtitle
      ctx.fillStyle = "#0f172a";
      ctx.font = "600 12.5px system-ui, -apple-system, sans-serif";
      ctx.textAlign = "center";
      ctx.fillText(p.title, px + panelW / 2, py - 24);
      ctx.fillStyle = "#475569";
      ctx.font = "11px system-ui, -apple-system, sans-serif";
      ctx.fillText(p.subtitle, px + panelW / 2, py - 9);

      if (p.hasData && p.bitmap) {
        ctx.imageSmoothingEnabled = false;
        ctx.drawImage(p.bitmap, px, py, panelW, panelH);

        // Epitope ticks on left edge of panel 0
        if (idx === 0 && epitopeSetA.size > 0) {
          ctx.fillStyle = "#22c55e";
          for (let i = 0; i < la; i++) {
            if (epitopeSetA.has(protA.resnums[i])) {
              const yTop = py + ((la - 1 - i) / la) * panelH;
              const hTick = Math.max(1.5, panelH / la);
              ctx.fillRect(px, yTop, 6, hTick);
            }
          }
        }

        // Overlay alignment path
        if (p.path.length > 0) {
          ctx.fillStyle = p.pathColor;
          for (const [ai, bj] of p.path) {
            const cx = px + ((bj + 0.5) / lb) * panelW;
            const cy = py + ((la - 1 - ai + 0.5) / la) * panelH;
            ctx.beginPath();
            ctx.arc(cx, cy, 1.7, 0, Math.PI * 2);
            ctx.fill();
          }
          // Small legend pill
          ctx.fillStyle = "rgba(255,255,255,0.88)";
          ctx.fillRect(px + 6, py + 6, 94, 18);
          ctx.strokeStyle = "#cbd5e1";
          ctx.lineWidth = 1;
          ctx.strokeRect(px + 6, py + 6, 94, 18);
          ctx.fillStyle = p.pathColor;
          ctx.beginPath();
          ctx.arc(px + 15, py + 15, 3, 0, Math.PI * 2);
          ctx.fill();
          ctx.fillStyle = "#0f172a";
          ctx.font = "10px system-ui, -apple-system, sans-serif";
          ctx.textAlign = "left";
          ctx.fillText(p.pathLabel, px + 22, py + 18.5);
        }
      } else {
        ctx.fillStyle = "#f8fafc";
        ctx.fillRect(px, py, panelW, panelH);
        ctx.fillStyle = "#64748b";
        ctx.font = "12px system-ui, -apple-system, sans-serif";
        ctx.textAlign = "center";
        ctx.fillText("pLM vrstva zatím není k dispozici", px + panelW / 2, py + panelH / 2);
      }

      // Panel border
      ctx.strokeStyle = "#94a3b8";
      ctx.lineWidth = 1;
      ctx.strokeRect(px, py, panelW, panelH);

      // Axis ticks (X = B, Y = A on panel 0)
      ctx.fillStyle = "#334155";
      ctx.font = "10px system-ui, -apple-system, sans-serif";
      ctx.textAlign = "center";
      const xStep = lb > 250 ? 50 : 25;
      for (let j = 0; j < lb; j += xStep) {
        const tx = px + ((j + 0.5) / lb) * panelW;
        ctx.beginPath();
        ctx.moveTo(tx, py + panelH);
        ctx.lineTo(tx, py + panelH + 4);
        ctx.stroke();
        ctx.fillText(String(protB.resnums[j]), tx, py + panelH + 15);
      }
      ctx.fillStyle = "#475569";
      ctx.font = "11px system-ui, -apple-system, sans-serif";
      ctx.fillText(`Protein B: ${protB.id} (rezidua)`, px + panelW / 2, py + panelH + 34);

      if (idx === 0) {
        ctx.textAlign = "right";
        ctx.font = "10px system-ui, -apple-system, sans-serif";
        const yStep = la > 250 ? 50 : 25;
        for (let i = 0; i < la; i += yStep) {
          const ty = py + ((la - 1 - i + 0.5) / la) * panelH;
          ctx.beginPath();
          ctx.moveTo(px - 4, ty);
          ctx.lineTo(px, ty);
          ctx.stroke();
          ctx.fillText(String(protA.resnums[i]), px - 7, ty + 3);
        }
        ctx.save();
        ctx.translate(16, py + panelH / 2);
        ctx.rotate(-Math.PI / 2);
        ctx.textAlign = "center";
        ctx.font = "11px system-ui, -apple-system, sans-serif";
        ctx.fillStyle = "#475569";
        ctx.fillText(`Protein A: ${protA.id} (rezidua)`, 0, 0);
        ctx.restore();
      }

      // Colorbar
      const cbx = px + panelW + cbGap;
      for (let row = 0; row < panelH; row++) {
        const t = 1 - row / Math.max(panelH - 1, 1);
        const [r, g, b] = samplePalette(p.stops, t);
        ctx.fillStyle = `rgb(${r},${g},${b})`;
        ctx.fillRect(cbx, py + row, cbWidth, 1);
      }
      ctx.strokeStyle = "#94a3b8";
      ctx.strokeRect(cbx, py, cbWidth, panelH);

      ctx.fillStyle = "#475569";
      ctx.font = "9.5px system-ui, -apple-system, sans-serif";
      ctx.textAlign = "left";
      ctx.fillText(p.vmax.toFixed(1), cbx + cbWidth + 4, py + 7);
      ctx.fillText(((p.vmax + p.vmin) / 2).toFixed(1), cbx + cbWidth + 4, py + panelH / 2 + 3);
      ctx.fillText(p.vmin.toFixed(1), cbx + cbWidth + 4, py + panelH);

      // Synchronized crosshair
      if (hoverPos && hoverPos.i >= 0 && hoverPos.i < la && hoverPos.j >= 0 && hoverPos.j < lb) {
        const hx = px + ((hoverPos.j + 0.5) / lb) * panelW;
        const hy = py + ((la - 1 - hoverPos.i + 0.5) / la) * panelH;
        ctx.save();
        ctx.strokeStyle = "rgba(15, 23, 42, 0.7)";
        ctx.setLineDash([3, 3]);
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(hx, py);
        ctx.lineTo(hx, py + panelH);
        ctx.moveTo(px, hy);
        ctx.lineTo(px + panelW, hy);
        ctx.stroke();
        ctx.restore();
      }
    });
  };

  draw(null);

  canvas.onmousemove = (ev) => {
    const rect = canvas.getBoundingClientRect();
    const scaleX = cssWidth / rect.width;
    const scaleY = cssHeight / rect.height;
    const x = (ev.clientX - rect.left) * scaleX;
    const y = (ev.clientY - rect.top) * scaleY;

    let hit: { i: number; j: number } | null = null;
    for (const box of panelLayouts) {
      if (x >= box.x && x <= box.x + box.w && y >= box.y && y <= box.y + box.h) {
        const j = Math.min(lb - 1, Math.max(0, Math.floor(((x - box.x) / box.w) * lb)));
        const i = Math.min(la - 1, Math.max(0, Math.floor((1 - (y - box.y) / box.h) * la)));
        hit = { i, j };
        break;
      }
    }

    if (!hit) {
      tooltipEl.style.display = "none";
      draw(null);
      return;
    }

    draw(hit);
    const { i, j } = hit;
    const blosumVal = seqRes.seqMatrix[i * lb + j];
    const distVal = structRes.distMatrix[i * lb + j];
    const ebaVal =
      plmRes && i < plmRes.la && j < plmRes.lb
        ? plmRes.ebaMatrix[i * plmRes.lb + j].toFixed(2)
        : "—";
    const isEpi = epitopeSetA.has(protA.resnums[i]) ? " • Epitop A" : "";

    tooltipEl.style.display = "block";
    tooltipEl.innerHTML = `
      <strong>A: ${protA.seq[i]}${protA.resnums[i]}</strong> vs <strong>B: ${protB.seq[j]}${protB.resnums[j]}</strong>${isEpi}<br/>
      BLOSUM62: <b>${blosumVal.toFixed(0)}</b> | 3D vzdálenost: <b>${distVal.toFixed(2)} Å</b> | pLM EBA Z: <b>${ebaVal}</b>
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
      rebuildPlmBitmap();
      draw(null);
    },
  };
}
