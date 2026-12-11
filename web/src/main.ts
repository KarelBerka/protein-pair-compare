import "./styles.css";
import { loadProtein } from "./bio/fetchProtein";
import { computePlmLayerFromEmbeddings } from "./bio/plm";
import { computeSequenceLayer, parseResidueRanges } from "./bio/sequence";
import { computeStructureLayer } from "./bio/structure";
import type { MotifRow, PlmLayerResult, ProteinData, SequenceLayerResult, StructureLayerResult } from "./bio/types";
import {
  buildInterpretation,
  buildSummaryRows,
  exportMotifsCsv,
  exportSummaryCsv,
  formatSuperposedPdbPair,
  downloadCanvasPng,
  downloadText,
  type SummaryRow,
} from "./ui/export";
import { renderSimilarityMatrices, type MatricesController } from "./ui/matrices";
import { PRESET_PAIRS } from "./ui/presets";
import { renderProfile1d, type Profile1dController } from "./ui/profile1d";
import { createViewer3D, type Viewer3DController } from "./ui/viewer3d";
import type { WorkerRequest, WorkerResponse } from "./workers/plm.worker";

interface UploadedStruct {
  name: string;
  text: string;
}

const el = <T extends HTMLElement>(id: string): T => document.getElementById(id) as T;

const presetBar = el<HTMLDivElement>("preset-bar");
const form = el<HTMLFormElement>("compare-form");
const protAIdInput = el<HTMLInputElement>("prot-a-id");
const protANameInput = el<HTMLInputElement>("prot-a-name");
const protAFileInput = el<HTMLInputElement>("prot-a-file");
const protAFileName = el<HTMLSpanElement>("prot-a-file-name");

const protBIdInput = el<HTMLInputElement>("prot-b-id");
const protBNameInput = el<HTMLInputElement>("prot-b-name");
const protBFileInput = el<HTMLInputElement>("prot-b-file");
const protBFileName = el<HTMLSpanElement>("prot-b-file-name");

const epitopesInput = el<HTMLInputElement>("epitopes-a");
const motifWindowInput = el<HTMLInputElement>("motif-window");
const plmModelSelect = el<HTMLSelectElement>("plm-model");
const trimSignalInput = el<HTMLInputElement>("trim-signal");

const runBtn = el<HTMLButtonElement>("run-btn");
const statusBox = el<HTMLDivElement>("status-box");
const statusText = el<HTMLSpanElement>("status-text");
const statusPct = el<HTMLSpanElement>("status-pct");
const progressFill = el<HTMLDivElement>("progress-fill");
const errorBox = el<HTMLDivElement>("error-box");

const resultsRoot = el<HTMLDivElement>("results-root");
const infoGrid = el<HTMLDivElement>("protein-info-grid");
const interpBanner = el<HTMLDivElement>("interpretation-banner");
const kpiGrid = el<HTMLDivElement>("kpi-grid");
const summaryTbody = el<HTMLTableSectionElement>("summary-table").querySelector("tbody")!;
const motifsStatus = el<HTMLDivElement>("motifs-status");
const motifsTbody = el<HTMLTableSectionElement>("motifs-table").querySelector("tbody")!;

const viewerContainer = el<HTMLDivElement>("viewer3d-container");
const viewerLegend = el<HTMLDivElement>("viewer3d-legend");
const toggleEpitopes = el<HTMLInputElement>("toggle-epitopes");
const toggleMotif = el<HTMLInputElement>("toggle-motif");
const reset3dBtn = el<HTMLButtonElement>("reset-3d-btn");
const downloadPdbBtn = el<HTMLButtonElement>("download-pdb-btn");

const exportSummaryBtn = el<HTMLButtonElement>("export-summary-btn");
const exportMotifsBtn = el<HTMLButtonElement>("export-motifs-btn");
const downloadMatricesBtn = el<HTMLButtonElement>("download-matrices-btn");
const downloadProfileBtn = el<HTMLButtonElement>("download-profile-btn");

const matricesCanvas = el<HTMLCanvasElement>("matrices-canvas");
const matricesTooltip = el<HTMLDivElement>("matrices-tooltip");
const profileCanvas = el<HTMLCanvasElement>("profile-canvas");
const profileTooltip = el<HTMLDivElement>("profile-tooltip");

let uploadedA: UploadedStruct | null = null;
let uploadedB: UploadedStruct | null = null;
let activePresetId = PRESET_PAIRS[0].id;
let activeRunId = 0;

let plmWorker: Worker | null = null;
let viewerCtrl: Viewer3DController | null = null;
let matricesCtrl: MatricesController | null = null;
let profileCtrl: Profile1dController | null = null;

let lastState: {
  protA: ProteinData;
  protB: ProteinData;
  seqRes: SequenceLayerResult;
  structRes: StructureLayerResult;
  plmRes: PlmLayerResult | null;
  summaryRows: SummaryRow[];
  epitopeSetA: Set<number>;
  activeMotif: MotifRow | null;
} | null = null;

function setStatus(message: string, percent?: number): void {
  statusBox.hidden = false;
  statusText.textContent = message;
  if (typeof percent === "number") {
    statusPct.textContent = `${percent} %`;
    progressFill.style.width = `${Math.max(0, Math.min(100, percent))}%`;
  } else {
    statusPct.textContent = "";
  }
}

function showError(msg: string): void {
  errorBox.hidden = false;
  errorBox.textContent = msg;
}

function clearError(): void {
  errorBox.hidden = true;
  errorBox.textContent = "";
}

function renderPresets(): void {
  presetBar.innerHTML = "";
  for (const preset of PRESET_PAIRS) {
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = `preset-btn${preset.id === activePresetId ? " active" : ""}`;
    btn.title = preset.description;
    btn.innerHTML = `
      <span class="preset-badge">${preset.badge}</span>
      <span class="preset-title">${preset.shortLabel}</span>
    `;
    btn.addEventListener("click", () => {
      activePresetId = preset.id;
      protAIdInput.value = preset.proteinAId;
      protANameInput.value = preset.proteinAName;
      protBIdInput.value = preset.proteinBId;
      protBNameInput.value = preset.proteinBName;
      epitopesInput.value = preset.epitopesA;
      uploadedA = null;
      uploadedB = null;
      protAFileInput.value = "";
      protBFileInput.value = "";
      protAFileName.textContent = "Žádný soubor (stáhne se automaticky)";
      protBFileName.textContent = "Žádný soubor (stáhne se automaticky)";
      renderPresets();
    });
    presetBar.appendChild(btn);
  }
}

async function handleFileSelect(
  input: HTMLInputElement,
  labelEl: HTMLSpanElement,
  idInput: HTMLInputElement,
  assign: (val: UploadedStruct | null) => void,
): Promise<void> {
  const file = input.files?.[0];
  if (!file) {
    assign(null);
    labelEl.textContent = "Žádný soubor (stáhne se automaticky)";
    return;
  }
  const text = await file.text();
  assign({ name: file.name, text });
  labelEl.textContent = `Načteno: ${file.name} (${Math.round(file.size / 1024)} kB)`;
  if (!idInput.value.trim()) {
    idInput.value = file.name.replace(/\.(pdb|cif|mmcif|ent)$/i, "");
  }
}

protAFileInput.addEventListener("change", () =>
  handleFileSelect(protAFileInput, protAFileName, protAIdInput, (v) => {
    uploadedA = v;
  }),
);
protBFileInput.addEventListener("change", () =>
  handleFileSelect(protBFileInput, protBFileName, protBIdInput, (v) => {
    uploadedB = v;
  }),
);

function meanPlddt(arr: Float64Array): number {
  if (arr.length === 0) return 0;
  let s = 0;
  for (let i = 0; i < arr.length; i++) s += arr[i];
  return s / arr.length;
}

function renderProteinInfo(protA: ProteinData, protB: ProteinData): void {
  const cards = [
    { role: "Protein A (referenční)", p: protA },
    { role: "Protein B (porovnávaný)", p: protB },
  ];
  infoGrid.innerHTML = cards
    .map(
      ({ role, p }) => `
      <div class="info-card">
        <h3>${role}: ${escapeHtml(p.label)}</h3>
        <dl class="info-meta">
          <dt>Zdroj:</dt><dd>${escapeHtml(p.source)}</dd>
          <dt>Organismus:</dt><dd>${escapeHtml(p.organism)}</dd>
          <dt>Řetězec / délka:</dt><dd>${escapeHtml(p.chainId)} • <b>${p.seq.length} AA</b></dd>
          <dt>Signální peptid:</dt><dd>${p.trimmedSignalLen ? `odstraněno ${p.trimmedSignalLen} AA` : "Ne"}</dd>
          <dt>Prům. pLDDT / B:</dt><dd>${meanPlddt(p.plddt).toFixed(1)}</dd>
        </dl>
      </div>
    `,
    )
    .join("");
}

function escapeHtml(s: string): string {
  return s
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

function renderSummaryAndKpis(
  seqRes: SequenceLayerResult,
  structRes: StructureLayerResult,
  plmRes: PlmLayerResult | null,
): SummaryRow[] {
  const interp = buildInterpretation(seqRes, structRes, plmRes);
  interpBanner.className = `interpretation-banner tone-${interp.tone}`;
  interpBanner.innerHTML = `
    <div class="interp-badge">${escapeHtml(interp.badge)}</div>
    <div>${escapeHtml(interp.text)}</div>
  `;

  const epiVal =
    structRes.epitopeStats && !Number.isNaN(structRes.epitopeStats.epitopeRmsdA)
      ? `${structRes.epitopeStats.epitopeRmsdA.toFixed(2)} Å`
      : "—";
  const epiSub = structRes.epitopeStats
    ? `${structRes.epitopeStats.epitopeAlignedRes}/${structRes.epitopeStats.epitopeTotalRes} rez. (${structRes.epitopeStats.epitopeWithin3APct.toFixed(0)} % <= 3 Å)`
    : "Epitopy nezadány";

  kpiGrid.innerHTML = `
    <div class="kpi-card">
      <div class="kpi-label">Sekvenční identita</div>
      <div class="kpi-val" style="color: var(--seq-color)">${seqRes.globalIdentityMinlenPct.toFixed(1)} %</div>
      <div class="kpi-sub">FAO/WHO 80-AA: ${seqRes.fao80.max80aaIdentityPct.toFixed(1)} % (${seqRes.fao80.faoWho80aaPositive ? "POZ." : "neg."})</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">3D TM-score (max)</div>
      <div class="kpi-val" style="color: var(--struct-color)">${structRes.tmMax.toFixed(3)}</div>
      <div class="kpi-sub">RMSD ${structRes.rmsdA.toFixed(2)} Å • ${structRes.alignedLen} AA</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">pLM EBA Z-skóre (lokální)</div>
      <div class="kpi-val" style="color: var(--plm-color)">${plmRes ? plmRes.plmMeanEba.toFixed(2) : "…"}</div>
      <div class="kpi-sub">${plmRes ? `r vs 3D = ${Number.isNaN(plmRes.corrEbaStruct) ? "N/A" : plmRes.corrEbaStruct.toFixed(3)}` : "Čeká na ESM-2 / vypnuto"}</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">3D RMSD epitopů A</div>
      <div class="kpi-val" style="color: var(--epi-color)">${epiVal}</div>
      <div class="kpi-sub">${epiSub}</div>
    </div>
  `;

  const rows = buildSummaryRows(seqRes, structRes, plmRes);
  summaryTbody.innerHTML = rows
    .map(
      (r) => `
      <tr>
        <td><b>${escapeHtml(r.layer)}</b></td>
        <td>${escapeHtml(r.metric)}</td>
        <td><code>${escapeHtml(r.value)}</code></td>
        <td>${escapeHtml(r.interpretation)}</td>
      </tr>
    `,
    )
    .join("");
  return rows;
}

function updateViewerLegend(
  protA: ProteinData,
  protB: ProteinData,
  epitopeSetA: Set<number>,
  activeMotif: MotifRow | null,
): void {
  const parts = [
    `<span><span class="legend-dot" style="background:#2563eb"></span>Protein A: <b>${escapeHtml(protA.id)}</b></span>`,
    `<span><span class="legend-dot" style="background:#94a3b8"></span>Protein B: <b>${escapeHtml(protB.id)}</b></span>`,
  ];
  if (epitopeSetA.size > 0) {
    parts.push(`<span><span class="legend-dot" style="background:#dc2626"></span>Epitopy A (${epitopeSetA.size} rez.)</span>`);
  }
  if (activeMotif) {
    parts.push(
      `<span><span class="legend-dot" style="background:#ea580c"></span>Motiv #${activeMotif.rank} A (${escapeHtml(activeMotif.spanA)})</span>`,
      `<span><span class="legend-dot" style="background:#be185d"></span>Motiv #${activeMotif.rank} B (${escapeHtml(activeMotif.spanB)})</span>`,
    );
  }
  viewerLegend.innerHTML = parts.join("");
}

function renderMotifsTable(plmRes: PlmLayerResult | null, statusMsg?: string): void {
  motifsTbody.innerHTML = "";
  if (!plmRes) {
    motifsStatus.textContent = statusMsg ?? "pLM vrstva zatím nebyla spočítána.";
    exportMotifsBtn.disabled = true;
    return;
  }

  exportMotifsBtn.disabled = plmRes.motifs.length === 0;
  const kindNote =
    plmRes.embeddingKind === "last_hidden_state"
      ? `hidden state (${plmRes.embeddingDim}-dim)`
      : `ONNX MLM log-odds profil (${plmRes.embeddingDim}-dim)`;
  motifsStatus.textContent = `Model ${plmRes.modelName} • ${kindNote} • ${plmRes.backend}. Kliknutím na řádek zvýrazníte motiv v 3D náhledu.`;

  plmRes.motifs.forEach((m, idx) => {
    const tr = document.createElement("tr");
    if (idx === 0) tr.classList.add("active-row");
    tr.innerHTML = `
      <td><b>${m.rank}</b></td>
      <td>${escapeHtml(m.spanA)}</td>
      <td><code>${escapeHtml(m.seqA)}</code></td>
      <td>${escapeHtml(m.spanB)}</td>
      <td><code>${escapeHtml(m.seqB)}</code></td>
      <td><b>${m.meanEbaZ.toFixed(2)}</b></td>
      <td>${m.meanCos.toFixed(3)}</td>
      <td>${m.seqIdentityPct.toFixed(1)} %</td>
      <td>${m.meanDistA.toFixed(2)} Å</td>
      <td>${escapeHtml(m.epitopeOverlap)}</td>
    `;
    tr.addEventListener("click", () => {
      motifsTbody.querySelectorAll("tr").forEach((row) => row.classList.remove("active-row"));
      tr.classList.add("active-row");
      if (lastState && viewerCtrl) {
        lastState.activeMotif = m;
        viewerCtrl.applyHighlights({
          showEpitopes: toggleEpitopes.checked,
          showMotif: toggleMotif.checked,
          activeMotif: m,
        });
        updateViewerLegend(lastState.protA, lastState.protB, lastState.epitopeSetA, m);
      }
    });
    motifsTbody.appendChild(tr);
  });
}

function getWorker(): Worker {
  if (!plmWorker) {
    plmWorker = new Worker(new URL("./workers/plm.worker.ts", import.meta.url), {
      type: "module",
    });
  }
  return plmWorker;
}

async function runComparison(): Promise<void> {
  const runId = ++activeRunId;
  clearError();
  runBtn.disabled = true;

  try {
    const protAId = protAIdInput.value.trim();
    const protAName = protANameInput.value.trim() || protAId;
    const protBId = protBIdInput.value.trim();
    const protBName = protBNameInput.value.trim() || protBId;
    const trimSignal = trimSignalInput.checked;
    const epitopeSetA = parseResidueRanges(epitopesInput.value);
    const motifWindow = Math.max(4, Math.min(30, parseInt(motifWindowInput.value, 10) || 10));
    const modelName = plmModelSelect.value;

    setStatus("Stahuji a parsuji 3D struktury (UniProt / AlphaFold / RCSB)…", 15);
    const [protA, protB] = await Promise.all([
      loadProtein(protAId, protAName, { trimSignal, uploadedFile: uploadedA }),
      loadProtein(protBId, protBName, { trimSignal, uploadedFile: uploadedB }),
    ]);
    if (runId !== activeRunId) return;

    setStatus("Počítám Vrstvu 1 (BLOSUM62 + FAO/WHO) a Vrstvu 2 (TM-align)…", 45);
    // Let UI paint before synchronous TM-align (~100-200 ms)
    await new Promise((r) => setTimeout(r, 15));
    if (runId !== activeRunId) return;

    const seqRes = computeSequenceLayer(protA.seq, protB.seq);
    const structRes = computeStructureLayer(protA, protB, epitopeSetA);

    resultsRoot.hidden = false;
    renderProteinInfo(protA, protB);
    const summaryRows = renderSummaryAndKpis(seqRes, structRes, null);
    renderMotifsTable(
      null,
      modelName === "off"
        ? "pLM analýza je vypnutá (přepněte model ESM-2 pro výpočet motivů)."
        : `Spouštím ESM-2 model (${modelName}) v prohlížeči…`,
    );

    if (viewerCtrl) viewerCtrl.destroy();
    viewerCtrl = createViewer3D(viewerContainer, protA, protB, structRes, epitopeSetA);
    viewerCtrl.applyHighlights({
      showEpitopes: toggleEpitopes.checked,
      showMotif: toggleMotif.checked,
      activeMotif: null,
    });
    updateViewerLegend(protA, protB, epitopeSetA, null);

    matricesCtrl = renderSimilarityMatrices(
      matricesCanvas,
      matricesTooltip,
      protA,
      protB,
      seqRes,
      structRes,
      null,
      epitopeSetA,
    );
    profileCtrl = renderProfile1d(
      profileCanvas,
      profileTooltip,
      protA,
      protB,
      seqRes,
      structRes,
      null,
      epitopeSetA,
    );

    lastState = {
      protA,
      protB,
      seqRes,
      structRes,
      plmRes: null,
      summaryRows,
      epitopeSetA,
      activeMotif: null,
    };

    if (modelName === "off") {
      setStatus("Hotovo (Vrstvy 1 a 2 dokončeny; pLM je vypnutý).", 100);
      runBtn.disabled = false;
      return;
    }

    setStatus(`Inicializuji pLM Worker (${modelName})…`, 55);
    const worker = getWorker();

    await new Promise<void>((resolve) => {
      const onMessage = (ev: MessageEvent<WorkerResponse>) => {
        const msg = ev.data;
        if (msg.id !== runId) return;

        if (msg.type === "progress") {
          const mappedPct = typeof msg.percent === "number" ? 55 + Math.round(msg.percent * 0.42) : undefined;
          setStatus(msg.message, mappedPct);
          return;
        }

        worker.removeEventListener("message", onMessage);

        if (msg.type === "error") {
          renderMotifsTable(null, `ESM-2 chyba: ${msg.error}`);
          showError(`pLM výpočet (ESM-2) selhal: ${msg.error}. Sekvenční a 3D analýza zůstává platná.`);
          setStatus("Dokončeno s chybou v pLM vrstvě.", 100);
          resolve();
          return;
        }

        if (runId !== activeRunId) {
          resolve();
          return;
        }

        const plmRes = computePlmLayerFromEmbeddings({
          protA,
          protB,
          structRes,
          embA: msg.embA,
          la: msg.la,
          embB: msg.embB,
          lb: msg.lb,
          dim: msg.dim,
          modelName,
          embeddingKind: msg.embeddingKind,
          backend: msg.backend,
          motifWindow,
          epitopeSetA,
        });

        const updatedRows = renderSummaryAndKpis(seqRes, structRes, plmRes);
        renderMotifsTable(plmRes);
        const topMotif = plmRes.motifs[0] ?? null;

        if (lastState) {
          lastState.plmRes = plmRes;
          lastState.summaryRows = updatedRows;
          lastState.activeMotif = topMotif;
        }

        if (viewerCtrl) {
          viewerCtrl.applyHighlights({
            showEpitopes: toggleEpitopes.checked,
            showMotif: toggleMotif.checked,
            activeMotif: topMotif,
          });
          updateViewerLegend(protA, protB, epitopeSetA, topMotif);
        }
        matricesCtrl?.setPlm(plmRes);
        profileCtrl?.setPlm(plmRes);

        setStatus(`Hotovo (všechny 3 vrstvy dokončeny • ${msg.backend}).`, 100);
        resolve();
      };

      worker.addEventListener("message", onMessage);
      const req: WorkerRequest = {
        id: runId,
        modelName,
        seqA: protA.seq,
        seqB: protB.seq,
      };
      worker.postMessage(req);
    });
  } catch (err) {
    if (runId === activeRunId) {
      showError(err instanceof Error ? err.message : String(err));
      setStatus("Výpočet přerušen chybou.", 0);
    }
  } finally {
    if (runId === activeRunId) {
      runBtn.disabled = false;
    }
  }
}

form.addEventListener("submit", (ev) => {
  ev.preventDefault();
  void runComparison();
});

toggleEpitopes.addEventListener("change", () => {
  if (lastState && viewerCtrl) {
    viewerCtrl.applyHighlights({
      showEpitopes: toggleEpitopes.checked,
      showMotif: toggleMotif.checked,
      activeMotif: lastState.activeMotif,
    });
  }
});

toggleMotif.addEventListener("change", () => {
  if (lastState && viewerCtrl) {
    viewerCtrl.applyHighlights({
      showEpitopes: toggleEpitopes.checked,
      showMotif: toggleMotif.checked,
      activeMotif: lastState.activeMotif,
    });
  }
});

reset3dBtn.addEventListener("click", () => viewerCtrl?.resetCamera());

downloadPdbBtn.addEventListener("click", () => {
  if (!lastState) return;
  const pdb = formatSuperposedPdbPair(lastState.protA, lastState.protB, lastState.structRes);
  downloadText(pdb, `superpozice_${lastState.protA.id}_vs_${lastState.protB.id}.pdb`);
});

exportSummaryBtn.addEventListener("click", () => {
  if (lastState) exportSummaryCsv(lastState.summaryRows);
});

exportMotifsBtn.addEventListener("click", () => {
  if (lastState?.plmRes) exportMotifsCsv(lastState.plmRes.motifs);
});

downloadMatricesBtn.addEventListener("click", () => downloadCanvasPng(matricesCanvas, "porovnani_3_matice.png"));
downloadProfileBtn.addEventListener("click", () => downloadCanvasPng(profileCanvas, "porovnani_1d_profil.png"));

renderPresets();
