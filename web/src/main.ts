import "./styles.css";
import { computeConformalLayer, parseCalibrationCsv } from "./bio/conformal";
import { computeEnzymeLayer } from "./bio/enzyme";
import { extractStructureMetadata, loadProtein } from "./bio/fetchProtein";
import { computePlmLayerFromEmbeddings } from "./bio/plm";
import { computeSequenceLayer, parseResidueRanges } from "./bio/sequence";
import { computeStructureLayer } from "./bio/structure";
import { computeZeropLayer } from "./bio/zerop";
import type {
  ConformalCalibrationData,
  ConformalLayerResult,
  EnzymeLayerResult,
  MotifRow,
  PlmLayerResult,
  ProteinData,
  SequenceLayerResult,
  StructureLayerResult,
  ZeropLayerResult,
} from "./bio/types";
import {
  buildInterpretation,
  buildSummaryRows,
  downloadCanvasPng,
  downloadText,
  exportMotifsCsv,
  exportSummaryCsv,
  formatSuperposedPdbPair,
  type SummaryRow,
} from "./ui/export";
import { renderDocsHtml } from "./ui/docs";
import { I18N, detectInitialLang, saveLang, type ExplanationKey, type Lang } from "./ui/i18n";
import { renderSimilarityMatrices, type MatricesController } from "./ui/matrices";
import { LOCALIZED_PRESETS, getPresetsForLang } from "./ui/presets";
import { renderProfile1d, type Profile1dController } from "./ui/profile1d";
import {
  TIER_HEX,
  tierConformal,
  tierDist3d,
  tierEcLevel,
  tierPlmCos,
  tierPlmEba,
  tierRmsdActiveSite,
  tierRmsdEpitope,
  tierSeqIdentity,
  tierTmScore,
  tierZeropFoldProb,
} from "./ui/thresholds";
import { createViewer3D, type Viewer3DController } from "./ui/viewer3d";
import type { WorkerRequest, WorkerResponse } from "./workers/plm.worker";

interface UploadedStruct {
  name: string;
  sizeKb: number;
  text: string;
}

type StatusState =
  | { kind: "none" }
  | { kind: "done_no_plm" }
  | { kind: "done_plm_err" }
  | { kind: "done_all"; backend: string }
  | { kind: "aborted" };

const el = <T extends HTMLElement>(id: string): T => document.getElementById(id) as T;

const tabBtnCompare = el<HTMLButtonElement>("tab-btn-compare");
const tabBtnDocs = el<HTMLButtonElement>("tab-btn-docs");
const tabPanelCompare = el<HTMLDivElement>("tab-panel-compare");
const tabPanelDocs = el<HTMLElement>("tab-panel-docs");
const docsContent = el<HTMLDivElement>("docs-content");
const langCsBtn = el<HTMLButtonElement>("lang-cs-btn");
const langEnBtn = el<HTMLButtonElement>("lang-en-btn");
const presetBar = el<HTMLDivElement>("preset-bar");
const presetsToggleBtn = el<HTMLButtonElement>("presets-toggle-btn");
const form = el<HTMLFormElement>("compare-form");
const protAIdInput = el<HTMLInputElement>("prot-a-id");
const protANameInput = el<HTMLInputElement>("prot-a-name");
const protAFileInput = el<HTMLInputElement>("prot-a-file");
const protAFileName = el<HTMLSpanElement>("prot-a-file-name");

const protBIdInput = el<HTMLInputElement>("prot-b-id");
const protBNameInput = el<HTMLInputElement>("prot-b-name");
const protBFileInput = el<HTMLInputElement>("prot-b-file");
const protBFileName = el<HTMLSpanElement>("prot-b-file-name");

const modeEpitopeInput = el<HTMLInputElement>("mode-epitope");
const modeEnzymeInput = el<HTMLInputElement>("mode-enzyme");
const modeZeropInput = el<HTMLInputElement>("mode-zerop");
const conformalCalField = el<HTMLLabelElement>("conformal-cal-field");
const conformalCalFileInput = el<HTMLInputElement>("conformal-cal-file");
const conformalCalName = el<HTMLSpanElement>("conformal-cal-name");
const epitopesField = el<HTMLLabelElement>("epitopes-field");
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
const limitationsBanner = el<HTMLDivElement>("limitations-banner");
const infoGrid = el<HTMLDivElement>("protein-info-grid");
const interpBanner = el<HTMLDivElement>("interpretation-banner");
const kpiGrid = el<HTMLDivElement>("kpi-grid");
const thresholdLegend = el<HTMLDivElement>("threshold-legend");
const summaryTheadRow = el<HTMLTableRowElement>("summary-thead-row");
const summaryTbody = el<HTMLTableSectionElement>("summary-table").querySelector("tbody")!;
const motifsStatus = el<HTMLDivElement>("motifs-status");
const motifsTheadRow = el<HTMLTableRowElement>("motifs-thead-row");
const motifsTbody = el<HTMLTableSectionElement>("motifs-table").querySelector("tbody")!;

const viewerContainer = el<HTMLDivElement>("viewer3d-container");
const viewerLegend = el<HTMLDivElement>("viewer3d-legend");
const wrapToggleEpitopes = el<HTMLLabelElement>("wrap-toggle-epitopes");
const toggleEpitopes = el<HTMLInputElement>("toggle-epitopes");
const wrapToggleActiveSites = el<HTMLLabelElement>("wrap-toggle-active-sites");
const toggleActiveSites = el<HTMLInputElement>("toggle-active-sites");
const toggleMotif = el<HTMLInputElement>("toggle-motif");
const reset3dBtn = el<HTMLButtonElement>("reset-3d-btn");
const downloadPdbBtn = el<HTMLButtonElement>("download-pdb-btn");

const exportSummaryBtn = el<HTMLButtonElement>("export-summary-btn");
const exportMotifsBtn = el<HTMLButtonElement>("export-motifs-btn");
const downloadMatricesBtn = el<HTMLButtonElement>("download-matrices-btn");
const downloadProfileBtn = el<HTMLButtonElement>("download-profile-btn");
const downloadProfileBBtn = el<HTMLButtonElement>("download-profile-b-btn");

const matricesCanvas = el<HTMLCanvasElement>("matrices-canvas");
const matricesTooltip = el<HTMLDivElement>("matrices-tooltip");
const profileCanvas = el<HTMLCanvasElement>("profile-canvas");
const profileTooltip = el<HTMLDivElement>("profile-tooltip");
const profileBCanvas = el<HTMLCanvasElement>("profile-b-canvas");
const profileBTooltip = el<HTMLDivElement>("profile-b-tooltip");
const metricBubble = el<HTMLDivElement>("metric-bubble");

let currentLang: Lang = detectInitialLang();
let uploadedA: UploadedStruct | null = null;
let uploadedB: UploadedStruct | null = null;
let uploadedConformalCal: ConformalCalibrationData | null = null;
const INITIAL_PRESET_COUNT = 3;
let showAllPresets = false;
let activeTab: "compare" | "docs" = window.location.hash === "#docs" ? "docs" : "compare";
let activePresetId: string | null = LOCALIZED_PRESETS[0].id;
let activeRunId = 0;
let lastStatusState: StatusState = { kind: "none" };
let activeTipTarget: HTMLElement | null = null;
let userEditedNameA = false;
let userEditedNameB = false;
let nameLookupSeqA = 0;
let nameLookupSeqB = 0;
let nameDebounceTimerA: number | null = null;
let nameDebounceTimerB: number | null = null;

let plmWorker: Worker | null = null;
let viewerCtrl: Viewer3DController | null = null;
let matricesCtrl: MatricesController | null = null;
let profileCtrl: Profile1dController | null = null;
let profileBCtrl: Profile1dController | null = null;

let lastState: {
  protA: ProteinData;
  protB: ProteinData;
  seqRes: SequenceLayerResult;
  structRes: StructureLayerResult;
  plmRes: PlmLayerResult | null;
  enzymeRes: EnzymeLayerResult;
  zeropRes: ZeropLayerResult;
  conformalRes: ConformalLayerResult;
  summaryRows: SummaryRow[];
  epitopeSetA: Set<number>;
  activeMotif: MotifRow | null;
  modelNameUsed: string;
  plmErrorMsg?: string;
} | null = null;

function isEpitopeMode(): boolean {
  return modeEpitopeInput.checked;
}

function isEnzymeMode(): boolean {
  return modeEnzymeInput.checked;
}

function isZeropMode(): boolean {
  return modeZeropInput.checked;
}

function syncModeFieldVisibility(): void {
  epitopesField.hidden = !isEpitopeMode();
  conformalCalField.hidden = !isZeropMode();
}

function updateLimitationsBanner(
  protA: ProteinData,
  protB: ProteinData,
  plmRes: PlmLayerResult | null,
  conformalRes: ConformalLayerResult | null,
  modelNameUsed: string,
): void {
  const tr = t();
  const warnings: string[] = [];
  if (modelNameUsed !== "off" && (protA.seq.length > 1022 || protB.seq.length > 1022)) {
    warnings.push(tr.limWarnTruncate(protA.seq.length, protB.seq.length));
  }
  if (plmRes && plmRes.embeddingKind === "logits_profile") {
    warnings.push(tr.limWarnLogits(plmRes.embeddingDim));
  }
  if (isZeropMode() && conformalRes && !conformalRes.isEmpirical) {
    warnings.push(tr.limWarnPrior);
  }
  if (warnings.length === 0) {
    limitationsBanner.hidden = true;
    limitationsBanner.innerHTML = "";
  } else {
    limitationsBanner.hidden = false;
    limitationsBanner.innerHTML = `<ul>${warnings.map((w) => `<li>${escapeHtml(w)}</li>`).join("")}</ul>`;
  }
}

function t() {
  return I18N[currentLang];
}

function escapeHtml(s: string): string {
  return s
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

function tipHtml(key: ExplanationKey, innerHtml: string): string {
  return `<span class="has-tip" data-tip-key="${key}" tabindex="0">${innerHtml}<span class="tip-icon" aria-hidden="true">i</span></span>`;
}

function positionBubble(target: HTMLElement): void {
  const key = target.dataset.tipKey as ExplanationKey | undefined;
  if (!key) return;
  const entry = t().explanations[key];
  if (!entry) return;

  metricBubble.innerHTML = `
    <div class="metric-bubble-title">${escapeHtml(entry.title)}</div>
    <div class="metric-bubble-body">${escapeHtml(entry.body)}</div>
  `;
  metricBubble.hidden = false;

  const targetRect = target.getBoundingClientRect();
  const bubbleRect = metricBubble.getBoundingClientRect();
  const margin = 10;

  let top = targetRect.top - bubbleRect.height - margin;
  if (top < 10) {
    top = targetRect.bottom + margin;
  }
  if (top + bubbleRect.height > window.innerHeight - 10) {
    top = Math.max(10, window.innerHeight - bubbleRect.height - 10);
  }

  let left = targetRect.left + targetRect.width / 2 - bubbleRect.width / 2;
  left = Math.max(12, Math.min(window.innerWidth - bubbleRect.width - 12, left));

  metricBubble.style.top = `${Math.round(top)}px`;
  metricBubble.style.left = `${Math.round(left)}px`;
}

function hideBubble(): void {
  activeTipTarget = null;
  metricBubble.hidden = true;
}

document.addEventListener("mouseover", (ev) => {
  const target = (ev.target as HTMLElement | null)?.closest<HTMLElement>("[data-tip-key]") ?? null;
  if (target) {
    activeTipTarget = target;
    positionBubble(target);
  }
});

document.addEventListener("mouseout", (ev) => {
  if (!activeTipTarget) return;
  const related = (ev.relatedTarget as HTMLElement | null)?.closest<HTMLElement>("[data-tip-key]") ?? null;
  if (related !== activeTipTarget) {
    hideBubble();
  }
});

document.addEventListener("focusin", (ev) => {
  const target = (ev.target as HTMLElement | null)?.closest<HTMLElement>("[data-tip-key]") ?? null;
  if (target) {
    activeTipTarget = target;
    positionBubble(target);
  }
});

document.addEventListener("focusout", (ev) => {
  if (!activeTipTarget) return;
  const related = (ev.relatedTarget as HTMLElement | null)?.closest<HTMLElement>("[data-tip-key]") ?? null;
  if (!related) hideBubble();
});

window.addEventListener(
  "scroll",
  () => {
    if (activeTipTarget && !metricBubble.hidden) {
      positionBubble(activeTipTarget);
    }
  },
  { passive: true },
);

function setStatus(message: string, percent?: number): void {
  statusBox.hidden = false;
  statusText.textContent = message;
  if (typeof percent === "number") {
    statusPct.textContent = `${percent}${currentLang === "cs" ? " %" : "%"}`;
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

function renderDocs(): void {
  docsContent.innerHTML = renderDocsHtml(currentLang);
}

function setActiveTab(tab: "compare" | "docs", updateHash = true): void {
  activeTab = tab;
  const isDocs = tab === "docs";
  tabBtnCompare.classList.toggle("active", !isDocs);
  tabBtnDocs.classList.toggle("active", isDocs);
  tabBtnCompare.setAttribute("aria-selected", String(!isDocs));
  tabBtnDocs.setAttribute("aria-selected", String(isDocs));
  tabPanelCompare.hidden = isDocs;
  tabPanelDocs.hidden = !isDocs;
  if (updateHash) {
    window.history.replaceState(null, "", isDocs ? "#docs" : "#compare");
  }
}

function renderPresets(): void {
  presetBar.innerHTML = "";
  const presets = getPresetsForLang(currentLang);
  const hiddenCount = Math.max(0, presets.length - INITIAL_PRESET_COUNT);
  const visiblePresets = showAllPresets ? presets : presets.slice(0, INITIAL_PRESET_COUNT);

  for (const preset of visiblePresets) {
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = `preset-btn${preset.id === activePresetId ? " active" : ""}`;
    btn.title = preset.description;
    btn.innerHTML = `
      <span class="preset-badge">${escapeHtml(preset.badge)}</span>
      <span class="preset-title">${escapeHtml(preset.shortLabel)}</span>
    `;
    btn.addEventListener("click", () => {
      activePresetId = preset.id;
      protAIdInput.value = preset.proteinAId;
      protANameInput.value = preset.proteinAName;
      protBIdInput.value = preset.proteinBId;
      protBNameInput.value = preset.proteinBName;
      userEditedNameA = false;
      userEditedNameB = false;
      nameLookupSeqA++;
      nameLookupSeqB++;
      if (nameDebounceTimerA !== null) {
        window.clearTimeout(nameDebounceTimerA);
        nameDebounceTimerA = null;
      }
      if (nameDebounceTimerB !== null) {
        window.clearTimeout(nameDebounceTimerB);
        nameDebounceTimerB = null;
      }
      epitopesInput.value = preset.epitopesA;
      modeEpitopeInput.checked = preset.epitopeMode;
      modeEnzymeInput.checked = preset.enzymeMode;
      syncModeFieldVisibility();
      uploadedA = null;
      uploadedB = null;
      protAFileInput.value = "";
      protBFileInput.value = "";
      protAFileName.textContent = t().noFile;
      protBFileName.textContent = t().noFile;
      renderPresets();
    });
    presetBar.appendChild(btn);
  }

  if (hiddenCount <= 0) {
    presetsToggleBtn.hidden = true;
  } else {
    presetsToggleBtn.hidden = false;
    presetsToggleBtn.setAttribute("aria-expanded", String(showAllPresets));
    presetsToggleBtn.textContent = showAllPresets ? t().lessExamples : t().moreExamples(hiddenCount);
  }
}

async function handleFileSelect(
  input: HTMLInputElement,
  labelEl: HTMLSpanElement,
  idInput: HTMLInputElement,
  nameInput: HTMLInputElement,
  assign: (val: UploadedStruct | null) => void,
  setUserEdited: (val: boolean) => void,
  bumpSeq: () => void,
): Promise<void> {
  const file = input.files?.[0];
  if (!file) {
    assign(null);
    labelEl.textContent = t().noFile;
    return;
  }
  bumpSeq();
  const text = await file.text();
  const sizeKb = Math.round(file.size / 1024);
  assign({ name: file.name, sizeKb, text });
  labelEl.textContent = t().loadedFile(file.name, sizeKb);
  const baseName = file.name.replace(/\.(pdb|cif|mmcif|ent)$/i, "");
  if (!idInput.value.trim()) {
    idInput.value = baseName;
  }
  const lower = file.name.toLowerCase();
  const isCif = lower.endsWith(".cif") || lower.endsWith(".mmcif");
  const identVal = idInput.value.trim();
  const chainId = identVal.includes(":") ? identVal.split(":", 2)[1].trim() || undefined : undefined;
  const fileMeta = extractStructureMetadata(text, isCif, chainId);
  nameInput.value = fileMeta.name || baseName;
  nameInput.placeholder = t().namePlaceholder;
  setUserEdited(false);
}

function isRemoteProteinId(ident: string): boolean {
  const s = ident.trim();
  return (
    /^[0-9][A-Za-z0-9]{3}(:[A-Za-z0-9]+)?$/.test(s) ||
    /^[A-Za-z0-9]{6,10}(:[A-Za-z0-9]+)?$/.test(s)
  );
}

async function autoResolveProteinName(slot: "A" | "B"): Promise<void> {
  const idInput = slot === "A" ? protAIdInput : protBIdInput;
  const nameInput = slot === "A" ? protANameInput : protBNameInput;
  const uploaded = slot === "A" ? uploadedA : uploadedB;
  if (uploaded) return;

  const ident = idInput.value.trim();
  if (!isRemoteProteinId(ident)) {
    nameInput.placeholder = t().namePlaceholder;
    return;
  }

  const seq = slot === "A" ? ++nameLookupSeqA : ++nameLookupSeqB;
  nameInput.placeholder = t().nameLoadingPlaceholder;
  try {
    const prot = await loadProtein(ident, "", { trimSignal: trimSignalInput.checked });
    const isLatest = slot === "A" ? seq === nameLookupSeqA : seq === nameLookupSeqB;
    const isUserEdited = slot === "A" ? userEditedNameA : userEditedNameB;
    if (isLatest && !isUserEdited && idInput.value.trim() === ident) {
      nameInput.value = prot.fullName;
    }
  } catch {
    // Keep silent while typing; full errors are reported when running the comparison.
  } finally {
    const isLatest = slot === "A" ? seq === nameLookupSeqA : seq === nameLookupSeqB;
    if (isLatest) {
      nameInput.placeholder = t().namePlaceholder;
    }
  }
}

function onProteinIdInput(slot: "A" | "B", immediate: boolean): void {
  const nameInput = slot === "A" ? protANameInput : protBNameInput;
  if (activePresetId !== null) {
    activePresetId = null;
    renderPresets();
  }
  if (slot === "A") {
    if (uploadedA) {
      uploadedA = null;
      protAFileInput.value = "";
      protAFileName.textContent = t().noFile;
    }
    userEditedNameA = false;
    nameLookupSeqA++;
    if (nameDebounceTimerA !== null) {
      window.clearTimeout(nameDebounceTimerA);
      nameDebounceTimerA = null;
    }
  } else {
    if (uploadedB) {
      uploadedB = null;
      protBFileInput.value = "";
      protBFileName.textContent = t().noFile;
    }
    userEditedNameB = false;
    nameLookupSeqB++;
    if (nameDebounceTimerB !== null) {
      window.clearTimeout(nameDebounceTimerB);
      nameDebounceTimerB = null;
    }
  }

  nameInput.value = "";

  if (immediate) {
    void autoResolveProteinName(slot);
  } else {
    const timer = window.setTimeout(() => {
      if (slot === "A") nameDebounceTimerA = null;
      else nameDebounceTimerB = null;
      void autoResolveProteinName(slot);
    }, 500);
    if (slot === "A") nameDebounceTimerA = timer;
    else nameDebounceTimerB = timer;
  }
}

protANameInput.addEventListener("input", () => {
  userEditedNameA = protANameInput.value.trim().length > 0;
});
protBNameInput.addEventListener("input", () => {
  userEditedNameB = protBNameInput.value.trim().length > 0;
});

protAIdInput.addEventListener("input", () => onProteinIdInput("A", false));
protAIdInput.addEventListener("change", () => onProteinIdInput("A", true));
protBIdInput.addEventListener("input", () => onProteinIdInput("B", false));
protBIdInput.addEventListener("change", () => onProteinIdInput("B", true));

protAFileInput.addEventListener("change", () =>
  handleFileSelect(
    protAFileInput,
    protAFileName,
    protAIdInput,
    protANameInput,
    (v) => {
      uploadedA = v;
    },
    (val) => {
      userEditedNameA = val;
    },
    () => {
      nameLookupSeqA++;
    },
  ),
);
protBFileInput.addEventListener("change", () =>
  handleFileSelect(
    protBFileInput,
    protBFileName,
    protBIdInput,
    protBNameInput,
    (v) => {
      uploadedB = v;
    },
    (val) => {
      userEditedNameB = val;
    },
    () => {
      nameLookupSeqB++;
    },
  ),
);

function meanPlddt(arr: Float64Array): number {
  if (arr.length === 0) return 0;
  let s = 0;
  for (let i = 0; i < arr.length; i++) s += arr[i];
  return s / arr.length;
}

function renderProteinInfo(protA: ProteinData, protB: ProteinData): void {
  const tr = t();
  const showEnzymeMeta = isEnzymeMode();
  const cards = [
    { role: tr.roleA, p: protA },
    { role: tr.roleB, p: protB },
  ];
  infoGrid.innerHTML = cards
    .map(
      ({ role, p }) => {
        const ecTxt = p.ecNumbers.length ? p.ecNumbers.join(", ") : tr.metaNone;
        const actTxt = p.activeSites.length
          ? `${p.activeSites.length} (${p.activeSites.map((s) => (s.start === s.end ? String(s.start) : `${s.start}–${s.end}`)).join(", ")})`
          : tr.metaNone;
        return `
      <div class="info-card">
        <h3>${escapeHtml(role)}: ${escapeHtml(p.label)}</h3>
        <dl class="info-meta">
          <dt>${escapeHtml(tr.metaSource)}</dt><dd>${escapeHtml(p.source)}</dd>
          <dt>${escapeHtml(tr.metaOrganism)}</dt><dd>${escapeHtml(p.organism)}</dd>
          <dt>${escapeHtml(tr.metaChainLen)}</dt><dd>${escapeHtml(p.chainId)} • <b>${p.seq.length} AA</b></dd>
          <dt>${escapeHtml(tr.metaSignal)}</dt><dd>${p.trimmedSignalLen ? escapeHtml(tr.metaSignalRemoved(p.trimmedSignalLen)) : escapeHtml(tr.metaNo)}</dd>
          <dt>${escapeHtml(tr.metaPlddt)}</dt><dd>${meanPlddt(p.plddt).toFixed(1)}</dd>
          ${showEnzymeMeta ? `<dt>${escapeHtml(tr.metaEc)}</dt><dd><code>${escapeHtml(ecTxt)}</code></dd>` : ""}
          ${showEnzymeMeta ? `<dt>${escapeHtml(tr.metaActiveSites)}</dt><dd>${escapeHtml(actTxt)}</dd>` : ""}
        </dl>
      </div>
    `;
      },
    )
    .join("");
}

function renderSummaryAndKpis(
  seqRes: SequenceLayerResult,
  structRes: StructureLayerResult,
  plmRes: PlmLayerResult | null,
  enzymeRes: EnzymeLayerResult | null,
  zeropRes: ZeropLayerResult | null,
  conformalRes: ConformalLayerResult | null,
): SummaryRow[] {
  const tr = t();
  const pctSuffix = currentLang === "cs" ? " %" : "%";
  const includeEpitope = isEpitopeMode();
  const activeEnzymeRes = isEnzymeMode() ? enzymeRes : null;
  const activeZeropRes = isZeropMode() ? zeropRes : null;
  const activeConformalRes = isZeropMode() ? conformalRes : null;
  const opts = {
    includeEpitope,
    enzymeRes: activeEnzymeRes,
    zeropRes: activeZeropRes,
    conformalRes: activeConformalRes,
  };

  const interp = buildInterpretation(seqRes, structRes, plmRes, currentLang, opts);
  interpBanner.className = `interpretation-banner tone-${interp.tone}`;
  interpBanner.innerHTML = `
    <div class="interp-badge">${escapeHtml(interp.badge)}</div>
    <div>${escapeHtml(interp.text)}</div>
  `;
  if (lastState) {
    updateLimitationsBanner(lastState.protA, lastState.protB, plmRes, activeConformalRes, lastState.modelNameUsed);
  }

  const seqSub = includeEpitope
    ? tr.kpiSeqSub(seqRes.fao80.max80aaIdentityPct, seqRes.fao80.faoWho80aaPositive)
    : tr.kpiSeqSubGeneral(seqRes.localIdentityPct, seqRes.localScore);

  const seqTier = tierSeqIdentity(seqRes.globalIdentityMinlenPct);
  const tmTier = tierTmScore(structRes.tmMax);
  const plmTier = plmRes ? tierPlmEba(plmRes.plmMeanEba) : "neutral";

  const kpiCards: string[] = [
    `
    <div class="kpi-card tier-${seqTier}">
      <div class="kpi-label">${escapeHtml(tr.kpiSeqLabel)}</div>
      <div class="kpi-val" style="color: ${TIER_HEX[seqTier]}">${tipHtml("globalSeqId", `${seqRes.globalIdentityMinlenPct.toFixed(1)}${pctSuffix}`)}</div>
      <div class="kpi-sub">${escapeHtml(seqSub)}</div>
    </div>`,
    `
    <div class="kpi-card tier-${tmTier}">
      <div class="kpi-label">${escapeHtml(tr.kpiTmLabel)}</div>
      <div class="kpi-val" style="color: ${TIER_HEX[tmTier]}">${tipHtml("tmScore", structRes.tmMax.toFixed(3))}</div>
      <div class="kpi-sub">${escapeHtml(tr.kpiTmSub(structRes.rmsdA, structRes.alignedLen))}</div>
    </div>`,
    `
    <div class="kpi-card tier-${plmTier}">
      <div class="kpi-label">${escapeHtml(tr.kpiPlmLabel)}</div>
      <div class="kpi-val" style="color: ${TIER_HEX[plmTier]}">${tipHtml("plmLocalEba", plmRes ? plmRes.plmMeanEba.toFixed(2) : "…")}</div>
      <div class="kpi-sub">${escapeHtml(plmRes ? tr.kpiPlmCorr(plmRes.corrEbaStruct) : tr.kpiPlmWaiting)}</div>
    </div>`,
  ];

  if (includeEpitope) {
    const epiVal =
      structRes.epitopeStats && !Number.isNaN(structRes.epitopeStats.epitopeRmsdA)
        ? `${structRes.epitopeStats.epitopeRmsdA.toFixed(2)} Å`
        : "—";
    const epiTier =
      structRes.epitopeStats && !Number.isNaN(structRes.epitopeStats.epitopeRmsdA)
        ? tierRmsdEpitope(structRes.epitopeStats.epitopeRmsdA)
        : "neutral";
    const epiSub = structRes.epitopeStats
      ? tr.kpiEpiSub(
          structRes.epitopeStats.epitopeAlignedRes,
          structRes.epitopeStats.epitopeTotalRes,
          structRes.epitopeStats.epitopeWithin3APct,
        )
      : tr.kpiEpiNone;
    kpiCards.push(`
    <div class="kpi-card tier-${epiTier}">
      <div class="kpi-label">${escapeHtml(tr.kpiEpiLabel)}</div>
      <div class="kpi-val" style="color: ${TIER_HEX[epiTier]}">${tipHtml("epitopeRmsd", epiVal)}</div>
      <div class="kpi-sub">${escapeHtml(epiSub)}</div>
    </div>`);
  }

  if (activeEnzymeRes) {
    const ec = activeEnzymeRes.ec;
    const ecVal = ec.maxMatchLevel !== null ? `L${ec.maxMatchLevel}/4` : "—";
    const ecTier = tierEcLevel(ec.maxMatchLevel);
    const ecSub =
      ec.bestPair !== null
        ? tr.kpiEcSub(`${ec.bestPair[0]} vs ${ec.bestPair[1]}`, activeEnzymeRes.sharedRhea.length)
        : tr.kpiEcUnannotated;
    kpiCards.push(`
    <div class="kpi-card tier-${ecTier}">
      <div class="kpi-label">${escapeHtml(tr.kpiEcLabel)}</div>
      <div class="kpi-val" style="color: ${TIER_HEX[ecTier]}">${tipHtml("enzymeEc", escapeHtml(ecVal))}</div>
      <div class="kpi-sub">${escapeHtml(ecSub)}</div>
    </div>`);

    const act = activeEnzymeRes.activeSiteStats;
    const actVal = act && !Number.isNaN(act.rmsdA) ? `${act.rmsdA.toFixed(2)} Å` : "—";
    const actTier = act && !Number.isNaN(act.rmsdA) ? tierRmsdActiveSite(act.rmsdA) : "neutral";
    const actSub = act ? tr.kpiActSub(act.conservedAa, act.alignedRes, act.conservedPct) : tr.kpiActNone;
    kpiCards.push(`
    <div class="kpi-card tier-${actTier}">
      <div class="kpi-label">${escapeHtml(tr.kpiActLabel)}</div>
      <div class="kpi-val" style="color: ${TIER_HEX[actTier]}">${tipHtml("enzymeActiveSite", escapeHtml(actVal))}</div>
      <div class="kpi-sub">${escapeHtml(actSub)}</div>
    </div>`);
  }

  if (activeZeropRes) {
    const zpTier = tierZeropFoldProb(activeZeropRes.sva.fold.p);
    kpiCards.push(`
    <div class="kpi-card tier-${zpTier}">
      <div class="kpi-label">${escapeHtml(tr.kpiZeropLabel)}</div>
      <div class="kpi-val" style="color: ${TIER_HEX[zpTier]}">${tipHtml("zerop0p", `${(activeZeropRes.sva.fold.p * 100).toFixed(1)}${pctSuffix}`)}</div>
      <div class="kpi-sub">${escapeHtml(tr.kpiZeropSub(activeZeropRes.sva.sfam.p, activeZeropRes.lddt, activeZeropRes.swrev3d))}</div>
    </div>`);
  }

  if (activeConformalRes) {
    const cprTier = tierConformal(activeConformalRes.pCalibrated, activeConformalRes.passesFdr, activeConformalRes.passesFnr);
    kpiCards.push(`
    <div class="kpi-card tier-${cprTier}">
      <div class="kpi-label">${escapeHtml(tr.kpiCprLabel)}</div>
      <div class="kpi-val" style="color: ${TIER_HEX[cprTier]}">${tipHtml("conformalCpr", activeConformalRes.pCalibrated.toFixed(3))}</div>
      <div class="kpi-sub">${escapeHtml(tr.kpiCprSub(activeConformalRes.p0, activeConformalRes.p1, activeConformalRes.pValue))}</div>
    </div>`);
  }

  kpiGrid.innerHTML = kpiCards.join("");
  thresholdLegend.innerHTML = tr.thresholdLegendHtml;

  summaryTheadRow.innerHTML = tr.summaryCols.map((c) => `<th>${escapeHtml(c)}</th>`).join("");
  const rows = buildSummaryRows(seqRes, structRes, plmRes, currentLang, opts);
  summaryTbody.innerHTML = rows
    .map(
      (r) => `
      <tr>
        <td><b>${escapeHtml(r.layer)}</b></td>
        <td>${escapeHtml(r.metric)}</td>
        <td>${tipHtml(r.tipKey, `<span class="val-pill tier-${r.tier}"><code>${escapeHtml(r.value)}</code></span>`)}</td>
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
  activeSiteSetA: Set<number>,
  activeMotif: MotifRow | null,
): void {
  const tr = t();
  const parts = [
    `<span><span class="legend-dot" style="background:#2563eb"></span>${escapeHtml(tr.legendProtA)}: <b>${escapeHtml(protA.id)}</b></span>`,
    `<span><span class="legend-dot" style="background:#94a3b8"></span>${escapeHtml(tr.legendProtB)}: <b>${escapeHtml(protB.id)}</b></span>`,
  ];
  if (isEpitopeMode() && epitopeSetA.size > 0) {
    parts.push(`<span><span class="legend-dot" style="background:#dc2626"></span>${escapeHtml(tr.legendEpiA(epitopeSetA.size))}</span>`);
  }
  if (isEnzymeMode() && activeSiteSetA.size > 0) {
    parts.push(`<span><span class="legend-dot" style="background:#f59e0b"></span>${escapeHtml(tr.legendActiveSitesA(activeSiteSetA.size))}</span>`);
  }
  if (activeMotif) {
    parts.push(
      `<span><span class="legend-dot" style="background:#ea580c"></span>${escapeHtml(tr.legendMotifA(activeMotif.rank, activeMotif.spanA))}</span>`,
      `<span><span class="legend-dot" style="background:#be185d"></span>${escapeHtml(tr.legendMotifB(activeMotif.rank, activeMotif.spanB))}</span>`,
    );
  }
  viewerLegend.innerHTML = parts.join("");
}

function syncViewerControlVisibility(epitopeSetA: Set<number>, activeSiteSetA: Set<number>): void {
  wrapToggleEpitopes.hidden = !(isEpitopeMode() && epitopeSetA.size > 0);
  wrapToggleActiveSites.hidden = !(isEnzymeMode() && activeSiteSetA.size > 0);
}

function mapEpitopesToB(
  protA: ProteinData,
  protB: ProteinData,
  structRes: StructureLayerResult,
  epitopeSetA: Set<number>,
): Set<number> {
  const mapped = new Set<number>();
  if (epitopeSetA.size === 0) return mapped;
  for (const [i, j] of structRes.alignedPairs) {
    if (i < protA.resnums.length && j < protB.resnums.length && epitopeSetA.has(protA.resnums[i])) {
      mapped.add(protB.resnums[j]);
    }
  }
  return mapped;
}

function refreshRenderedModes(): void {
  syncModeFieldVisibility();
  if (!lastState) return;
  const effEpi = isEpitopeMode() ? lastState.epitopeSetA : new Set<number>();
  const effAct = isEnzymeMode() ? lastState.enzymeRes.activeSiteResnumsA : new Set<number>();
  const effEpiB = isEpitopeMode()
    ? mapEpitopesToB(lastState.protA, lastState.protB, lastState.structRes, lastState.epitopeSetA)
    : new Set<number>();
  const effActB = isEnzymeMode() ? lastState.enzymeRes.activeSiteResnumsB : new Set<number>();
  const effZerop = isZeropMode() ? lastState.zeropRes : null;

  renderProteinInfo(lastState.protA, lastState.protB);
  lastState.summaryRows = renderSummaryAndKpis(
    lastState.seqRes,
    lastState.structRes,
    lastState.plmRes,
    lastState.enzymeRes,
    lastState.zeropRes,
    lastState.conformalRes,
  );
  syncViewerControlVisibility(lastState.epitopeSetA, lastState.enzymeRes.activeSiteResnumsA);
  if (viewerCtrl) {
    viewerCtrl.applyHighlights({
      showEpitopes: isEpitopeMode() && toggleEpitopes.checked,
      showActiveSites: isEnzymeMode() && toggleActiveSites.checked,
      showMotif: toggleMotif.checked,
      activeMotif: lastState.activeMotif,
    });
  }
  updateViewerLegend(
    lastState.protA,
    lastState.protB,
    lastState.epitopeSetA,
    lastState.enzymeRes.activeSiteResnumsA,
    lastState.activeMotif,
  );
  profileCtrl?.setZerop(effZerop);
  profileCtrl?.setOverlaySets(effEpi, effAct);
  profileBCtrl?.setZerop(effZerop);
  profileBCtrl?.setOverlaySets(effEpiB, effActB);
}

function renderMotifsTable(plmRes: PlmLayerResult | null, statusMsg?: string): void {
  const tr = t();
  const pctSuffix = currentLang === "cs" ? " %" : "%";
  motifsTheadRow.innerHTML = tr.motifsCols.map((c) => `<th>${escapeHtml(c)}</th>`).join("");
  motifsTbody.innerHTML = "";

  if (!plmRes) {
    motifsStatus.textContent = statusMsg ?? tr.motifsNotComputed;
    exportMotifsBtn.disabled = true;
    return;
  }

  exportMotifsBtn.disabled = plmRes.motifs.length === 0;
  const kindNote =
    plmRes.embeddingKind === "last_hidden_state"
      ? tr.kindHidden(plmRes.embeddingDim)
      : tr.kindLogits(plmRes.embeddingDim);
  motifsStatus.textContent = tr.motifsMetaLine(plmRes.modelName, kindNote, plmRes.backend);

  plmRes.motifs.forEach((m, idx) => {
    const isActive = lastState?.activeMotif ? lastState.activeMotif.rank === m.rank : idx === 0;
    const trEl = document.createElement("tr");
    if (isActive) trEl.classList.add("active-row");
    const ebaTier = tierPlmEba(m.meanEbaZ);
    const cosTier = tierPlmCos(m.meanCos);
    const idTier = tierSeqIdentity(m.seqIdentityPct);
    const distTier = tierDist3d(m.meanDistA);
    trEl.innerHTML = `
      <td><b>${m.rank}</b></td>
      <td>${escapeHtml(m.spanA)}</td>
      <td><code>${escapeHtml(m.seqA)}</code></td>
      <td>${escapeHtml(m.spanB)}</td>
      <td><code>${escapeHtml(m.seqB)}</code></td>
      <td>${tipHtml("motifEbaZ", `<span class="val-pill tier-${ebaTier}">${m.meanEbaZ.toFixed(2)}</span>`)}</td>
      <td>${tipHtml("motifCos", `<span class="val-pill tier-${cosTier}">${m.meanCos.toFixed(3)}</span>`)}</td>
      <td>${tipHtml("motifSeqId", `<span class="val-pill tier-${idTier}">${m.seqIdentityPct.toFixed(1)}${pctSuffix}</span>`)}</td>
      <td>${tipHtml("motifDist3d", `<span class="val-pill tier-${distTier}">${m.meanDistA.toFixed(2)} Å</span>`)}</td>
      <td>${tipHtml("motifEpiOverlap", escapeHtml(m.epitopeOverlap))}</td>
    `;
    trEl.addEventListener("click", () => {
      motifsTbody.querySelectorAll("tr").forEach((row) => row.classList.remove("active-row"));
      trEl.classList.add("active-row");
      if (lastState && viewerCtrl) {
        lastState.activeMotif = m;
        viewerCtrl.applyHighlights({
          showEpitopes: isEpitopeMode() && toggleEpitopes.checked,
          showActiveSites: isEnzymeMode() && toggleActiveSites.checked,
          showMotif: toggleMotif.checked,
          activeMotif: m,
        });
        updateViewerLegend(
          lastState.protA,
          lastState.protB,
          lastState.epitopeSetA,
          lastState.enzymeRes.activeSiteResnumsA,
          m,
        );
      }
    });
    motifsTbody.appendChild(trEl);
  });
}

function applyLanguage(nextLang: Lang): void {
  const prevLang = currentLang;
  currentLang = nextLang;
  saveLang(nextLang);
  document.documentElement.lang = nextLang;
  const tr = t();
  document.title = tr.docTitle;
  hideBubble();

  langCsBtn.classList.toggle("active", nextLang === "cs");
  langCsBtn.setAttribute("aria-pressed", String(nextLang === "cs"));
  langEnBtn.classList.toggle("active", nextLang === "en");
  langEnBtn.setAttribute("aria-pressed", String(nextLang === "en"));

  el("hero-eyebrow").textContent = tr.eyebrow;
  el("hero-title").textContent = tr.heroTitle;
  el("hero-subtitle").textContent = tr.heroSubtitle;
  el("colab-btn").textContent = tr.openColab;

  el("presets-heading").textContent = tr.presetsHeading;
  el("presets-hint").textContent = tr.presetsHint;

  el("inputs-heading").textContent = tr.inputsHeading;
  el("inputs-hint").innerHTML = tr.inputsHintHtml;
  el("prot-a-heading").textContent = tr.protAHeading;
  el("prot-b-heading").textContent = tr.protBHeading;
  document.querySelectorAll<HTMLElement>('[data-i18n="labelIdent"]').forEach((n) => {
    n.textContent = tr.labelIdent;
  });
  document.querySelectorAll<HTMLElement>('[data-i18n="labelLocalFile"]').forEach((n) => {
    n.textContent = tr.labelLocalFile;
  });
  el("label-prot-a-name").textContent = tr.labelProtAName;
  el("label-prot-b-name").textContent = tr.labelProtBName;
  protANameInput.placeholder = tr.namePlaceholder;
  protBNameInput.placeholder = tr.namePlaceholder;
  protAFileName.textContent = uploadedA ? tr.loadedFile(uploadedA.name, uploadedA.sizeKb) : tr.noFile;
  protBFileName.textContent = uploadedB ? tr.loadedFile(uploadedB.name, uploadedB.sizeKb) : tr.noFile;

  el("label-mode-epitope").textContent = tr.modeEpitopeLabel;
  el("hint-mode-epitope").textContent = tr.modeEpitopeHint;
  el("label-mode-enzyme").textContent = tr.modeEnzymeLabel;
  el("hint-mode-enzyme").textContent = tr.modeEnzymeHint;
  el("label-mode-zerop").textContent = tr.modeZeropLabel;
  el("hint-mode-zerop").textContent = tr.modeZeropHint;
  el("label-epitopes-a").textContent = tr.labelEpitopesA;
  el("label-motif-window").textContent = tr.labelMotifWindow;
  el("label-plm-model").textContent = tr.labelPlmModel;
  el<HTMLOptionElement>("opt-t6").textContent = tr.modelOpts.t6;
  el<HTMLOptionElement>("opt-t12").textContent = tr.modelOpts.t12;
  el<HTMLOptionElement>("opt-t30").textContent = tr.modelOpts.t30;
  el<HTMLOptionElement>("opt-off").textContent = tr.modelOpts.off;
  el("label-trim-signal").textContent = tr.labelTrimSignal;
  runBtn.textContent = tr.runBtn;

  el("sec-info-heading").textContent = tr.secInfoHeading;
  el("sec-summary-heading").textContent = tr.secSummaryHeading;
  exportSummaryBtn.textContent = tr.exportSummaryBtn;
  el("sec-viewer-heading").textContent = tr.secViewerHeading;
  el("label-toggle-epitopes").textContent = tr.toggleEpitopes;
  el("label-toggle-active-sites").textContent = tr.toggleActiveSites;
  el("label-toggle-motif").textContent = tr.toggleMotif;
  reset3dBtn.textContent = tr.reset3dBtn;
  downloadPdbBtn.textContent = tr.downloadPdbBtn;

  el("sec-motifs-heading").textContent = tr.secMotifsHeading;
  el("sec-motifs-hint").textContent = tr.secMotifsHint;
  exportMotifsBtn.textContent = tr.exportMotifsBtn;

  el("sec-matrices-heading").textContent = tr.secMatricesHeading;
  el("sec-matrices-hint").textContent = tr.secMatricesHint;
  downloadMatricesBtn.textContent = tr.downloadMatricesBtn;

  el("sec-profile-heading").textContent = tr.secProfileHeading;
  el("sec-profile-hint").textContent = tr.secProfileHint;
  downloadProfileBtn.textContent = tr.downloadProfileBtn;

  el("sec-profile-b-heading").textContent = tr.secProfileBHeading;
  el("sec-profile-b-hint").textContent = tr.secProfileBHint;
  downloadProfileBBtn.textContent = tr.downloadProfileBBtn;
  thresholdLegend.innerHTML = tr.thresholdLegendHtml;

  el("limits-heading").textContent = tr.limitsHeading;
  el("limits-body").innerHTML = tr.limitsHtml;
  el("label-conformal-cal").textContent = tr.conformalCalLabel;
  if (uploadedConformalCal) {
    const fname = conformalCalFileInput.files?.[0]?.name ?? "calibration.csv";
    conformalCalName.textContent = tr.conformalCalLoaded(fname, uploadedConformalCal.scores.length);
  } else {
    conformalCalName.textContent = tr.conformalCalNone;
  }
  el("refs-heading").textContent = tr.refsHeading;
  el("refs-body").innerHTML = tr.refsHtml;
  el("footer-text").innerHTML = tr.footerHtml;

  if (lastStatusState.kind === "done_no_plm") setStatus(tr.statusDoneNoPlm, 100);
  else if (lastStatusState.kind === "done_plm_err") setStatus(tr.statusDonePlmErr, 100);
  else if (lastStatusState.kind === "done_all") setStatus(tr.statusDoneAll(lastStatusState.backend), 100);
  else if (lastStatusState.kind === "aborted") setStatus(tr.statusAborted, 0);

  // If the current A/B names still match a preset in the previous language, update them smoothly
  if (activePresetId) {
    const preset = LOCALIZED_PRESETS.find((p) => p.id === activePresetId);
    if (preset) {
      if (protANameInput.value === preset[prevLang].proteinAName) {
        protANameInput.value = preset[nextLang].proteinAName;
      }
      if (protBNameInput.value === preset[prevLang].proteinBName) {
        protBNameInput.value = preset[nextLang].proteinBName;
      }
    }
  }
  renderPresets();
  renderDocs();
  tabBtnCompare.textContent = tr.tabCompare;
  tabBtnDocs.textContent = tr.tabDocs;

  if (lastState) {
    renderProteinInfo(lastState.protA, lastState.protB);
    lastState.summaryRows = renderSummaryAndKpis(
      lastState.seqRes,
      lastState.structRes,
      lastState.plmRes,
      lastState.enzymeRes,
      lastState.zeropRes,
      lastState.conformalRes,
    );

    let motifMsg: string | undefined;
    if (!lastState.plmRes) {
      if (lastState.plmErrorMsg) motifMsg = tr.motifsErrMsg(lastState.plmErrorMsg);
      else if (lastState.modelNameUsed === "off") motifMsg = tr.motifsOffMsg;
      else motifMsg = tr.motifsRunningMsg(lastState.modelNameUsed);
    }
    renderMotifsTable(lastState.plmRes, motifMsg);
    updateViewerLegend(
      lastState.protA,
      lastState.protB,
      lastState.epitopeSetA,
      lastState.enzymeRes.activeSiteResnumsA,
      lastState.activeMotif,
    );
    matricesCtrl?.setLang(nextLang);
    profileCtrl?.setLang(nextLang);
    profileBCtrl?.setLang(nextLang);
  }
}

tabBtnCompare.addEventListener("click", () => setActiveTab("compare"));
tabBtnDocs.addEventListener("click", () => setActiveTab("docs"));
presetsToggleBtn.addEventListener("click", () => {
  showAllPresets = !showAllPresets;
  renderPresets();
});
window.addEventListener("hashchange", () => {
  if (window.location.hash === "#docs") setActiveTab("docs", false);
  else if (window.location.hash === "#compare") setActiveTab("compare", false);
});

langCsBtn.addEventListener("click", () => applyLanguage("cs"));
langEnBtn.addEventListener("click", () => applyLanguage("en"));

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
  hideBubble();
  lastStatusState = { kind: "none" };
  runBtn.disabled = true;

  try {
    const tr = t();
    const protAId = protAIdInput.value.trim();
    const protAName = protANameInput.value.trim();
    const protBId = protBIdInput.value.trim();
    const protBName = protBNameInput.value.trim();
    const trimSignal = trimSignalInput.checked;
    const epitopeSetA = parseResidueRanges(epitopesInput.value);
    const motifWindow = Math.max(4, Math.min(30, parseInt(motifWindowInput.value, 10) || 10));
    const modelName = plmModelSelect.value;

    setStatus(tr.statusFetching, 15);
    const [protA, protB] = await Promise.all([
      loadProtein(protAId, protAName, { trimSignal, uploadedFile: uploadedA }),
      loadProtein(protBId, protBName, { trimSignal, uploadedFile: uploadedB }),
    ]);
    if (runId !== activeRunId) return;

    if (!userEditedNameA && !protANameInput.value.trim()) {
      protANameInput.value = protA.fullName;
    }
    if (!userEditedNameB && !protBNameInput.value.trim()) {
      protBNameInput.value = protB.fullName;
    }

    setStatus(t().statusSeqStruct, 45);
    await new Promise((r) => setTimeout(r, 15));
    if (runId !== activeRunId) return;

    const seqRes = computeSequenceLayer(protA.seq, protB.seq);
    const structRes = computeStructureLayer(protA, protB, epitopeSetA);
    const enzymeRes = computeEnzymeLayer(protA, protB, structRes);
    const zeropRes = computeZeropLayer(protA, protB);
    const conformalRes = computeConformalLayer(seqRes, structRes, null, "tm_max", 0.1, uploadedConformalCal);
    const activeSiteSetA = enzymeRes.activeSiteResnumsA;
    const effEpi = isEpitopeMode() ? epitopeSetA : new Set<number>();
    const effAct = isEnzymeMode() ? activeSiteSetA : new Set<number>();
    const effEpiB = isEpitopeMode() ? mapEpitopesToB(protA, protB, structRes, epitopeSetA) : new Set<number>();
    const effActB = isEnzymeMode() ? enzymeRes.activeSiteResnumsB : new Set<number>();
    const effZerop = isZeropMode() ? zeropRes : null;

    resultsRoot.hidden = false;
    renderProteinInfo(protA, protB);
    const summaryRows = renderSummaryAndKpis(seqRes, structRes, null, enzymeRes, zeropRes, conformalRes);
    updateLimitationsBanner(protA, protB, null, isZeropMode() ? conformalRes : null, modelName);

    lastState = {
      protA,
      protB,
      seqRes,
      structRes,
      plmRes: null,
      enzymeRes,
      zeropRes,
      conformalRes,
      summaryRows,
      epitopeSetA,
      activeMotif: null,
      modelNameUsed: modelName,
    };

    renderMotifsTable(null, modelName === "off" ? t().motifsOffMsg : t().motifsRunningMsg(modelName));
    syncViewerControlVisibility(epitopeSetA, activeSiteSetA);

    if (viewerCtrl) viewerCtrl.destroy();
    viewerCtrl = createViewer3D(viewerContainer, protA, protB, structRes, epitopeSetA, activeSiteSetA);
    viewerCtrl.applyHighlights({
      showEpitopes: isEpitopeMode() && toggleEpitopes.checked,
      showActiveSites: isEnzymeMode() && toggleActiveSites.checked,
      showMotif: toggleMotif.checked,
      activeMotif: null,
    });
    updateViewerLegend(protA, protB, epitopeSetA, activeSiteSetA, null);

    matricesCtrl = renderSimilarityMatrices(
      matricesCanvas,
      matricesTooltip,
      protA,
      protB,
      seqRes,
      structRes,
      null,
      effEpi,
      currentLang,
    );
    profileCtrl = renderProfile1d(
      profileCanvas,
      profileTooltip,
      protA,
      protB,
      seqRes,
      structRes,
      null,
      effEpi,
      currentLang,
      effAct,
      { reference: "A", zeropRes: effZerop },
    );
    profileBCtrl = renderProfile1d(
      profileBCanvas,
      profileBTooltip,
      protA,
      protB,
      seqRes,
      structRes,
      null,
      effEpiB,
      currentLang,
      effActB,
      { reference: "B", zeropRes: effZerop },
    );

    if (modelName === "off") {
      lastStatusState = { kind: "done_no_plm" };
      setStatus(t().statusDoneNoPlm, 100);
      runBtn.disabled = false;
      return;
    }

    setStatus(t().statusInitWorker(modelName), 55);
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
          if (lastState) lastState.plmErrorMsg = msg.error;
          lastStatusState = { kind: "done_plm_err" };
          renderMotifsTable(null, t().motifsErrMsg(msg.error));
          showError(t().statusPlmErr(msg.error));
          setStatus(t().statusDonePlmErr, 100);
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

        const topMotif = plmRes.motifs[0] ?? null;
        if (lastState) {
          lastState.plmRes = plmRes;
          lastState.activeMotif = topMotif;
          lastState.summaryRows = renderSummaryAndKpis(
            seqRes,
            structRes,
            plmRes,
            lastState.enzymeRes,
            lastState.zeropRes,
            lastState.conformalRes,
          );
        }
        renderMotifsTable(plmRes);

        if (viewerCtrl) {
          viewerCtrl.applyHighlights({
            showEpitopes: isEpitopeMode() && toggleEpitopes.checked,
            showActiveSites: isEnzymeMode() && toggleActiveSites.checked,
            showMotif: toggleMotif.checked,
            activeMotif: topMotif,
          });
          updateViewerLegend(protA, protB, epitopeSetA, activeSiteSetA, topMotif);
        }
        matricesCtrl?.setPlm(plmRes);
        profileCtrl?.setPlm(plmRes);
        profileBCtrl?.setPlm(plmRes);

        lastStatusState = { kind: "done_all", backend: msg.backend };
        setStatus(t().statusDoneAll(msg.backend), 100);
        resolve();
      };

      worker.addEventListener("message", onMessage);
      const req: WorkerRequest = {
        id: runId,
        modelName,
        seqA: protA.seq,
        seqB: protB.seq,
        lang: currentLang,
      };
      worker.postMessage(req);
    });
  } catch (err) {
    if (runId === activeRunId) {
      lastStatusState = { kind: "aborted" };
      showError(err instanceof Error ? err.message : String(err));
      setStatus(t().statusAborted, 0);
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

modeEpitopeInput.addEventListener("change", refreshRenderedModes);
modeEnzymeInput.addEventListener("change", refreshRenderedModes);
modeZeropInput.addEventListener("change", refreshRenderedModes);

toggleEpitopes.addEventListener("change", () => {
  if (lastState && viewerCtrl) {
    viewerCtrl.applyHighlights({
      showEpitopes: isEpitopeMode() && toggleEpitopes.checked,
      showActiveSites: isEnzymeMode() && toggleActiveSites.checked,
      showMotif: toggleMotif.checked,
      activeMotif: lastState.activeMotif,
    });
  }
});

toggleActiveSites.addEventListener("change", () => {
  if (lastState && viewerCtrl) {
    viewerCtrl.applyHighlights({
      showEpitopes: isEpitopeMode() && toggleEpitopes.checked,
      showActiveSites: isEnzymeMode() && toggleActiveSites.checked,
      showMotif: toggleMotif.checked,
      activeMotif: lastState.activeMotif,
    });
  }
});

toggleMotif.addEventListener("change", () => {
  if (lastState && viewerCtrl) {
    viewerCtrl.applyHighlights({
      showEpitopes: isEpitopeMode() && toggleEpitopes.checked,
      showActiveSites: isEnzymeMode() && toggleActiveSites.checked,
      showMotif: toggleMotif.checked,
      activeMotif: lastState.activeMotif,
    });
  }
});

conformalCalFileInput.addEventListener("change", async () => {
  const file = conformalCalFileInput.files?.[0];
  if (!file) {
    uploadedConformalCal = null;
    conformalCalName.textContent = t().conformalCalNone;
    return;
  }
  try {
    const text = await file.text();
    uploadedConformalCal = parseCalibrationCsv(text, file.name);
    conformalCalName.textContent = t().conformalCalLoaded(file.name, uploadedConformalCal.scores.length);
    clearError();
  } catch (err) {
    uploadedConformalCal = null;
    conformalCalFileInput.value = "";
    conformalCalName.textContent = t().conformalCalNone;
    showError(err instanceof Error ? err.message : String(err));
  }
});

reset3dBtn.addEventListener("click", () => viewerCtrl?.resetCamera());

downloadPdbBtn.addEventListener("click", () => {
  if (!lastState) return;
  const pdb = formatSuperposedPdbPair(lastState.protA, lastState.protB, lastState.structRes);
  downloadText(pdb, `superposition_${lastState.protA.id}_vs_${lastState.protB.id}.pdb`);
});

exportSummaryBtn.addEventListener("click", () => {
  if (lastState) exportSummaryCsv(lastState.summaryRows, currentLang);
});

exportMotifsBtn.addEventListener("click", () => {
  if (lastState?.plmRes) exportMotifsCsv(lastState.plmRes.motifs, currentLang);
});

downloadMatricesBtn.addEventListener("click", () => downloadCanvasPng(matricesCanvas, t().matricesPngName));
downloadProfileBtn.addEventListener("click", () => downloadCanvasPng(profileCanvas, t().profilePngName));
downloadProfileBBtn.addEventListener("click", () => downloadCanvasPng(profileBCanvas, t().profileBPngName));

// Initialize default language (ensure preset default input names match initial detected lang)
if (currentLang === "cs") {
  protANameInput.value = LOCALIZED_PRESETS[0].cs.proteinAName;
  protBNameInput.value = LOCALIZED_PRESETS[0].cs.proteinBName;
}
syncModeFieldVisibility();
applyLanguage(currentLang);
setActiveTab(activeTab, false);
