import { AutoModel, AutoTokenizer, env } from "@huggingface/transformers";
import type { EmbeddingKind } from "../bio/types";

env.allowLocalModels = false;
env.useBrowserCache = true;

interface LoadedModelEntry {
  // eslint-disable-next-line @typescript-eslint/no-explicit-any
  tokenizer: any;
  // eslint-disable-next-line @typescript-eslint/no-explicit-any
  model: any;
  backend: string;
}

const MODEL_CACHE = new Map<string, LoadedModelEntry>();
const EMBEDDING_CACHE = new Map<
  string,
  { data: Float32Array; length: number; dim: number; embeddingKind: EmbeddingKind }
>();

export interface WorkerRequest {
  id: number;
  modelName: string;
  seqA: string;
  seqB: string;
  lang?: "cs" | "en";
}

export type WorkerResponse =
  | {
      id: number;
      type: "progress";
      message: string;
      percent?: number;
    }
  | {
      id: number;
      type: "result";
      embA: Float32Array;
      la: number;
      embB: Float32Array;
      lb: number;
      dim: number;
      embeddingKind: EmbeddingKind;
      backend: string;
    }
  | {
      id: number;
      type: "error";
      error: string;
    };

async function detectDevice(): Promise<"webgpu" | "wasm"> {
  try {
    const nav = self.navigator as Navigator & { gpu?: { requestAdapter: () => Promise<unknown | null> } };
    if (nav?.gpu) {
      const adapter = await nav.gpu.requestAdapter();
      if (adapter) return "webgpu";
    }
  } catch {
    // WebGPU unavailable; fall back to WASM
  }
  return "wasm";
}

async function getOrLoadModel(id: number, modelName: string, lang: "cs" | "en"): Promise<LoadedModelEntry> {
  const cached = MODEL_CACHE.get(modelName);
  if (cached) return cached;

  const device = await detectDevice();
  const dtype = device === "webgpu" ? "fp32" : "q8";
  const isEn = lang === "en";

  const postProgress = (message: string, percent?: number) => {
    const msg: WorkerResponse = { id, type: "progress", message, percent };
    self.postMessage(msg);
  };

  postProgress(
    isEn
      ? `Downloading tokenizer & model ${modelName} (${device.toUpperCase()})…`
      : `Stahuji tokenizer a model ${modelName} (${device.toUpperCase()})…`,
    5,
  );

  const tokenizer = await AutoTokenizer.from_pretrained(modelName);
  // Track download progress across model files
  const fileProgress = new Map<string, { loaded: number; total: number }>();

  const loadWithDevice = async (dev: "webgpu" | "wasm", dt: "fp32" | "q8") =>
    AutoModel.from_pretrained(modelName, {
      device: dev,
      dtype: dt,
      progress_callback: (info: { status?: string; file?: string; loaded?: number; total?: number; progress?: number }) => {
        if (info.file && typeof info.loaded === "number" && typeof info.total === "number" && info.total > 0) {
          fileProgress.set(info.file, { loaded: info.loaded, total: info.total });
          let sumLoaded = 0;
          let sumTotal = 0;
          for (const fp of fileProgress.values()) {
            sumLoaded += fp.loaded;
            sumTotal += fp.total;
          }
          const pct = Math.min(95, Math.round((sumLoaded / sumTotal) * 100));
          postProgress(
            isEn
              ? `Downloading ${modelName} (${dev.toUpperCase()})… ${pct}%`
              : `Stahuji ${modelName} (${dev.toUpperCase()})… ${pct} %`,
            pct,
          );
        } else if (info.status === "ready") {
          postProgress(
            isEn
              ? `Model ${modelName} ready (${dev.toUpperCase()}).`
              : `Model ${modelName} připraven (${dev.toUpperCase()}).`,
            95,
          );
        }
      },
    });

  let model;
  let actualBackend = device.toUpperCase();
  try {
    model = await loadWithDevice(device, dtype);
  } catch (err) {
    if (device === "webgpu") {
      postProgress(
        isEn
          ? "WebGPU init failed, falling back to WASM (q8)…"
          : "WebGPU inicializace selhala, přepínám na WASM (q8)…",
        10,
      );
      model = await loadWithDevice("wasm", "q8");
      actualBackend = "WASM (fallback)";
    } else {
      throw err;
    }
  }

  const entry: LoadedModelEntry = { tokenizer, model, backend: actualBackend };
  MODEL_CACHE.set(modelName, entry);
  return entry;
}

async function embedSequence(
  entry: LoadedModelEntry,
  modelName: string,
  seq: string,
): Promise<{ data: Float32Array; length: number; dim: number; embeddingKind: EmbeddingKind }> {
  const maxAa = 1022;
  const seqIn = seq.length > maxAa ? seq.slice(0, maxAa) : seq;
  const key = `${modelName}::${seqIn}`;
  const cached = EMBEDDING_CACHE.get(key);
  if (cached) return cached;

  const inputs = await entry.tokenizer(seqIn);
  const outputs = await entry.model(inputs);

  const hasHidden = Boolean(outputs.last_hidden_state);
  const tensor = outputs.last_hidden_state ?? outputs.logits;
  if (!tensor || !tensor.dims || tensor.dims.length !== 3) {
    throw new Error(`Neočekávaný výstup modelu ${modelName}: ${Object.keys(outputs).join(", ")}`);
  }

  const embeddingKind: EmbeddingKind = hasHidden ? "last_hidden_state" : "logits_profile";
  const seqTokens = tensor.dims[1];
  const dim = tensor.dims[2];
  const raw = tensor.data as Float32Array;

  // Position 0 is [CLS], positions 1..len are amino acids, last is [EOS]
  const outLen = Math.min(seqIn.length, Math.max(seqTokens - 2, 0));
  const normalized = new Float32Array(outLen * dim);

  for (let i = 0; i < outLen; i++) {
    const srcOff = (i + 1) * dim;
    const dstOff = i * dim;
    let sqNorm = 0;
    for (let d = 0; d < dim; d++) {
      const v = raw[srcOff + d];
      sqNorm += v * v;
    }
    const invNorm = 1.0 / Math.max(Math.sqrt(sqNorm), 1e-12);
    for (let d = 0; d < dim; d++) {
      normalized[dstOff + d] = raw[srcOff + d] * invNorm;
    }
  }

  const res = { data: normalized, length: outLen, dim, embeddingKind };
  EMBEDDING_CACHE.set(key, res);
  return res;
}

self.onmessage = async (event: MessageEvent<WorkerRequest>) => {
  const { id, modelName, seqA, seqB, lang = "en" } = event.data;
  const isEn = lang === "en";
  try {
    const entry = await getOrLoadModel(id, modelName, lang);

    const p1: WorkerResponse = {
      id,
      type: "progress",
      message: isEn
        ? `Computing ESM-2 representation for Protein A (${Math.min(seqA.length, 1022)} AA)…`
        : `Počítám ESM-2 reprezentaci pro Protein A (${Math.min(seqA.length, 1022)} AA)…`,
      percent: 96,
    };
    self.postMessage(p1);
    const resA = await embedSequence(entry, modelName, seqA);

    const p2: WorkerResponse = {
      id,
      type: "progress",
      message: isEn
        ? `Computing ESM-2 representation for Protein B (${Math.min(seqB.length, 1022)} AA)…`
        : `Počítám ESM-2 reprezentaci pro Protein B (${Math.min(seqB.length, 1022)} AA)…`,
      percent: 98,
    };
    self.postMessage(p2);
    const resB = await embedSequence(entry, modelName, seqB);

    const embACopy = new Float32Array(resA.data);
    const embBCopy = new Float32Array(resB.data);

    const doneMsg: WorkerResponse = {
      id,
      type: "result",
      embA: embACopy,
      la: resA.length,
      embB: embBCopy,
      lb: resB.length,
      dim: resA.dim,
      embeddingKind: resA.embeddingKind,
      backend: entry.backend,
    };
    self.postMessage(doneMsg, { transfer: [embACopy.buffer, embBCopy.buffer] });
  } catch (err) {
    const errMsg: WorkerResponse = {
      id,
      type: "error",
      error: err instanceof Error ? err.message : String(err),
    };
    self.postMessage(errMsg);
  }
};
