/**
 * Cross-implementation parity benchmark: compares TypeScript web algorithms
 * (structure.ts, zerop.ts, conformal.ts, and optionally Xenova/esm2_t6_8M_UR50D ONNX)
 * against Python reference outputs produced by benchmarks/run_validation.py on the exact
 * same CA PDB coordinates.
 *
 * Usage (from web/):
 *   npx tsx ../benchmarks/run_web_parity.ts --input ../benchmarks/out/python_results.json --out ../benchmarks/out
 *   npx tsx ../benchmarks/run_web_parity.ts --input ../benchmarks/out/python_results.json --out ../benchmarks/out --with-web-plm
 */

import fs from "node:fs";
import { createRequire } from "node:module";
import path from "node:path";
import { computeConformalLayer } from "../web/src/bio/conformal";
import { computePlmLayerFromEmbeddings } from "../web/src/bio/plm";
import { computeSequenceLayer } from "../web/src/bio/sequence";
import { computeStructureLayer } from "../web/src/bio/structure";
import type { EmbeddingKind, ProteinData } from "../web/src/bio/types";
import { computeZeropLayer } from "../web/src/bio/zerop";

const AA3_TO_1: Record<string, string> = {
  ALA: "A", CYS: "C", ASP: "D", GLU: "E", PHE: "F",
  GLY: "G", HIS: "H", ILE: "I", LYS: "K", LEU: "L",
  MET: "M", ASN: "N", PRO: "P", GLN: "Q", ARG: "R",
  SER: "S", THR: "T", VAL: "V", TRP: "W", TYR: "Y",
};

function parseSimpleCaPdb(filePath: string, id: string): ProteinData {
  const lines = fs.readFileSync(filePath, "utf-8").split(/\r?\n/);
  const seqChars: string[] = [];
  const xyz: number[] = [];
  const resnums: number[] = [];
  const plddts: number[] = [];
  for (const line of lines) {
    if (!line.startsWith("ATOM")) continue;
    const atomName = line.slice(12, 16).trim();
    if (atomName !== "CA") continue;
    const res3 = line.slice(17, 20).trim();
    const rn = parseInt(line.slice(22, 26).trim(), 10);
    const x = parseFloat(line.slice(30, 38).trim());
    const y = parseFloat(line.slice(38, 46).trim());
    const z = parseFloat(line.slice(46, 54).trim());
    const b = parseFloat(line.slice(60, 66).trim()) || 90;
    seqChars.push(AA3_TO_1[res3] ?? "X");
    xyz.push(x, y, z);
    resnums.push(rn);
    plddts.push(b);
  }
  const n = seqChars.length;
  const coords = Float64Array.from(xyz);
  return {
    id,
    label: id,
    fullName: id,
    organism: "benchmark",
    source: filePath,
    chainId: "A",
    trimmedSignalLen: 0,
    seq: seqChars.join(""),
    coords,
    resnums: Int32Array.from(resnums),
    plddt: Float64Array.from(plddts),
    backboneAtoms: Array.from({ length: n }, (_, i) => ({
      CA: [coords[i * 3], coords[i * 3 + 1], coords[i * 3 + 2]],
    })),
    ecNumbers: [],
    reactions: [],
    activeSites: [],
    bindingSites: [],
  };
}

function stats(diffs: number[]): { mae: number; maxAbs: number } {
  if (diffs.length === 0) return { mae: NaN, maxAbs: NaN };
  let sum = 0;
  let mx = 0;
  for (const d of diffs) {
    const a = Math.abs(d);
    sum += a;
    if (a > mx) mx = a;
  }
  return { mae: sum / diffs.length, maxAbs: mx };
}

function pearson(xs: number[], ys: number[]): number {
  const n = xs.length;
  if (n < 2) return NaN;
  const mx = xs.reduce((a, b) => a + b, 0) / n;
  const my = ys.reduce((a, b) => a + b, 0) / n;
  let num = 0;
  let vx = 0;
  let vy = 0;
  for (let i = 0; i < n; i++) {
    const dx = xs[i] - mx;
    const dy = ys[i] - my;
    num += dx * dy;
    vx += dx * dx;
    vy += dy * dy;
  }
  const den = Math.sqrt(vx * vy);
  return den > 1e-12 ? num / den : NaN;
}

function ranks(vals: number[]): number[] {
  const order = vals.map((v, i) => ({ v, i })).sort((a, b) => a.v - b.v);
  const out = new Array<number>(vals.length);
  let i = 0;
  while (i < order.length) {
    let j = i;
    while (j + 1 < order.length && order[j + 1].v === order[i].v) j++;
    const r = 0.5 * (i + j) + 1;
    for (let k = i; k <= j; k++) out[order[k].i] = r;
    i = j + 1;
  }
  return out;
}

function spearman(xs: number[], ys: number[]): number {
  if (xs.length < 2) return NaN;
  return pearson(ranks(xs), ranks(ys));
}

function parseArg(flag: string, fallback: string): string {
  const idx = process.argv.indexOf(flag);
  return idx >= 0 && process.argv[idx + 1] ? process.argv[idx + 1] : fallback;
}

interface PyRow {
  id: string;
  category: string;
  protein_a: string;
  protein_b: string;
  tm_max: number;
  rmsd_A: number;
  zerop_swrev3d: number;
  zerop_lddt: number;
  zerop_fold_p: number;
  cpr_p_calibrated: number;
  esm2_mean_eba?: number | null;
  esmc_mean_eba?: number | null;
  foldseek_tm?: number | null;
  pdb_a: string;
  pdb_b: string;
}

async function main(): Promise<void> {
  const inputPath = path.resolve(parseArg("--input", "benchmarks/out/python_results.json"));
  const outDir = path.resolve(parseArg("--out", path.dirname(inputPath)));
  const withWebPlm = process.argv.includes("--with-web-plm");
  fs.mkdirSync(outDir, { recursive: true });

  const pyPayload = JSON.parse(fs.readFileSync(inputPath, "utf-8")) as {
    version: string;
    python?: string;
    torch?: string | null;
    gpu_name?: string;
    foldseek_version?: string;
    auroc_homolog_vs_nonhomolog?: Record<string, number | null>;
    category_summary?: Record<string, Record<string, number>>;
    results: PyRow[];
  };

  let embedFn: ((seq: string, key: string) => Promise<{ data: Float32Array; len: number; dim: number; kind: EmbeddingKind }>) | null = null;
  const webModelName = "Xenova/esm2_t6_8M_UR50D";
  if (withWebPlm) {
    console.log(`Loading ${webModelName} (q8) via @huggingface/transformers...`);
    const req = createRequire(path.join(process.cwd(), "package.json"));
    const { AutoModel, AutoTokenizer } = req("@huggingface/transformers") as {
      // eslint-disable-next-line @typescript-eslint/no-explicit-any
      AutoModel: { from_pretrained: (m: string, opts?: Record<string, unknown>) => Promise<any> };
      // eslint-disable-next-line @typescript-eslint/no-explicit-any
      AutoTokenizer: { from_pretrained: (m: string) => Promise<any> };
    };
    const tok = await AutoTokenizer.from_pretrained(webModelName);
    const mdl = await AutoModel.from_pretrained(webModelName, { dtype: "q8" });
    const cache = new Map<string, { data: Float32Array; len: number; dim: number; kind: EmbeddingKind }>();
    embedFn = async (seq: string, key: string) => {
      const hit = cache.get(key);
      if (hit) return hit;
      const seqIn = seq.length > 1022 ? seq.slice(0, 1022) : seq;
      const inp = await tok(seqIn);
      const out = await mdl(inp);
      const hasHidden = Boolean(out.last_hidden_state);
      const tensor = out.last_hidden_state ?? out.logits;
      const dim = tensor.dims[2];
      const len = Math.min(seqIn.length, Math.max(tensor.dims[1] - 2, 0));
      const raw = tensor.data as Float32Array;
      const norm = new Float32Array(len * dim);
      for (let i = 0; i < len; i++) {
        const s = (i + 1) * dim;
        const dOff = i * dim;
        let sq = 0;
        for (let d = 0; d < dim; d++) sq += raw[s + d] * raw[s + d];
        const inv = 1 / Math.max(Math.sqrt(sq), 1e-12);
        for (let d = 0; d < dim; d++) norm[dOff + d] = raw[s + d] * inv;
      }
      const entry = { data: norm, len, dim, kind: (hasHidden ? "last_hidden_state" : "logits_profile") as EmbeddingKind };
      cache.set(key, entry);
      return entry;
    };
  }

  const tmDiffs: number[] = [];
  const pyTms: number[] = [];
  const tsTms: number[] = [];
  const zpScoreDiffs: number[] = [];
  const zpLddtDiffs: number[] = [];
  const zpFoldDiffs: number[] = [];
  const cprDiffs: number[] = [];
  const pyEbaVals: number[] = [];
  const webEbaVals: number[] = [];
  const catBuckets = new Map<string, { diffs: number[]; py: number[]; ts: number[] }>();
  const rows: Array<Record<string, string | number | null>> = [];

  for (const r of pyPayload.results) {
    // Support either repo-relative paths inside benchmarks/out or basename fallback next to inputPath
    const paCand = path.resolve(r.pdb_a);
    const pbCand = path.resolve(r.pdb_b);
    const paPath = fs.existsSync(paCand) ? paCand : path.join(path.dirname(inputPath), "ca_pdbs", path.basename(r.pdb_a));
    const pbPath = fs.existsSync(pbCand) ? pbCand : path.join(path.dirname(inputPath), "ca_pdbs", path.basename(r.pdb_b));
    const pa = parseSimpleCaPdb(paPath, r.protein_a);
    const pb = parseSimpleCaPdb(pbPath, r.protein_b);

    const seqRes = computeSequenceLayer(pa.seq, pb.seq);
    const stRes = computeStructureLayer(pa, pb);
    const zpRes = computeZeropLayer(pa, pb);
    const cprOnPyTm = computeConformalLayer(seqRes, { ...stRes, tmMax: r.tm_max }, null, "tm_max", 0.1, null);

    let webEba: number | null = null;
    if (embedFn) {
      const eA = await embedFn(pa.seq, r.protein_a);
      const eB = await embedFn(pb.seq, r.protein_b);
      const plmRes = computePlmLayerFromEmbeddings({
        protA: pa,
        protB: pb,
        structRes: stRes,
        embA: eA.data,
        la: eA.len,
        embB: eB.data,
        lb: eB.len,
        dim: eA.dim,
        modelName: webModelName,
        embeddingKind: eA.kind,
        backend: "Node WASM",
        motifWindow: 10,
        epitopeSetA: new Set<number>(),
      });
      webEba = plmRes.plmMeanEba;
      if (typeof r.esm2_mean_eba === "number" && Number.isFinite(r.esm2_mean_eba)) {
        pyEbaVals.push(r.esm2_mean_eba);
        webEbaVals.push(webEba);
      }
    }

    const dTm = stRes.tmMax - r.tm_max;
    const dZp = zpRes.swrev3d - r.zerop_swrev3d;
    const dLddt = zpRes.lddt - r.zerop_lddt;
    const dFold = zpRes.sva.fold.p - r.zerop_fold_p;
    const dCpr = cprOnPyTm.pCalibrated - r.cpr_p_calibrated;

    tmDiffs.push(dTm);
    pyTms.push(r.tm_max);
    tsTms.push(stRes.tmMax);
    zpScoreDiffs.push(dZp);
    zpLddtDiffs.push(dLddt);
    zpFoldDiffs.push(dFold);
    cprDiffs.push(dCpr);

    let bkt = catBuckets.get(r.category);
    if (!bkt) {
      bkt = { diffs: [], py: [], ts: [] };
      catBuckets.set(r.category, bkt);
    }
    bkt.diffs.push(dTm);
    bkt.py.push(r.tm_max);
    bkt.ts.push(stRes.tmMax);

    rows.push({
      id: r.id,
      category: r.category,
      py_tm: Number(r.tm_max.toFixed(4)),
      ts_tm: Number(stRes.tmMax.toFixed(4)),
      diff_tm: Number(dTm.toFixed(4)),
      foldseek_tm: typeof r.foldseek_tm === "number" ? Number(r.foldseek_tm.toFixed(4)) : null,
      py_zp_swrev3d: Number(r.zerop_swrev3d.toFixed(2)),
      ts_zp_swrev3d: Number(zpRes.swrev3d.toFixed(2)),
      py_zp_fold_p: Number(r.zerop_fold_p.toFixed(4)),
      ts_zp_fold_p: Number(zpRes.sva.fold.p.toFixed(4)),
      py_cpr_p: Number(r.cpr_p_calibrated.toFixed(6)),
      ts_cpr_p: Number(cprOnPyTm.pCalibrated.toFixed(6)),
      diff_cpr_p: Number(dCpr.toFixed(6)),
      py_esm2_eba: typeof r.esm2_mean_eba === "number" ? Number(r.esm2_mean_eba.toFixed(3)) : null,
      py_esmc_eba: typeof r.esmc_mean_eba === "number" ? Number(r.esmc_mean_eba.toFixed(3)) : null,
      web_esm2_eba: webEba !== null ? Number(webEba.toFixed(3)) : null,
    });
  }

  const tmByCategory: Record<string, { n: number; mae: number; maxAbs: number; spearman: number }> = {};
  for (const [cat, b] of catBuckets.entries()) {
    const s = stats(b.diffs);
    tmByCategory[cat] = {
      n: b.diffs.length,
      mae: Number(s.mae.toFixed(4)),
      maxAbs: Number(s.maxAbs.toFixed(4)),
      spearman: Number(spearman(b.py, b.ts).toFixed(4)),
    };
  }

  const webPlmParity =
    webEbaVals.length >= 2
      ? {
          n: webEbaVals.length,
          webModel: webModelName,
          pyModel: "facebook/esm2_t30_150M_UR50D",
          pearson: Number(pearson(pyEbaVals, webEbaVals).toFixed(4)),
          spearman: Number(spearman(pyEbaVals, webEbaVals).toFixed(4)),
        }
      : null;

  const summary = {
    version: pyPayload.version,
    nPairs: rows.length,
    environment: {
      python: pyPayload.python ?? null,
      torch: pyPayload.torch ?? null,
      gpuName: pyPayload.gpu_name ?? null,
      foldseekVersion: pyPayload.foldseek_version ?? null,
      node: process.version,
    },
    tmMax: { ...stats(tmDiffs), pearson: pearson(pyTms, tsTms), spearman: spearman(pyTms, tsTms) },
    tmByCategory,
    zeropSwrev3d: stats(zpScoreDiffs),
    zeropLddt: stats(zpLddtDiffs),
    zeropFoldProb: stats(zpFoldDiffs),
    conformalPCalibrated: stats(cprDiffs),
    webPlmParity,
    aurocHomologVsNonhomolog: pyPayload.auroc_homolog_vs_nonhomolog ?? null,
    rows,
  };

  fs.writeFileSync(path.join(outDir, "parity_summary.json"), JSON.stringify(summary, null, 2), "utf-8");

  const mdLines = [
    `# Python vs. TypeScript Parity & Validation Report (${pyPayload.version})`,
    "",
    `- **Pairs evaluated:** ${rows.length}`,
    `- **Compute env:** Python ${pyPayload.python ?? "?"} / PyTorch ${pyPayload.torch ?? "N/A"} / GPU: ${pyPayload.gpu_name ?? "CPU"} / Foldseek: ${pyPayload.foldseek_version ?? "N/A"} / Node.js ${process.version}`,
    "",
    "## Cross-Implementation Parity (Python ↔ TypeScript)",
    "",
    "| Metric | MAE | Max Abs Diff | Spearman ρ |",
    "| :--- | :---: | :---: | :---: |",
    `| TM-score (\`ts\` vs \`tmtools\`) | ${summary.tmMax.mae.toFixed(4)} | ${summary.tmMax.maxAbs.toFixed(4)} | ${Number.isFinite(summary.tmMax.spearman) ? summary.tmMax.spearman.toFixed(4) : "N/A"} |`,
    `| 0p \`swrev3d\` | ${summary.zeropSwrev3d.mae.toFixed(2)} | ${summary.zeropSwrev3d.maxAbs.toFixed(2)} | — |`,
    `| 0p Cα \`LDDT\` | ${summary.zeropLddt.mae.toFixed(4)} | ${summary.zeropLddt.maxAbs.toFixed(4)} | — |`,
    `| 0p \`P(Fold)\` (73-knot vs full CSV) | ${summary.zeropFoldProb.mae.toFixed(4)} | ${summary.zeropFoldProb.maxAbs.toFixed(4)} | — |`,
    `| CPR \`p_calibrated\` (identical TM) | ${summary.conformalPCalibrated.mae.toExponential(2)} | ${summary.conformalPCalibrated.maxAbs.toExponential(2)} | — |`,
  ];

  if (webPlmParity) {
    mdLines.push(
      `| Web \`ESM-2 8M logits\` vs Py \`ESM-2 150M\` EBA | — | — | ${webPlmParity.spearman.toFixed(4)} (Pearson r=${webPlmParity.pearson.toFixed(4)}, n=${webPlmParity.n}) |`,
    );
  }

  mdLines.push("", "## TM-score Parity by Category", "", "| Category | n | MAE | Max Abs Diff | Spearman ρ |", "| :--- | :---: | :---: | :---: | :---: |");
  for (const [cat, s] of Object.entries(tmByCategory)) {
    mdLines.push(`| \`${cat}\` | ${s.n} | ${s.mae.toFixed(4)} | ${s.maxAbs.toFixed(4)} | ${Number.isFinite(s.spearman) ? s.spearman.toFixed(4) : "N/A"} |`);
  }

  if (summary.aurocHomologVsNonhomolog && Object.keys(summary.aurocHomologVsNonhomolog).length > 0) {
    mdLines.push("", "## Biological Separation — AUROC (homologs vs. non_homologs)", "", "| Metric | AUROC |", "| :--- | :---: |");
    for (const [k, v] of Object.entries(summary.aurocHomologVsNonhomolog)) {
      mdLines.push(`| \`${k}\` | ${typeof v === "number" ? v.toFixed(4) : "N/A"} |`);
    }
  }

  mdLines.push(
    "",
    "## Per-Pair Results",
    "",
    "| Pair ID | Category | Py TM | TS TM | ΔTM | Foldseek TM | Py 0p P(Fold) | TS 0p P(Fold) | Py ESM2 EBA | Web ESM2 EBA | Py ESMC EBA |",
    "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ...rows.map(
      (r) =>
        `| \`${r.id}\` | ${r.category} | ${r.py_tm} | ${r.ts_tm} | ${r.diff_tm} | ${r.foldseek_tm ?? "—"} | ${r.py_zp_fold_p} | ${r.ts_zp_fold_p} | ${r.py_esm2_eba ?? "—"} | ${r.web_esm2_eba ?? "—"} | ${r.py_esmc_eba ?? "—"} |`,
    ),
    "",
  );
  const mdPath = path.join(outDir, "parity_report.md");
  fs.writeFileSync(mdPath, mdLines.join("\n"), "utf-8");
  console.log(mdLines.join("\n"));
}

main().catch((err) => {
  console.error(err);
  process.exit(1);
});
