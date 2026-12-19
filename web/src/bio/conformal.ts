/**
 * Conformal Protein Retrieval (CPR) statistical calibration (Boger et al. & Doudna, Nat. Commun. 2025).
 *
 * Pure-TypeScript exact PAVA isotonic regression, Venn-Abers calibrated probability intervals [p0, p1],
 * split conformal p-values, Conformal Risk Control (FNR), and Learn-Then-Test (FDR) thresholds.
 *
 * References:
 * - Boger, R. S. et al. & Doudna, J. A. (2025). Nature Communications, 16:85 (doi:10.1038/s41467-024-55676-y)
 * - Vovk, V. & Petej, I. (2014). Venn-Abers Predictors (UAI 2014, arXiv:1211.0025)
 */

import type {
  ConformalCalibrationData,
  ConformalLayerResult,
  ConformalMetric,
  PlmLayerResult,
  SequenceLayerResult,
  StructureLayerResult,
} from "./types";

export function isotonicRegressionPava(
  x: number[],
  y: number[],
): { uniqX: number[]; yFit: number[] } {
  const n = x.length;
  const order = Array.from({ length: n }, (_, i) => i).sort((a, b) => x[a] - x[b]);

  const uniqX: number[] = [];
  const grpSum: number[] = [];
  const grpW: number[] = [];
  for (const idx of order) {
    const xi = x[idx];
    const yi = y[idx];
    const last = uniqX.length - 1;
    if (last >= 0 && xi === uniqX[last]) {
      grpSum[last] += yi;
      grpW[last] += 1;
    } else {
      uniqX.push(xi);
      grpSum.push(yi);
      grpW.push(1);
    }
  }

  const blocks: Array<[number, number, number, number]> = [];
  for (let i = 0; i < uniqX.length; i++) {
    blocks.push([i, i, grpSum[i], grpW[i]]);
    while (
      blocks.length >= 2 &&
      blocks[blocks.length - 2][2] / blocks[blocks.length - 2][3] >
        blocks[blocks.length - 1][2] / blocks[blocks.length - 1][3]
    ) {
      const last = blocks.pop()!;
      const prev = blocks[blocks.length - 1];
      prev[1] = last[1];
      prev[2] += last[2];
      prev[3] += last[3];
    }
  }

  const yFit = new Array<number>(uniqX.length);
  for (const [st, en, sy, w] of blocks) {
    const val = sy / w;
    for (let k = st; k <= en; k++) yFit[k] = val;
  }
  return { uniqX, yFit };
}

function predictIsotonic(uniqX: number[], yFit: number[], q: number): number {
  if (q <= uniqX[0]) return yFit[0];
  const last = uniqX.length - 1;
  if (q >= uniqX[last]) return yFit[last];
  let lo = 0;
  let hi = last;
  while (lo + 1 < hi) {
    const mid = (lo + hi) >> 1;
    if (uniqX[mid] <= q) lo = mid;
    else hi = mid;
  }
  if (uniqX[lo] === q) return yFit[lo];
  if (uniqX[hi] === q) return yFit[hi];
  const f = (q - uniqX[lo]) / Math.max(uniqX[hi] - uniqX[lo], 1e-12);
  return yFit[lo] + f * (yFit[hi] - yFit[lo]);
}

export function vennAbersPredict(
  calScores: number[],
  calLabels: number[],
  testScore: number,
): { p0: number; p1: number; pCalibrated: number; intervalWidth: number } {
  const xAug = [...calScores, testScore];
  const fit0 = isotonicRegressionPava(xAug, [...calLabels, 0]);
  const fit1 = isotonicRegressionPava(xAug, [...calLabels, 1]);
  let p0 = Math.max(0, Math.min(1, predictIsotonic(fit0.uniqX, fit0.yFit, testScore)));
  let p1 = Math.max(0, Math.min(1, predictIsotonic(fit1.uniqX, fit1.yFit, testScore)));
  if (p0 > p1) [p0, p1] = [p1, p0];
  const denom = 1 - p0 + p1;
  const pCalibrated = denom > 1e-12 ? p1 / denom : 0.5;
  return { p0, p1, pCalibrated, intervalWidth: Math.max(0, p1 - p0) };
}

export function conformalPValue(negScores: number[], testScore: number): number {
  const nNeg = negScores.length;
  if (nNeg === 0) return 1.0;
  let ge = 0;
  for (let i = 0; i < nNeg; i++) {
    if (negScores[i] >= testScore) ge++;
  }
  return (1 + ge) / (nNeg + 1);
}

export function conformalFnrThreshold(calScores: number[], calLabels: number[], alpha = 0.1): number {
  const pos: number[] = [];
  for (let i = 0; i < calScores.length; i++) {
    if (calLabels[i] === 1) pos.push(calScores[i]);
  }
  const n = pos.length;
  if (n === 0) return calScores.length > 0 ? Math.min(...calScores) : 0;
  pos.sort((a, b) => a - b);
  const q = Math.max(alpha - (1 - alpha) / n, 0);
  const idx = Math.floor(q * (n - 1));
  return pos[idx];
}

// Lanczos log-gamma for exact binomial tail in Learn-Then-Test (FDR)
function lgamma(z: number): number {
  const g = 7;
  const c = [
    0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7,
  ];
  if (z < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * z)) - lgamma(1 - z);
  const zm = z - 1;
  let x = c[0];
  for (let i = 1; i < g + 2; i++) x += c[i] / (zm + i);
  const t = zm + g + 0.5;
  return 0.5 * Math.log(2 * Math.PI) + (zm + 0.5) * Math.log(t) - t + Math.log(x);
}

function binomCdf(k: number, n: number, p: number): number {
  if (k < 0) return 0;
  if (k >= n) return 1;
  const logP = Math.log(Math.max(p, 1e-15));
  const logQ = Math.log(Math.max(1 - p, 1e-15));
  const lnN = lgamma(n + 1);
  let total = 0;
  for (let i = 0; i <= k; i++) {
    const logPmf = lnN - lgamma(i + 1) - lgamma(n - i + 1) + i * logP + (n - i) * logQ;
    total += Math.exp(logPmf);
  }
  return Math.min(1, total);
}

export function conformalFdrThreshold(
  calScores: number[],
  calLabels: number[],
  alpha = 0.1,
  delta = 0.1,
): number {
  if (calScores.length === 0) return Infinity;
  const uniq = Array.from(new Set(calScores)).sort((a, b) => a - b);
  // Label-free minimum discovery count required so P(Binom(n, alpha) <= 0) = (1 - alpha)^n <= delta
  const minDisc = Math.max(1, Math.ceil(Math.log(delta) / Math.log(1 - alpha)));
  let best = Infinity;
  for (let idx = uniq.length - 1; idx >= 0; idx--) {
    const lam = uniq[idx];
    let nSel = 0;
    let nFp = 0;
    for (let i = 0; i < calScores.length; i++) {
      if (calScores[i] >= lam) {
        nSel++;
        if (calLabels[i] === 0) nFp++;
      }
    }
    if (nSel < minDisc) continue;
    if (binomCdf(nFp, nSel, alpha) <= delta) {
      best = lam;
    } else {
      // Strict fixed-sequence testing (LTT): stop immediately at first failing testable threshold
      break;
    }
  }
  return best;
}

export function getBuiltinCalibration(metric: ConformalMetric): ConformalCalibrationData {
  // Exact 400-point grid with 32-bit Knuth hash matching Python's get_builtin_calibration() bit-for-bit.
  // NOTE: Non-empirical illustrative parametric prior. Supply a custom calibration CSV for empirical guarantees.
  const n = 400;
  const scores: number[] = [];
  const labels: number[] = [];
  if (metric === "tm_max") {
    for (let i = 0; i < n; i++) {
      const s = 0.08 + (0.99 - 0.08) * (i / (n - 1));
      const pSame = 1 / (1 + Math.exp(-22.0 * (s - 0.5)));
      const u = Math.imul(i, 2654435761) >>> 0;
      scores.push(s);
      labels.push(u / 4294967296 < pSame ? 1 : 0);
    }
    return {
      scores,
      labels,
      source: "illustrative_parametric_prior (Xu & Zhang 2010 TM curve; n=400; non-empirical)",
    };
  }
  if (metric === "plm_mean_eba") {
    for (let i = 0; i < n; i++) {
      const s = -0.5 + (5.5 - -0.5) * (i / (n - 1));
      const pSame = 1 / (1 + Math.exp(-2.8 * (s - 1.85)));
      const u = Math.imul(i, 2654435761) >>> 0;
      scores.push(s);
      labels.push(u / 4294967296 < pSame ? 1 : 0);
    }
    return {
      scores,
      labels,
      source: "illustrative_parametric_prior (Pantolini et al. 2024 EBA curve; n=400; non-empirical)",
    };
  }
  for (let i = 0; i < n; i++) {
    const s = 5.0 + (98.0 - 5.0) * (i / (n - 1));
    const pSame = 1 / (1 + Math.exp(-0.24 * (s - 28.0)));
    const u = Math.imul(i, 2654435761) >>> 0;
    scores.push(s);
    labels.push(u / 4294967296 < pSame ? 1 : 0);
  }
  return {
    scores,
    labels,
    source: "illustrative_parametric_prior (Rost 1999 twilight curve; n=400; non-empirical)",
  };
}

export function parseCalibrationCsv(text: string, filename = "calibration.csv"): ConformalCalibrationData {
  const cleaned = text.replace(/^\uFEFF/, "");
  const lines = cleaned.split(/\r?\n/).filter((l) => l.trim().length > 0);
  if (lines.length < 2) {
    throw new Error(`Calibration CSV '${filename}' must contain a header and at least 5 data rows.`);
  }
  const header = lines[0].split(",").map((h) => h.trim().replace(/^"|"$/g, ""));
  const scoreIdx = header.indexOf("score");
  const labelIdx = header.indexOf("label");
  if (scoreIdx < 0 || labelIdx < 0) {
    throw new Error(
      `Calibration CSV '${filename}' must have header columns 'score' and 'label' (found: ${header.join(", ")}).`,
    );
  }
  const scores: number[] = [];
  const labels: number[] = [];
  for (let i = 1; i < lines.length; i++) {
    const cols = lines[i].split(",").map((c) => c.trim().replace(/^"|"$/g, ""));
    const rawS = cols[scoreIdx] ?? "";
    const rawL = (cols[labelIdx] ?? "").toLowerCase();
    if (!rawS || !rawL) continue;
    const s = Number(rawS);
    if (!Number.isFinite(s)) continue;
    let lbl: number;
    if (rawL === "1" || rawL === "true" || rawL === "yes" || rawL === "t" || rawL === "y") lbl = 1;
    else if (rawL === "0" || rawL === "false" || rawL === "no" || rawL === "f" || rawL === "n") lbl = 0;
    else lbl = Number(rawL) > 0.5 ? 1 : 0;
    scores.push(s);
    labels.push(lbl);
  }
  if (scores.length < 5) {
    throw new Error(`Calibration CSV '${filename}' contains too few valid rows (${scores.length}; need >= 5).`);
  }
  return {
    scores,
    labels,
    source: `empirical_csv (${filename}; n=${scores.length})`,
  };
}

export function computeConformalLayer(
  seqRes: SequenceLayerResult,
  structRes: StructureLayerResult,
  plmRes: PlmLayerResult | null = null,
  metric: ConformalMetric = "tm_max",
  alpha = 0.1,
  customCal: ConformalCalibrationData | null = null,
): ConformalLayerResult {
  let effMetric: ConformalMetric = metric;
  let score = structRes.tmMax;
  if (metric === "plm_mean_eba" && plmRes && Number.isFinite(plmRes.plmMeanEba)) {
    score = plmRes.plmMeanEba;
  } else if (metric === "seq_identity") {
    score = seqRes.globalIdentityMinlenPct;
  } else {
    effMetric = "tm_max";
    score = structRes.tmMax;
  }

  const isEmpirical = customCal !== null;
  const cal = customCal ?? getBuiltinCalibration(effMetric);
  const va = vennAbersPredict(cal.scores, cal.labels, score);
  const negScores = cal.scores.filter((_, i) => cal.labels[i] === 0);
  const pValue = conformalPValue(negScores, score);
  const lambdaFnr = conformalFnrThreshold(cal.scores, cal.labels, alpha);
  const lambdaFdr = conformalFdrThreshold(cal.scores, cal.labels, alpha, 0.1);

  return {
    metric: effMetric,
    score,
    calibrationSource: cal.source,
    isEmpirical,
    nCal: cal.scores.length,
    p0: va.p0,
    p1: va.p1,
    pCalibrated: va.pCalibrated,
    intervalWidth: va.intervalWidth,
    pValue,
    alpha,
    lambdaFnr,
    lambdaFdr,
    passesFnr: score >= lambdaFnr,
    passesFdr: Number.isFinite(lambdaFdr) && score >= lambdaFdr,
  };
}
