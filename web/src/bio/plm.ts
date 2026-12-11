import type {
  EmbeddingKind,
  MotifRow,
  PlmAlignmentResult,
  PlmLayerResult,
  ProteinData,
  StructureLayerResult,
} from "./types";

export function computeEbaMatrix(cosMatrix: Float32Array, la: number, lb: number): Float32Array {
  const rowMean = new Float64Array(la);
  const rowStd = new Float64Array(la);
  const colMean = new Float64Array(lb);
  const colStd = new Float64Array(lb);

  for (let i = 0; i < la; i++) {
    let sum = 0;
    const off = i * lb;
    for (let j = 0; j < lb; j++) sum += cosMatrix[off + j];
    const mean = sum / Math.max(lb, 1);
    rowMean[i] = mean;

    let varSum = 0;
    for (let j = 0; j < lb; j++) {
      const d = cosMatrix[off + j] - mean;
      varSum += d * d;
    }
    rowStd[i] = Math.max(Math.sqrt(varSum / Math.max(lb, 1)), 1e-8);
  }

  for (let j = 0; j < lb; j++) {
    let sum = 0;
    for (let i = 0; i < la; i++) sum += cosMatrix[i * lb + j];
    const mean = sum / Math.max(la, 1);
    colMean[j] = mean;

    let varSum = 0;
    for (let i = 0; i < la; i++) {
      const d = cosMatrix[i * lb + j] - mean;
      varSum += d * d;
    }
    colStd[j] = Math.max(Math.sqrt(varSum / Math.max(la, 1)), 1e-8);
  }

  const eba = new Float32Array(la * lb);
  for (let i = 0; i < la; i++) {
    const off = i * lb;
    const rm = rowMean[i];
    const rs = rowStd[i];
    for (let j = 0; j < lb; j++) {
      const val = cosMatrix[off + j];
      const zRow = (val - rm) / rs;
      const zCol = (val - colMean[j]) / colStd[j];
      eba[off + j] = 0.5 * (zRow + zCol);
    }
  }
  return eba;
}

export function localPlmAlignment(
  scoreMatrix: Float32Array,
  la: number,
  lb: number,
  gapPenalty = 1.0,
  scoreShift = 0.5,
): PlmAlignmentResult {
  const w = lb + 1;
  const H = new Float64Array((la + 1) * w);
  const trace = new Uint8Array((la + 1) * w);

  let bestScore = 0;
  let bestI = 0;
  let bestJ = 0;

  for (let i = 1; i <= la; i++) {
    const rowOff = i * w;
    const prevOff = (i - 1) * w;
    const matOff = (i - 1) * lb;

    for (let j = 1; j <= lb; j++) {
      const sDiag = H[prevOff + j - 1] + (scoreMatrix[matOff + j - 1] - scoreShift);
      const sUp = H[prevOff + j] - gapPenalty;
      const sLeft = H[rowOff + j - 1] - gapPenalty;

      let val = 0;
      let tr = 0;
      if (sDiag > val) {
        val = sDiag;
        tr = 1;
      }
      if (sUp > val) {
        val = sUp;
        tr = 2;
      }
      if (sLeft > val) {
        val = sLeft;
        tr = 3;
      }

      H[rowOff + j] = val;
      trace[rowOff + j] = tr;

      if (val > bestScore) {
        bestScore = val;
        bestI = i;
        bestJ = j;
      }
    }
  }

  const pairs: Array<[number, number]> = [];
  let i = bestI;
  let j = bestJ;
  while (i > 0 && j > 0) {
    const move = trace[i * w + j];
    if (move === 0) break;
    if (move === 1) {
      pairs.push([i - 1, j - 1]);
      i--;
      j--;
    } else if (move === 2) {
      i--;
    } else {
      j--;
    }
  }
  pairs.reverse();

  return {
    rawScore: bestScore,
    normScore: bestScore / Math.max(Math.min(la, lb), 1),
    pairs,
  };
}

export function findTopMotifs(
  ebaMatrix: Float32Array,
  cosMatrix: Float32Array,
  distMatrix: Float32Array,
  fullLb: number,
  la: number,
  lb: number,
  protA: ProteinData,
  protB: ProteinData,
  window = 10,
  topN = 5,
  epitopeSetA?: Set<number>,
): MotifRow[] {
  if (la < window || lb < window) return [];

  const candidates: Array<{ meanEba: number; i: number; j: number }> = [];
  for (let offset = -(la - window); offset <= lb - window; offset++) {
    const startI = Math.max(0, -offset);
    const startJ = Math.max(0, offset);
    const diagLen = Math.min(la - startI, lb - startJ);
    if (diagLen < window) continue;

    let winSum = 0;
    for (let k = 0; k < window; k++) {
      winSum += ebaMatrix[(startI + k) * lb + (startJ + k)];
    }
    candidates.push({ meanEba: winSum / window, i: startI, j: startJ });

    for (let k = 1; k <= diagLen - window; k++) {
      winSum -= ebaMatrix[(startI + k - 1) * lb + (startJ + k - 1)];
      winSum += ebaMatrix[(startI + k + window - 1) * lb + (startJ + k + window - 1)];
      candidates.push({ meanEba: winSum / window, i: startI + k, j: startJ + k });
    }
  }

  candidates.sort((a, b) => b.meanEba - a.meanEba);

  const selected: Array<{ meanEba: number; i: number; j: number }> = [];
  const minSep = Math.max(3, Math.floor(window / 2));
  for (const cand of candidates) {
    const tooClose = selected.some(
      (s) => Math.abs(cand.i - s.i) < minSep && Math.abs(cand.j - s.j) < minSep,
    );
    if (tooClose) continue;
    selected.push(cand);
    if (selected.length >= topN) break;
  }

  return selected.map((sel, idx) => {
    const subA = protA.seq.slice(sel.i, sel.i + window);
    const subB = protB.seq.slice(sel.j, sel.j + window);
    let cosSum = 0;
    let distSum = 0;
    let identCount = 0;
    const resA: number[] = [];
    const resB: number[] = [];
    let epiOverlap = 0;

    for (let k = 0; k < window; k++) {
      const ii = sel.i + k;
      const jj = sel.j + k;
      cosSum += cosMatrix[ii * lb + jj];
      distSum += distMatrix[ii * fullLb + jj];
      if (subA[k] === subB[k]) identCount++;
      const ra = protA.resnums[ii];
      const rb = protB.resnums[jj];
      resA.push(ra);
      resB.push(rb);
      if (epitopeSetA?.has(ra)) epiOverlap++;
    }

    return {
      rank: idx + 1,
      spanA: `${resA[0]}–${resA[resA.length - 1]}`,
      seqA: subA,
      spanB: `${resB[0]}–${resB[resB.length - 1]}`,
      seqB: subB,
      meanEbaZ: Math.round(sel.meanEba * 100) / 100,
      meanCos: Math.round((cosSum / window) * 1000) / 1000,
      seqIdentityPct: Math.round(((100.0 * identCount) / window) * 10) / 10,
      meanDistA: Math.round((distSum / window) * 100) / 100,
      epitopeOverlap: epitopeSetA && epitopeSetA.size > 0 ? `${epiOverlap}/${window}` : "—",
      resnumsA: resA,
      resnumsB: resB,
    };
  });
}

function pearsonCorrelation(x: number[], y: number[]): number {
  const n = x.length;
  if (n < 5) return Number.NaN;
  let sx = 0;
  let sy = 0;
  for (let i = 0; i < n; i++) {
    sx += x[i];
    sy += y[i];
  }
  const mx = sx / n;
  const my = sy / n;
  let num = 0;
  let vx = 0;
  let vy = 0;
  for (let i = 0; i < n; i++) {
    const dx = x[i] - mx;
    const dy = y[i] - my;
    num += dx * dy;
    vx += dx * dx;
    vy += dy * dy;
  }
  if (vx <= 1e-12 || vy <= 1e-12) return Number.NaN;
  return num / Math.sqrt(vx * vy);
}

export function computePlmLayerFromEmbeddings(params: {
  protA: ProteinData;
  protB: ProteinData;
  structRes: StructureLayerResult;
  embA: Float32Array;
  la: number;
  embB: Float32Array;
  lb: number;
  dim: number;
  modelName: string;
  embeddingKind: EmbeddingKind;
  backend: string;
  motifWindow?: number;
  epitopeSetA?: Set<number>;
}): PlmLayerResult {
  const {
    protA,
    protB,
    structRes,
    embA,
    la,
    embB,
    lb,
    dim,
    modelName,
    embeddingKind,
    backend,
    motifWindow = 10,
    epitopeSetA,
  } = params;

  const poolA = new Float64Array(dim);
  const poolB = new Float64Array(dim);
  for (let i = 0; i < la; i++) {
    const off = i * dim;
    for (let d = 0; d < dim; d++) poolA[d] += embA[off + d];
  }
  for (let j = 0; j < lb; j++) {
    const off = j * dim;
    for (let d = 0; d < dim; d++) poolB[d] += embB[off + d];
  }

  let normA = 0;
  let normB = 0;
  for (let d = 0; d < dim; d++) {
    poolA[d] /= Math.max(la, 1);
    poolB[d] /= Math.max(lb, 1);
    normA += poolA[d] * poolA[d];
    normB += poolB[d] * poolB[d];
  }
  normA = Math.max(Math.sqrt(normA), 1e-12);
  normB = Math.max(Math.sqrt(normB), 1e-12);
  let globalCosine = 0;
  for (let d = 0; d < dim; d++) {
    globalCosine += (poolA[d] / normA) * (poolB[d] / normB);
  }

  const cosMatrix = new Float32Array(la * lb);
  for (let i = 0; i < la; i++) {
    const offA = i * dim;
    const rowOff = i * lb;
    for (let j = 0; j < lb; j++) {
      const offB = j * dim;
      let dot = 0;
      for (let d = 0; d < dim; d++) {
        dot += embA[offA + d] * embB[offB + d];
      }
      cosMatrix[rowOff + j] = dot;
    }
  }

  const ebaMatrix = computeEbaMatrix(cosMatrix, la, lb);
  const plmAln = localPlmAlignment(ebaMatrix, la, lb);

  let plmIdentPct = 0;
  let plmMeanCos = 0;
  let plmMeanEba = 0;
  if (plmAln.pairs.length > 0) {
    let matches = 0;
    let sumCos = 0;
    let sumEba = 0;
    for (const [i, j] of plmAln.pairs) {
      if (protA.seq[i] === protB.seq[j]) matches++;
      sumCos += cosMatrix[i * lb + j];
      sumEba += ebaMatrix[i * lb + j];
    }
    plmIdentPct = (100.0 * matches) / plmAln.pairs.length;
    plmMeanCos = sumCos / plmAln.pairs.length;
    plmMeanEba = sumEba / plmAln.pairs.length;
  }

  const sSimVals: number[] = [];
  const cVals: number[] = [];
  const eVals: number[] = [];
  for (const [i, j] of structRes.alignedPairs) {
    if (i < la && j < lb) {
      sSimVals.push(structRes.structSimMatrix[i * structRes.lb + j]);
      cVals.push(cosMatrix[i * lb + j]);
      eVals.push(ebaMatrix[i * lb + j]);
    }
  }

  const corrCosStruct = pearsonCorrelation(sSimVals, cVals);
  const corrEbaStruct = pearsonCorrelation(sSimVals, eVals);

  const motifs = findTopMotifs(
    ebaMatrix,
    cosMatrix,
    structRes.distMatrix,
    structRes.lb,
    la,
    lb,
    protA,
    protB,
    motifWindow,
    5,
    epitopeSetA,
  );

  return {
    modelName,
    embeddingDim: dim,
    embeddingKind,
    backend,
    la,
    lb,
    globalCosine,
    cosMatrix,
    ebaMatrix,
    plmAln,
    plmAlnLen: plmAln.pairs.length,
    plmSpanA: plmAln.pairs.length
      ? [plmAln.pairs[0][0] + 1, plmAln.pairs[plmAln.pairs.length - 1][0] + 1]
      : null,
    plmSpanB: plmAln.pairs.length
      ? [plmAln.pairs[0][1] + 1, plmAln.pairs[plmAln.pairs.length - 1][1] + 1]
      : null,
    plmIdentPct,
    plmMeanCos,
    plmMeanEba,
    corrCosStruct,
    corrEbaStruct,
    motifs,
  };
}
