import type { FaoWho80Result, KmerHit, KmerResult, SequenceLayerResult } from "./types";

// Standard NCBI BLOSUM62 alphabet order:
// A R N D C Q E G H I L K M F P S T W Y V B Z X *
const BLOSUM62_ALPHABET = "ARNDCQEGHILKMFPSTWYVBZX*";
const BLOSUM62_ROWS: number[][] = [
  /* A */ [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0,-2,-1, 0,-4],
  /* R */ [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3,-1, 0,-1,-4],
  /* N */ [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3, 3, 0,-1,-4],
  /* D */ [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3, 4, 1,-1,-4],
  /* C */ [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-3,-3,-2,-4],
  /* Q */ [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2, 0, 3,-1,-4],
  /* E */ [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2, 1, 4,-1,-4],
  /* G */ [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3,-1,-2,-1,-4],
  /* H */ [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3, 0, 0,-1,-4],
  /* I */ [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3,-3,-3,-1,-4],
  /* L */ [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1,-4,-3,-1,-4],
  /* K */ [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2, 0, 1,-1,-4],
  /* M */ [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1,-3,-1,-1,-4],
  /* F */ [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1,-3,-3,-1,-4],
  /* P */ [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2,-2,-1,-2,-4],
  /* S */ [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2, 0, 0, 0,-4],
  /* T */ [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0,-1,-1, 0,-4],
  /* W */ [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3,-4,-3,-2,-4],
  /* Y */ [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1,-3,-2,-1,-4],
  /* V */ [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4,-3,-2,-1,-4],
  /* B */ [-2,-1, 3, 4,-3, 0, 1,-1, 0,-3,-4, 0,-3,-3,-2, 0,-1,-4,-3,-3, 4, 1,-1,-4],
  /* Z */ [-1, 0, 0, 1,-3, 3, 4,-2, 0,-3,-3, 1,-1,-3,-1, 0,-1,-3,-2,-2, 1, 4,-1,-4],
  /* X */ [ 0,-1,-1,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-2, 0, 0,-2,-1,-1,-1,-1,-1,-4],
  /* * */ [-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4, 1],
];

const AA_INDEX = new Map<string, number>();
for (let i = 0; i < BLOSUM62_ALPHABET.length; i++) {
  AA_INDEX.set(BLOSUM62_ALPHABET[i], i);
}
const X_INDEX = AA_INDEX.get("X")!;

export function sanitizeForBlosum(seq: string): string {
  let out = "";
  for (let i = 0; i < seq.length; i++) {
    let ch = seq[i].toUpperCase();
    if (ch === "U") ch = "C";
    else if (ch === "O") ch = "K";
    out += AA_INDEX.has(ch) ? ch : "X";
  }
  return out;
}

function seqToIndices(seq: string): Int32Array {
  const clean = sanitizeForBlosum(seq);
  const idx = new Int32Array(clean.length);
  for (let i = 0; i < clean.length; i++) {
    idx[i] = AA_INDEX.get(clean[i]) ?? X_INDEX;
  }
  return idx;
}

export function blosumScore(aa1: string, aa2: string): number {
  const c1 = sanitizeForBlosum(aa1);
  const c2 = sanitizeForBlosum(aa2);
  const i = AA_INDEX.get(c1) ?? X_INDEX;
  const j = AA_INDEX.get(c2) ?? X_INDEX;
  return BLOSUM62_ROWS[i][j];
}

export function buildBlosumMatrix(seqA: string, seqB: string): Float32Array {
  const idxA = seqToIndices(seqA);
  const idxB = seqToIndices(seqB);
  const la = idxA.length;
  const lb = idxB.length;
  const mat = new Float32Array(la * lb);
  for (let i = 0; i < la; i++) {
    const row = BLOSUM62_ROWS[idxA[i]];
    const offset = i * lb;
    for (let j = 0; j < lb; j++) {
      mat[offset + j] = row[idxB[j]];
    }
  }
  return mat;
}

interface AffineAlignOutput {
  score: number;
  alnLength: number;
  pairs: Array<[number, number]>;
}

/**
 * Gotoh affine-gap global/local alignment matching Biopython PairwiseAligner
 * with open_gap_score = -10.0, extend_gap_score = -0.5.
 */
function alignAffine(
  idxA: Int32Array,
  idxB: Int32Array,
  mode: "global" | "local",
  gapOpen = -10.0,
  gapExtend = -0.5,
): AffineAlignOutput {
  const la = idxA.length;
  const lb = idxB.length;
  if (la === 0 || lb === 0) {
    return { score: 0, alnLength: Math.max(la, lb), pairs: [] };
  }

  const w = lb + 1;
  const NEG_INF = -1e15;
  const M = new Float64Array((la + 1) * w);
  const X = new Float64Array((la + 1) * w); // gap in B (move i-1 -> i)
  const Y = new Float64Array((la + 1) * w); // gap in A (move j-1 -> j)

  // State codes for traceback: 0=stop, 1=from M, 2=from X, 3=from Y
  const traceM = new Uint8Array((la + 1) * w);
  const traceX = new Uint8Array((la + 1) * w);
  const traceY = new Uint8Array((la + 1) * w);

  if (mode === "global") {
    M[0] = 0;
    X[0] = NEG_INF;
    Y[0] = NEG_INF;
    for (let i = 1; i <= la; i++) {
      const k = i * w;
      M[k] = NEG_INF;
      X[k] = gapOpen + (i - 1) * gapExtend;
      Y[k] = NEG_INF;
      traceX[k] = i === 1 ? 1 : 2;
    }
    for (let j = 1; j <= lb; j++) {
      M[j] = NEG_INF;
      X[j] = NEG_INF;
      Y[j] = gapOpen + (j - 1) * gapExtend;
      traceY[j] = j === 1 ? 1 : 3;
    }
  } else {
    // local: all row 0 / col 0 start at 0
    X.fill(0, 0, w);
    Y.fill(0, 0, w);
    for (let i = 0; i <= la; i++) {
      X[i * w] = NEG_INF;
      Y[i * w] = NEG_INF;
    }
    for (let j = 0; j <= lb; j++) {
      X[j] = NEG_INF;
      Y[j] = NEG_INF;
    }
  }

  let bestLocalScore = 0;
  let bestLocalI = 0;
  let bestLocalJ = 0;

  for (let i = 1; i <= la; i++) {
    const rowScore = BLOSUM62_ROWS[idxA[i - 1]];
    const rowOff = i * w;
    const prevRowOff = (i - 1) * w;

    for (let j = 1; j <= lb; j++) {
      const idx = rowOff + j;
      const up = prevRowOff + j;
      const left = rowOff + j - 1;
      const diag = prevRowOff + j - 1;

      // X[i, j]: aligning A[i-1] with gap
      const xFromM = M[up] + gapOpen;
      const xFromX = X[up] + gapExtend;
      if (xFromM >= xFromX) {
        X[idx] = xFromM;
        traceX[idx] = 1;
      } else {
        X[idx] = xFromX;
        traceX[idx] = 2;
      }

      // Y[i, j]: aligning B[j-1] with gap
      const yFromM = M[left] + gapOpen;
      const yFromY = Y[left] + gapExtend;
      if (yFromM >= yFromY) {
        Y[idx] = yFromM;
        traceY[idx] = 1;
      } else {
        Y[idx] = yFromY;
        traceY[idx] = 3;
      }

      // M[i, j]: aligning A[i-1] with B[j-1]
      const sub = rowScore[idxB[j - 1]];
      const mFromM = M[diag] + sub;
      const mFromX = X[diag] + sub;
      const mFromY = Y[diag] + sub;

      let bestM = mFromM;
      let trM = 1;
      if (mFromX > bestM) {
        bestM = mFromX;
        trM = 2;
      }
      if (mFromY > bestM) {
        bestM = mFromY;
        trM = 3;
      }
      if (mode === "local" && bestM <= 0) {
        M[idx] = 0;
        traceM[idx] = 0;
        if (X[idx] < 0) X[idx] = 0;
        if (Y[idx] < 0) Y[idx] = 0;
      } else {
        M[idx] = bestM;
        traceM[idx] = trM;
      }

      if (mode === "local" && M[idx] > bestLocalScore) {
        bestLocalScore = M[idx];
        bestLocalI = i;
        bestLocalJ = j;
      }
    }
  }

  let i = la;
  let j = lb;
  let state = 1; // 1=M, 2=X, 3=Y
  let finalScore = 0;

  if (mode === "global") {
    const endIdx = la * w + lb;
    finalScore = M[endIdx];
    state = 1;
    if (X[endIdx] > finalScore) {
      finalScore = X[endIdx];
      state = 2;
    }
    if (Y[endIdx] > finalScore) {
      finalScore = Y[endIdx];
      state = 3;
    }
  } else {
    if (bestLocalScore <= 0) {
      return { score: 0, alnLength: 0, pairs: [] };
    }
    i = bestLocalI;
    j = bestLocalJ;
    state = 1;
    finalScore = bestLocalScore;
  }

  const pairs: Array<[number, number]> = [];
  let alnLength = 0;

  while (i > 0 || j > 0) {
    const idx = i * w + j;
    if (mode === "local" && M[idx] <= 0 && state === 1) {
      break;
    }
    if (state === 1) {
      const prev = traceM[idx];
      if (prev === 0) break;
      pairs.push([i - 1, j - 1]);
      alnLength++;
      i--;
      j--;
      state = prev;
      if (mode === "local" && M[i * w + j] <= 0 && state === 1) {
        break;
      }
    } else if (state === 2) {
      if (i === 0) break;
      const prev = traceX[idx];
      alnLength++;
      i--;
      state = prev;
    } else {
      if (j === 0) break;
      const prev = traceY[idx];
      alnLength++;
      j--;
      state = prev;
    }
    if (mode === "local" && i === 0 && j === 0) break;
  }

  pairs.reverse();
  return { score: finalScore, alnLength, pairs };
}

export function faoWho80aaCheck(seqA: string, seqB: string): FaoWho80Result {
  const idxA = seqToIndices(seqA);
  const idxB = seqToIndices(seqB);
  const winLen = 80;
  const starts: number[] = [];
  if (seqA.length <= winLen) {
    starts.push(0);
  } else {
    for (let s = 0; s <= seqA.length - winLen; s++) {
      starts.push(s);
    }
  }

  let bestPct = 0;
  let bestMatches = 0;
  let bestStartA = 1;

  for (const start of starts) {
    const subIdx = idxA.subarray(start, Math.min(start + winLen, idxA.length));
    const aln = alignAffine(subIdx, idxB, "local");
    let matches = 0;
    for (const [i, j] of aln.pairs) {
      if (seqA[start + i] === seqB[j]) matches++;
    }
    const denom = Math.max(winLen, aln.alnLength, 1);
    const pct = (100.0 * matches) / denom;
    if (pct > bestPct) {
      bestPct = pct;
      bestMatches = matches;
      bestStartA = start + 1;
    }
  }

  return {
    max80aaIdentityPct: bestPct,
    bestMatches,
    bestWindowStartA: bestStartA,
    faoWho80aaPositive: bestPct >= 35.0,
  };
}

export function longestExactKmer(seqA: string, seqB: string): KmerResult {
  const la = seqA.length;
  const lb = seqB.length;
  let prev = new Int32Array(lb + 1);
  let curr = new Int32Array(lb + 1);

  let maxLen = 0;
  let maxEndA = 0;
  let maxEndB = 0;

  for (let i = 1; i <= la; i++) {
    const chA = seqA[i - 1];
    curr.fill(0);
    for (let j = 1; j <= lb; j++) {
      if (chA === seqB[j - 1]) {
        const val = prev[j - 1] + 1;
        curr[j] = val;
        if (val > maxLen) {
          maxLen = val;
          maxEndA = i;
          maxEndB = j;
        }
      }
    }
    const tmp = prev;
    prev = curr;
    curr = tmp;
  }

  const findKmers = (k: number): KmerHit[] => {
    const hits: KmerHit[] = [];
    const seen = new Set<string>();
    for (let i = 0; i <= la - k; i++) {
      const kmer = seqA.slice(i, i + k);
      let pos = 0;
      while (true) {
        const idx = seqB.indexOf(kmer, pos);
        if (idx === -1) break;
        const key = `${i + 1}:${idx + 1}:${kmer}`;
        if (!seen.has(key)) {
          seen.add(key);
          hits.push({ posA: i + 1, posB: idx + 1, peptide: kmer });
        }
        pos = idx + 1;
      }
    }
    return hits;
  };

  const hits6 = findKmers(6);
  const hits8 = findKmers(8);

  return {
    longestExactLen: maxLen,
    longestExactSeq: maxLen > 0 ? seqA.slice(maxEndA - maxLen, maxEndA) : "",
    longestPosA: maxLen > 0 ? maxEndA - maxLen + 1 : null,
    longestPosB: maxLen > 0 ? maxEndB - maxLen + 1 : null,
    exact6aaCount: hits6.length,
    exact8aaCount: hits8.length,
    exact6aaExamples: hits6.slice(0, 5),
  };
}

export function computeSequenceLayer(seqA: string, seqB: string): SequenceLayerResult {
  const idxA = seqToIndices(seqA);
  const idxB = seqToIndices(seqB);

  const gAln = alignAffine(idxA, idxB, "global");
  let gIdent = 0;
  let gPos = 0;
  for (const [i, j] of gAln.pairs) {
    if (seqA[i] === seqB[j]) gIdent++;
    if (BLOSUM62_ROWS[idxA[i]][idxB[j]] > 0) gPos++;
  }
  const gAlnLen = Math.max(gAln.alnLength, gAln.pairs.length, 1);
  const minLen = Math.max(Math.min(seqA.length, seqB.length), 1);

  let lAln = alignAffine(idxA, idxB, "local");
  if (lAln.pairs.length === 0) lAln = gAln;
  let lIdent = 0;
  let lPos = 0;
  for (const [i, j] of lAln.pairs) {
    if (seqA[i] === seqB[j]) lIdent++;
    if (BLOSUM62_ROWS[idxA[i]][idxB[j]] > 0) lPos++;
  }
  const lAlnLen = Math.max(lAln.alnLength, lAln.pairs.length, 1);

  const seqMatrix = buildBlosumMatrix(seqA, seqB);
  const fao80 = faoWho80aaCheck(seqA, seqB);
  const kmers = longestExactKmer(seqA, seqB);

  return {
    globalScore: gAln.score,
    globalIdentityMinlenPct: (100.0 * gIdent) / minLen,
    globalIdentityAlnPct: (100.0 * gIdent) / gAlnLen,
    globalSimilarityPct: (100.0 * gPos) / gAlnLen,
    localScore: lAln.score,
    localIdentityPct: (100.0 * lIdent) / lAlnLen,
    localSimilarityPct: (100.0 * lPos) / lAlnLen,
    localSpanA: lAln.pairs.length
      ? [lAln.pairs[0][0] + 1, lAln.pairs[lAln.pairs.length - 1][0] + 1]
      : null,
    localSpanB: lAln.pairs.length
      ? [lAln.pairs[0][1] + 1, lAln.pairs[lAln.pairs.length - 1][1] + 1]
      : null,
    localPairs: lAln.pairs,
    seqMatrix,
    la: seqA.length,
    lb: seqB.length,
    fao80,
    kmers,
  };
}

export function parseResidueRanges(spec: string): Set<number> {
  const selected = new Set<number>();
  if (!spec || !spec.trim()) return selected;
  for (const part of spec.split(",")) {
    const token = part.trim();
    if (!token) continue;
    if (token.includes("-")) {
      const dashIdx = token.indexOf("-", token.startsWith("-") ? 1 : 0);
      if (dashIdx > 0) {
        let a = parseInt(token.slice(0, dashIdx).trim(), 10);
        let b = parseInt(token.slice(dashIdx + 1).trim(), 10);
        if (Number.isNaN(a) || Number.isNaN(b)) continue;
        if (b < a) [a, b] = [b, a];
        for (let r = a; r <= b; r++) selected.add(r);
        continue;
      }
    }
    const single = parseInt(token, 10);
    if (!Number.isNaN(single)) selected.add(single);
  }
  return selected;
}
