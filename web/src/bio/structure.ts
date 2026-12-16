import { computeSequenceLayer } from "./sequence";
import type { EpitopeStats, ProteinData, StructureLayerResult } from "./types";

interface RigidTransform {
  rot: number[][]; // 3x3: p_sup = rot * p + trans
  trans: [number, number, number];
}

function calcD0(len: number): number {
  if (len <= 21) return 0.5;
  return Math.max(0.5, 1.24 * Math.cbrt(len - 15) - 1.8);
}

/**
 * Horn's quaternion method for exact 3D rigid superposition maximizing trace(R * H).
 * Maps coordsA[pairs[k][0]] -> coordsB[pairs[k][1]].
 */
export function kabsch(
  coordsA: Float64Array,
  coordsB: Float64Array,
  pairs: Array<[number, number]>,
): RigidTransform {
  const n = pairs.length;
  if (n === 0) {
    return {
      rot: [
        [1, 0, 0],
        [0, 1, 0],
        [0, 0, 1],
      ],
      trans: [0, 0, 0],
    };
  }

  let cAx = 0, cAy = 0, cAz = 0;
  let cBx = 0, cBy = 0, cBz = 0;
  for (let k = 0; k < n; k++) {
    const ia = pairs[k][0] * 3;
    const ib = pairs[k][1] * 3;
    cAx += coordsA[ia];
    cAy += coordsA[ia + 1];
    cAz += coordsA[ia + 2];
    cBx += coordsB[ib];
    cBy += coordsB[ib + 1];
    cBz += coordsB[ib + 2];
  }
  cAx /= n; cAy /= n; cAz /= n;
  cBx /= n; cBy /= n; cBz /= n;

  // Cross-covariance S = sum p'_k * q'_k^T
  let sxx = 0, sxy = 0, sxz = 0;
  let syx = 0, syy = 0, syz = 0;
  let szx = 0, szy = 0, szz = 0;

  for (let k = 0; k < n; k++) {
    const ia = pairs[k][0] * 3;
    const ib = pairs[k][1] * 3;
    const px = coordsA[ia] - cAx;
    const py = coordsA[ia + 1] - cAy;
    const pz = coordsA[ia + 2] - cAz;
    const qx = coordsB[ib] - cBx;
    const qy = coordsB[ib + 1] - cBy;
    const qz = coordsB[ib + 2] - cBz;

    sxx += px * qx; sxy += px * qy; sxz += px * qz;
    syx += py * qx; syy += py * qy; syz += py * qz;
    szx += pz * qx; szy += pz * qy; szz += pz * qz;
  }

  // Davenport 4x4 symmetric matrix N
  const N = [
    [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
    [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
    [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
    [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
  ];

  // Jacobi eigenvalue decomposition of 4x4 symmetric matrix N
  const V = [
    [1, 0, 0, 0],
    [0, 1, 0, 0],
    [0, 0, 1, 0],
    [0, 0, 0, 1],
  ];

  for (let sweep = 0; sweep < 25; sweep++) {
    let maxOff = 0;
    let p = 0;
    let q = 1;
    for (let i = 0; i < 4; i++) {
      for (let j = i + 1; j < 4; j++) {
        const val = Math.abs(N[i][j]);
        if (val > maxOff) {
          maxOff = val;
          p = i;
          q = j;
        }
      }
    }
    if (maxOff < 1e-12) break;

    const app = N[p][p];
    const aqq = N[q][q];
    const apq = N[p][q];
    const tau = (aqq - app) / (2 * apq);
    const t = tau >= 0 ? 1 / (tau + Math.sqrt(1 + tau * tau)) : -1 / (-tau + Math.sqrt(1 + tau * tau));
    const c = 1 / Math.sqrt(1 + t * t);
    const s = t * c;

    N[p][p] = app - t * apq;
    N[q][q] = aqq + t * apq;
    N[p][q] = 0;
    N[q][p] = 0;

    for (let r = 0; r < 4; r++) {
      if (r !== p && r !== q) {
        const nrp = N[r][p];
        const nrq = N[r][q];
        N[r][p] = c * nrp - s * nrq;
        N[p][r] = N[r][p];
        N[r][q] = s * nrp + c * nrq;
        N[q][r] = N[r][q];
      }
      const vrp = V[r][p];
      const vrq = V[r][q];
      V[r][p] = c * vrp - s * vrq;
      V[r][q] = s * vrp + c * vrq;
    }
  }

  let bestCol = 0;
  let bestEig = N[0][0];
  for (let c = 1; c < 4; c++) {
    if (N[c][c] > bestEig) {
      bestEig = N[c][c];
      bestCol = c;
    }
  }

  const q0 = V[0][bestCol];
  const q1 = V[1][bestCol];
  const q2 = V[2][bestCol];
  const q3 = V[3][bestCol];

  const rot: number[][] = [
    [q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3, 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2)],
    [2 * (q1 * q2 + q0 * q3), q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3, 2 * (q2 * q3 - q0 * q1)],
    [2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3],
  ];

  const tx = cBx - (rot[0][0] * cAx + rot[0][1] * cAy + rot[0][2] * cAz);
  const ty = cBy - (rot[1][0] * cAx + rot[1][1] * cAy + rot[1][2] * cAz);
  const tz = cBz - (rot[2][0] * cAx + rot[2][1] * cAy + rot[2][2] * cAz);

  return { rot, trans: [tx, ty, tz] };
}

function applyTransform(coords: Float64Array, tf: RigidTransform): Float64Array {
  const out = new Float64Array(coords.length);
  const r0 = tf.rot[0];
  const r1 = tf.rot[1];
  const r2 = tf.rot[2];
  const [tx, ty, tz] = tf.trans;
  for (let i = 0; i < coords.length; i += 3) {
    const x = coords[i];
    const y = coords[i + 1];
    const z = coords[i + 2];
    out[i] = r0[0] * x + r0[1] * y + r0[2] * z + tx;
    out[i + 1] = r1[0] * x + r1[1] * y + r1[2] * z + ty;
    out[i + 2] = r2[0] * x + r2[1] * y + r2[2] * z + tz;
  }
  return out;
}

function evalPairsTmScore(
  coordsASup: Float64Array,
  coordsB: Float64Array,
  pairs: Array<[number, number]>,
  d0: number,
  normLen: number,
): number {
  if (pairs.length === 0 || normLen <= 0) return 0;
  const d0Sq = d0 * d0;
  let sum = 0;
  for (let k = 0; k < pairs.length; k++) {
    const ia = pairs[k][0] * 3;
    const ib = pairs[k][1] * 3;
    const dx = coordsASup[ia] - coordsB[ib];
    const dy = coordsASup[ia + 1] - coordsB[ib + 1];
    const dz = coordsASup[ia + 2] - coordsB[ib + 2];
    const dSq = dx * dx + dy * dy + dz * dz;
    sum += 1 / (1 + dSq / d0Sq);
  }
  return sum / normLen;
}

/**
 * Iterative TM-score refinement given a starting superposition (coordsASup) or alignment.
 * Maximizes TM-score by alternating DP over d0_search with Kabsch subset refinement.
 */
function refineTransformWithTmDp(
  coordsA: Float64Array,
  coordsB: Float64Array,
  la: number,
  lb: number,
  initTransform: RigidTransform,
  d0Search: number,
  d0NormA: number,
  d0NormB: number,
  gapOpen: number,
  maxIters = 10,
): { tmMax: number; tmA: number; tmB: number; tf: RigidTransform; pairs: Array<[number, number]> } {
  const w = lb + 1;
  const dp = new Float64Array((la + 1) * w);
  const tr = new Uint8Array((la + 1) * w);
  const d0Sq = d0Search * d0Search;

  let tf = initTransform;
  let bestScore = -1;
  let bestPairs: Array<[number, number]> = [];
  let bestTf = tf;

  let prevKey = "";

  for (let iter = 0; iter < maxIters; iter++) {
    const supA = applyTransform(coordsA, tf);

    // Global-style NW DP with TM-score substitution and constant gapOpen
    dp.fill(0, 0, w);
    for (let i = 1; i <= la; i++) {
      dp[i * w] = i * gapOpen;
      tr[i * w] = 2;
    }
    for (let j = 1; j <= lb; j++) {
      dp[j] = j * gapOpen;
      tr[j] = 3;
    }

    for (let i = 1; i <= la; i++) {
      const ia = (i - 1) * 3;
      const ax = supA[ia];
      const ay = supA[ia + 1];
      const az = supA[ia + 2];
      const rowOff = i * w;
      const prevOff = (i - 1) * w;

      for (let j = 1; j <= lb; j++) {
        const ib = (j - 1) * 3;
        const dx = ax - coordsB[ib];
        const dy = ay - coordsB[ib + 1];
        const dz = az - coordsB[ib + 2];
        const dSq = dx * dx + dy * dy + dz * dz;
        const sim = 1 / (1 + dSq / d0Sq);

        const sDiag = dp[prevOff + j - 1] + sim;
        const sUp = dp[prevOff + j] + gapOpen;
        const sLeft = dp[rowOff + j - 1] + gapOpen;

        if (sDiag >= sUp && sDiag >= sLeft) {
          dp[rowOff + j] = sDiag;
          tr[rowOff + j] = 1;
        } else if (sUp >= sLeft) {
          dp[rowOff + j] = sUp;
          tr[rowOff + j] = 2;
        } else {
          dp[rowOff + j] = sLeft;
          tr[rowOff + j] = 3;
        }
      }
    }

    const pairs: Array<[number, number]> = [];
    let i = la;
    let j = lb;
    while (i > 0 || j > 0) {
      const move = tr[i * w + j];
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

    if (pairs.length < 3) break;

    const tmA = evalPairsTmScore(supA, coordsB, pairs, d0NormA, la);
    const tmB = evalPairsTmScore(supA, coordsB, pairs, d0NormB, lb);
    const tmMax = Math.max(tmA, tmB);

    if (tmMax > bestScore) {
      bestScore = tmMax;
      bestPairs = pairs;
      bestTf = tf;
    }

    // TM-align style multi-cutoff Kabsch subset selection: prefer pairs within d_cut
    const dCut = d0Search + 4.5 - Math.min(iter, 4) * 0.75;
    const dCutSq = dCut * dCut;
    let fitPairs = pairs.filter(([pi, pj]) => {
      const ia = pi * 3;
      const ib = pj * 3;
      const dx = supA[ia] - coordsB[ib];
      const dy = supA[ia + 1] - coordsB[ib + 1];
      const dz = supA[ia + 2] - coordsB[ib + 2];
      return dx * dx + dy * dy + dz * dz <= dCutSq;
    });
    if (fitPairs.length < 4) fitPairs = pairs;

    const key = fitPairs.map(([a, b]) => `${a}:${b}`).join(",");
    if (key === prevKey) break;
    prevKey = key;

    tf = kabsch(coordsA, coordsB, fitPairs);
    const supNext = applyTransform(coordsA, tf);
    const nextTmA = evalPairsTmScore(supNext, coordsB, pairs, d0NormA, la);
    const nextTmB = evalPairsTmScore(supNext, coordsB, pairs, d0NormB, lb);
    const nextTmMax = Math.max(nextTmA, nextTmB);
    if (nextTmMax > bestScore) {
      bestScore = nextTmMax;
      bestPairs = pairs;
      bestTf = tf;
    }
  }

  // Final evaluation & exact Kabsch polish on bestPairs
  const supBest = applyTransform(coordsA, bestTf);
  const tmA = evalPairsTmScore(supBest, coordsB, bestPairs, d0NormA, la);
  const tmB = evalPairsTmScore(supBest, coordsB, bestPairs, d0NormB, lb);
  return {
    tmMax: Math.max(tmA, tmB),
    tmA,
    tmB,
    tf: bestTf,
    pairs: bestPairs,
  };
}

/**
 * Secondary-structure assignment from CA distances (Zhang & Skolnick TM-align rule).
 */
function assignSecondaryStructure(coords: Float64Array, len: number): Uint8Array {
  const ss = new Uint8Array(len); // 0=C, 1=H, 2=E
  const dist = (i: number, j: number) => {
    const ia = i * 3;
    const ib = j * 3;
    const dx = coords[ia] - coords[ib];
    const dy = coords[ia + 1] - coords[ib + 1];
    const dz = coords[ia + 2] - coords[ib + 2];
    return Math.sqrt(dx * dx + dy * dy + dz * dz);
  };

  for (let i = 2; i < len - 2; i++) {
    const d13 = dist(i - 2, i);
    const d14 = dist(i - 2, i + 1);
    const d15 = dist(i - 2, i + 2);
    const d24 = dist(i - 1, i + 1);
    const d25 = dist(i - 1, i + 2);
    const d35 = dist(i, i + 2);

    const isHelix =
      Math.abs(d13 - 5.45) < 2.1 &&
      Math.abs(d24 - 5.45) < 2.1 &&
      Math.abs(d35 - 5.45) < 2.1 &&
      Math.abs(d14 - 5.18) < 2.1 &&
      Math.abs(d25 - 5.18) < 2.1 &&
      Math.abs(d15 - 6.37) < 2.1;

    if (isHelix) {
      ss[i] = 1;
      continue;
    }

    const isStrand =
      Math.abs(d13 - 6.1) < 1.42 &&
      Math.abs(d24 - 6.1) < 1.42 &&
      Math.abs(d35 - 6.1) < 1.42 &&
      Math.abs(d14 - 10.4) < 1.42 &&
      Math.abs(d25 - 10.4) < 1.42 &&
      Math.abs(d15 - 13.0) < 1.42;

    if (isStrand) ss[i] = 2;
  }
  return ss;
}

function alignSecondaryStructure(ssA: Uint8Array, ssB: Uint8Array): Array<[number, number]> {
  const la = ssA.length;
  const lb = ssB.length;
  const w = lb + 1;
  const dp = new Float64Array((la + 1) * w);
  const tr = new Uint8Array((la + 1) * w);
  const gap = -1.0;

  for (let i = 1; i <= la; i++) {
    dp[i * w] = i * gap;
    tr[i * w] = 2;
  }
  for (let j = 1; j <= lb; j++) {
    dp[j] = j * gap;
    tr[j] = 3;
  }

  for (let i = 1; i <= la; i++) {
    for (let j = 1; j <= lb; j++) {
      const sub = ssA[i - 1] === ssB[j - 1] ? 1.0 : 0.0;
      const sDiag = dp[(i - 1) * w + j - 1] + sub;
      const sUp = dp[(i - 1) * w + j] + gap;
      const sLeft = dp[i * w + j - 1] + gap;
      if (sDiag >= sUp && sDiag >= sLeft) {
        dp[i * w + j] = sDiag;
        tr[i * w + j] = 1;
      } else if (sUp >= sLeft) {
        dp[i * w + j] = sUp;
        tr[i * w + j] = 2;
      } else {
        dp[i * w + j] = sLeft;
        tr[i * w + j] = 3;
      }
    }
  }

  const pairs: Array<[number, number]> = [];
  let i = la;
  let j = lb;
  while (i > 0 || j > 0) {
    const move = tr[i * w + j];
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
  return pairs;
}

function pairDist(coords: Float64Array, i: number, j: number): number {
  const ia = i * 3;
  const ib = j * 3;
  const dx = coords[ia] - coords[ib];
  const dy = coords[ia + 1] - coords[ib + 1];
  const dz = coords[ia + 2] - coords[ib + 2];
  return Math.sqrt(dx * dx + dy * dy + dz * dz);
}

/**
 * Pure TypeScript TM-align implementation using Horn's quaternion Kabsch,
 * multi-seed initialization (gapless threading, sequence alignment, SS DP, and local fragment seeds),
 * and iterative TM-score DP refinement.
 */
export function computeStructureLayer(
  protA: ProteinData,
  protB: ProteinData,
  epitopeSetA?: Set<number>,
): StructureLayerResult {
  const la = protA.seq.length;
  const lb = protB.seq.length;
  const coordsA = protA.coords;
  const coordsB = protB.coords;

  const d0NormA = calcD0(la);
  const d0NormB = calcD0(lb);
  const lMin = Math.min(la, lb);
  const d0Search = Math.min(calcD0(lMin), 8.0);
  const d0SearchSq = d0Search * d0Search;

  const seedTransforms: RigidTransform[] = [];

  // Seed 1: Sequence alignment (local & global)
  const seqRes = computeSequenceLayer(protA.seq, protB.seq);
  if (seqRes.localPairs.length >= 4) {
    seedTransforms.push(kabsch(coordsA, coordsB, seqRes.localPairs));
  }

  // Seed 2: Secondary-structure DP alignment
  const ssA = assignSecondaryStructure(coordsA, la);
  const ssB = assignSecondaryStructure(coordsB, lb);
  const ssPairs = alignSecondaryStructure(ssA, ssB);
  if (ssPairs.length >= 4) {
    seedTransforms.push(kabsch(coordsA, coordsB, ssPairs));
  }

  // Seed 3: Gapless threading across offsets + best contiguous fragments
  const gaplessScored: Array<{ score: number; tf: RigidTransform }> = [];
  const stepShift = lMin > 250 ? 3 : 2;
  for (let shift = -(la - 16); shift <= lb - 16; shift += stepShift) {
    const startA = Math.max(0, -shift);
    const startB = Math.max(0, shift);
    const overlap = Math.min(la - startA, lb - startB);
    if (overlap < Math.min(20, lMin)) continue;

    // Test full overlap and centered half-overlap
    const fullPairs: Array<[number, number]> = [];
    for (let k = 0; k < overlap; k++) fullPairs.push([startA + k, startB + k]);
    const tfFull = kabsch(coordsA, coordsB, fullPairs);
    const supFull = applyTransform(coordsA, tfFull);
    const scFull = evalPairsTmScore(supFull, coordsB, fullPairs, d0Search, lMin);
    gaplessScored.push({ score: scFull, tf: tfFull });

    if (overlap >= 36) {
      const half = Math.floor(overlap / 2);
      const off = Math.floor((overlap - half) / 2);
      const halfPairs = fullPairs.slice(off, off + half);
      const tfHalf = kabsch(coordsA, coordsB, halfPairs);
      const supHalf = applyTransform(coordsA, tfHalf);
      const scHalf = evalPairsTmScore(supHalf, coordsB, fullPairs, d0Search, lMin);
      gaplessScored.push({ score: scHalf, tf: tfHalf });
    }
  }
  gaplessScored.sort((a, b) => b.score - a.score);
  for (let k = 0; k < Math.min(4, gaplessScored.length); k++) {
    seedTransforms.push(gaplessScored[k].tf);
  }

  // Seed 4: Local fragment Kabsch seeds (12-AA windows filtered by geometry compatibility)
  const fragLen = Math.min(12, lMin);
  if (fragLen >= 6) {
    const nAnchorsA = Math.min(22, Math.max(6, Math.floor((la - fragLen) / 6) + 1));
    const nAnchorsB = Math.min(22, Math.max(6, Math.floor((lb - fragLen) / 6) + 1));
    const startsA: number[] = [];
    const startsB: number[] = [];
    for (let k = 0; k < nAnchorsA; k++) {
      startsA.push(Math.floor((k * (la - fragLen)) / Math.max(nAnchorsA - 1, 1)));
    }
    for (let k = 0; k < nAnchorsB; k++) {
      startsB.push(Math.floor((k * (lb - fragLen)) / Math.max(nAnchorsB - 1, 1)));
    }

    const fragScored: Array<{ score: number; tf: RigidTransform }> = [];
    // Sample every 2nd residue of protein for ultra-fast approximate TM score check
    const sampleStep = lMin > 220 ? 3 : 2;

    for (const sa of startsA) {
      const spanDistA = pairDist(coordsA, sa, sa + fragLen - 1);
      const midDistA = pairDist(coordsA, sa, sa + Math.floor(fragLen / 2));
      for (const sb of startsB) {
        const spanDistB = pairDist(coordsB, sb, sb + fragLen - 1);
        if (Math.abs(spanDistA - spanDistB) > 3.2) continue;
        const midDistB = pairDist(coordsB, sb, sb + Math.floor(fragLen / 2));
        if (Math.abs(midDistA - midDistB) > 2.2) continue;

        const fPairs: Array<[number, number]> = [];
        for (let t = 0; t < fragLen; t++) fPairs.push([sa + t, sb + t]);
        const tf = kabsch(coordsA, coordsB, fPairs);

        // Quick fragment RMSD check
        const supFrag = applyTransform(coordsA, tf);
        let rmsdSq = 0;
        for (const [ia, ib] of fPairs) {
          const dx = supFrag[ia * 3] - coordsB[ib * 3];
          const dy = supFrag[ia * 3 + 1] - coordsB[ib * 3 + 1];
          const dz = supFrag[ia * 3 + 2] - coordsB[ib * 3 + 2];
          rmsdSq += dx * dx + dy * dy + dz * dz;
        }
        if (rmsdSq / fragLen > 9.0) continue; // > 3.0 A fragment RMSD

        // Score global shape overlap rapidly via nearest-neighbor proxy on sampled residues
        let approxScore = 0;
        for (let ia = 0; ia < la; ia += sampleStep) {
          const ax = supFrag[ia * 3];
          const ay = supFrag[ia * 3 + 1];
          const az = supFrag[ia * 3 + 2];
          let minDSq = 1e12;
          for (let ib = 0; ib < lb; ib += sampleStep) {
            const dx = ax - coordsB[ib * 3];
            const dy = ay - coordsB[ib * 3 + 1];
            const dz = az - coordsB[ib * 3 + 2];
            const dSq = dx * dx + dy * dy + dz * dz;
            if (dSq < minDSq) minDSq = dSq;
          }
          approxScore += 1 / (1 + minDSq / d0SearchSq);
        }
        fragScored.push({ score: approxScore, tf });
      }
    }

    fragScored.sort((a, b) => b.score - a.score);
    for (let k = 0; k < Math.min(6, fragScored.length); k++) {
      seedTransforms.push(fragScored[k].tf);
    }
  }

  // Refine top seeds with TM-score DP using both gap penalties (TM-align uses -0.6 and 0.0)
  let bestResult: {
    tmMax: number;
    tmA: number;
    tmB: number;
    tf: RigidTransform;
    pairs: Array<[number, number]>;
  } | null = null;

  for (const seedTf of seedTransforms) {
    const r1 = refineTransformWithTmDp(
      coordsA, coordsB, la, lb, seedTf, d0Search, d0NormA, d0NormB, -0.6, 8,
    );
    if (!bestResult || r1.tmMax > bestResult.tmMax) bestResult = r1;

    const r2 = refineTransformWithTmDp(
      coordsA, coordsB, la, lb, r1.tf, d0Search, d0NormA, d0NormB, 0.0, 6,
    );
    if (!bestResult || r2.tmMax > bestResult.tmMax) bestResult = r2;
  }

  if (!bestResult) {
    bestResult = {
      tmMax: 0,
      tmA: 0,
      tmB: 0,
      tf: {
        rot: [
          [1, 0, 0],
          [0, 1, 0],
          [0, 0, 1],
        ],
        trans: [0, 0, 0],
      },
      pairs: [],
    };
  }

  // Compute TM-align reported RMSD & aligned subset using standard TM-align d_cut = min(5.0, d0) / best aligned pairs
  // Note: full aligned pairs from DP gives alignedLen; compute RMSD over alignedPairs
  const alignedPairs = bestResult.pairs;
  const coordsASup = applyTransform(coordsA, bestResult.tf);

  let rmsdSum = 0;
  let identMatches = 0;
  for (const [i, j] of alignedPairs) {
    const ia = i * 3;
    const ib = j * 3;
    const dx = coordsASup[ia] - coordsB[ib];
    const dy = coordsASup[ia + 1] - coordsB[ib + 1];
    const dz = coordsASup[ia + 2] - coordsB[ib + 2];
    rmsdSum += dx * dx + dy * dy + dz * dz;
    if (protA.seq[i] === protB.seq[j]) identMatches++;
  }
  const rmsdA = alignedPairs.length > 0 ? Math.sqrt(rmsdSum / alignedPairs.length) : 0;
  const structSeqIdentityPct = alignedPairs.length > 0 ? (100.0 * identMatches) / alignedPairs.length : 0;

  // Pairwise C-alpha distance & similarity matrices (L_A x L_B)
  const distMatrix = new Float32Array(la * lb);
  const structSimMatrix = new Float32Array(la * lb);
  const nearestDist1d = new Float32Array(la);
  const nearestDist1dB = new Float32Array(lb).fill(Number.POSITIVE_INFINITY);

  for (let i = 0; i < la; i++) {
    const ia = i * 3;
    const ax = coordsASup[ia];
    const ay = coordsASup[ia + 1];
    const az = coordsASup[ia + 2];
    const rowOff = i * lb;
    let minD = Number.POSITIVE_INFINITY;

    for (let j = 0; j < lb; j++) {
      const ib = j * 3;
      const dx = ax - coordsB[ib];
      const dy = ay - coordsB[ib + 1];
      const dz = az - coordsB[ib + 2];
      const d = Math.sqrt(dx * dx + dy * dy + dz * dz);
      distMatrix[rowOff + j] = d;
      structSimMatrix[rowOff + j] = 1.0 / (1.0 + (d / 5.0) * (d / 5.0));
      if (d < minD) minD = d;
      if (d < nearestDist1dB[j]) nearestDist1dB[j] = d;
    }
    nearestDist1d[i] = minD;
  }

  const alignedDist1d = new Float32Array(la).fill(Number.NaN);
  const alignedPairB = new Int32Array(la).fill(-1);
  const alignedDist1dB = new Float32Array(lb).fill(Number.NaN);
  const alignedPairA = new Int32Array(lb).fill(-1);
  for (const [i, j] of alignedPairs) {
    const d = distMatrix[i * lb + j];
    alignedDist1d[i] = d;
    alignedPairB[i] = j;
    alignedDist1dB[j] = d;
    alignedPairA[j] = i;
  }

  let epitopeStats: EpitopeStats | null = null;
  if (epitopeSetA && epitopeSetA.size > 0) {
    const epiAligned = alignedPairs.filter(([i]) => epitopeSetA.has(protA.resnums[i]));
    const epiIndicesA: number[] = [];
    for (let i = 0; i < la; i++) {
      if (epitopeSetA.has(protA.resnums[i])) epiIndicesA.push(i);
    }

    let epiRmsdA = Number.NaN;
    let frac3a = 0;
    let frac5a = 0;
    if (epiAligned.length > 0) {
      let sqSum = 0;
      let cnt3 = 0;
      let cnt5 = 0;
      for (const [i, j] of epiAligned) {
        const d = distMatrix[i * lb + j];
        sqSum += d * d;
        if (d <= 3.0) cnt3++;
        if (d <= 5.0) cnt5++;
      }
      epiRmsdA = Math.sqrt(sqSum / epiAligned.length);
      frac3a = (100.0 * cnt3) / epiAligned.length;
      frac5a = (100.0 * cnt5) / epiAligned.length;
    }

    let nearestSum = 0;
    for (const i of epiIndicesA) nearestSum += nearestDist1d[i];
    const meanNearest = epiIndicesA.length > 0 ? nearestSum / epiIndicesA.length : Number.NaN;

    epitopeStats = {
      epitopeTotalRes: epiIndicesA.length,
      epitopeAlignedRes: epiAligned.length,
      epitopeRmsdA: epiRmsdA,
      epitopeWithin3APct: frac3a,
      epitopeWithin5APct: frac5a,
      epitopeMeanNearestA: meanNearest,
    };
  }

  return {
    tmNormA: bestResult.tmA,
    tmNormB: bestResult.tmB,
    tmMax: bestResult.tmMax,
    rmsdA,
    alignedLen: alignedPairs.length,
    structSeqIdentityPct,
    alignedPairs,
    coordsASup,
    rotMatrix: bestResult.tf.rot,
    translation: bestResult.tf.trans,
    distMatrix,
    structSimMatrix,
    alignedDist1d,
    alignedPairB,
    nearestDist1d,
    alignedDist1dB,
    alignedPairA,
    nearestDist1dB,
    la,
    lb,
    epitopeStats,
  };
}
