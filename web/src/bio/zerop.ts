/**
 * Zero-parameter C-alpha protein structure comparison (0p / zerop, Boger & Doudna, 2026).
 *
 * Pure-TypeScript browser port of the training-free 0p biophysical structural alignment method:
 * - 55D per-residue ca_reflect descriptors from C-alpha coordinates only (K=4 nearest
 *   non-adjacent neighbors via midpoint reflection + closed-form 3D Gaussian-polymer null).
 * - Gotoh affine-gap Smith-Waterman with 0p constants (55*cos - 20 + 1.4*BLOSUM62,
 *   gap open 21.0, extend 2.1, window-40 AA composition bias, reverse-query decoy fwd - rev).
 * - 3D rescoring swrev3d = max(0, fwd - rev) * sqrt(LDDT * TM_path).
 * - SCOPe40 Simplified Venn-Abers (SVA) calibrated probabilities at Family, Superfamily,
 *   and Fold levels + Stage-2 CRC threshold (alpha=0.10).
 *
 * Reference:
 * - Boger, R. S. & Doudna, J. A. (2026). bioRxiv, doi:10.64898/2026.12.03.771265.
 * - Adapted under the MIT License from https://github.com/ronboger/zerop (Copyright (c) 2026 Ron Boger).
 */

import { buildBlosumMatrix } from "./sequence";
import { kabsch } from "./structure";
import type { ProteinData, ZeropLayerResult, ZeropSvaLevel } from "./types";

export const ZEROP_DIM = 55;
export const ZEROP_COS_SCALE = 55.0;
export const ZEROP_COS_SHIFT = -20.0;
export const ZEROP_GAP_OPEN = 21.0;
export const ZEROP_GAP_EXTEND = 2.1;
export const ZEROP_AA_WEIGHT_PRIMARY = 1.4;
// Certified SCOPe40 Stage-2 CRC threshold (scope_aa14, sfam_excl, alpha=0.10, MIT ronboger/zerop)
export const ZEROP_CRC_SFAM_ALPHA10 = 66.3925;

// 45 upper-triangular pairs (r < c) of the 10 linear invariants
const OFF_LP: number[] = [];
const OFF_CP: number[] = [];
for (let r = 0; r < 10; r++) {
  for (let c = r + 1; c < 10; c++) {
    OFF_LP.push(r);
    OFF_CP.push(c);
  }
}

// MMseqs2 (MIT) BLOSUM62 1/2-bit scores & background frequencies for window-40 composition bias
const FS_ORDER = "ACDEFGHIKLMNPQRSTVWY";
const FS_INDEX = new Map<string, number>();
for (let i = 0; i < FS_ORDER.length; i++) FS_INDEX.set(FS_ORDER[i], i);

const PROBM: number[][] = [
  [3.9291, -0.4085, -1.7534, -0.8639, -2.2101, 0.1596, -1.6251, -1.3218, -0.7340, -1.4646, -0.9353, -1.5307, -0.8143, -0.8040, -1.4135, 1.1158, -0.0454, -0.1894, -2.5269, -1.7640],
  [-0.4085, 8.5821, -3.4600, -3.6125, -2.3755, -2.5004, -2.9878, -1.2277, -3.0363, -1.2775, -1.4198, -2.6598, -2.7952, -2.9019, -3.3892, -0.8750, -0.8667, -0.8077, -2.3041, -2.4071],
  [-1.7534, -3.4600, 5.7742, 1.5103, -3.4839, -1.3135, -1.1189, -3.1212, -0.7018, -3.6057, -3.0585, 1.2717, -1.4801, -0.3134, -1.6058, -0.2610, -1.0507, -3.1426, -4.2143, -3.0650],
  [-0.8639, -3.6125, 1.5103, 4.9028, -3.1924, -2.1102, -0.1177, -3.1944, 0.7753, -2.8465, -1.9980, -0.2680, -1.1162, 1.8546, -0.1154, -0.1469, -0.8633, -2.4423, -2.8354, -2.0205],
  [-2.2101, -2.3755, -3.4839, -3.1924, 6.0461, -3.1074, -1.2342, -0.1609, -3.0787, 0.4148, 0.0126, -2.9940, -3.5973, -3.1644, -2.7863, -2.3690, -2.1076, -0.8490, 0.9176, 2.9391],
  [0.1596, -2.5004, -1.3135, -2.1102, -3.1074, 5.5633, -2.0409, -3.7249, -1.5280, -3.6270, -2.6766, -0.4228, -2.1335, -1.7852, -2.3041, -0.2925, -1.5754, -3.1387, -2.4915, -3.0398],
  [-1.6251, -2.9878, -1.1189, -0.1177, -1.2342, -2.0409, 7.5111, -3.2316, -0.7210, -2.7867, -1.5513, 0.5785, -2.1609, 0.4480, -0.2499, -0.8816, -1.6859, -3.1175, -2.3422, 1.6926],
  [-1.3218, -1.2277, -3.1212, -3.1944, -0.1609, -3.7249, -3.2316, 3.9985, -2.6701, 1.5216, 1.1268, -3.2170, -2.7567, -2.7696, -2.9902, -2.3482, -0.7176, 2.5470, -2.5805, -1.3314],
  [-0.7340, -3.0363, -0.7018, 0.7753, -3.0787, -1.5280, -0.7210, -2.6701, 4.5046, -2.4468, -1.3547, -0.1790, -1.0136, 1.2726, 2.1087, -0.2034, -0.6696, -2.2624, -2.9564, -1.8200],
  [-1.4646, -1.2775, -3.6057, -2.8465, 0.4148, -3.6270, -2.7867, 1.5216, -2.4468, 3.8494, 1.9918, -3.3789, -2.8601, -2.1339, -2.1546, -2.4426, -1.1975, 0.7884, -1.6319, -1.0621],
  [-0.9353, -1.4198, -3.0585, -1.9980, 0.0126, -2.6766, -1.5513, 1.1268, -1.3547, 1.9918, 5.3926, -2.1509, -2.4764, -0.4210, -1.3671, -1.4809, -0.6663, 0.6872, -1.4248, -0.9949],
  [-1.5307, -2.6598, 1.2717, -0.2680, -2.9940, -0.4228, 0.5785, -3.2170, -0.1790, -3.3789, -2.1509, 5.6532, -2.0004, 0.0017, -0.4398, 0.6009, -0.0461, -2.8763, -3.6959, -2.0818],
  [-0.8143, -2.7952, -1.4801, -1.1162, -3.5973, -2.1335, -2.1609, -2.7567, -1.0136, -2.8601, -2.4764, -2.0004, 7.3646, -1.2819, -2.1086, -0.8090, -1.0753, -2.3487, -3.6542, -2.9198],
  [-0.8040, -2.9019, -0.3134, 1.8546, -3.1644, -1.7852, 0.4480, -2.7696, 1.2726, -2.1339, -0.4210, 0.0017, -1.2819, 5.2851, 0.9828, -0.1011, -0.6753, -2.1984, -1.9465, -1.4211],
  [-1.4135, -3.3892, -1.6058, -0.1154, -2.7863, -2.3041, -0.2499, -2.9902, 2.1087, -2.1546, -1.3671, -0.4398, -2.1086, 0.9828, 5.4735, -0.7648, -1.1223, -2.5026, -2.6794, -1.6939],
  [1.1158, -0.8750, -0.2610, -0.1469, -2.3690, -0.2925, -0.8816, -2.3482, -0.2034, -2.4426, -1.4809, 0.6009, -0.8090, -0.1011, -0.7648, 3.8844, 1.3811, -1.6462, -2.7519, -1.6858],
  [-0.0454, -0.8667, -1.0507, -0.8633, -2.1076, -1.5754, -1.6859, -0.7176, -0.6696, -1.1975, -0.6663, -0.0461, -1.0753, -0.6753, -1.1223, 1.3811, 4.5453, -0.0555, -2.4289, -1.6060],
  [-0.1894, -0.8077, -3.1426, -2.4423, -0.8490, -3.1387, -3.1175, 2.5470, -2.2624, 0.7884, 0.6872, -2.8763, -2.3487, -2.1984, -2.5026, -1.6462, -0.0555, 3.7689, -2.8343, -1.2075],
  [-2.5269, -2.3041, -4.2143, -2.8354, 0.9176, -2.4915, -2.3422, -2.5805, -2.9564, -1.6319, -1.4248, -3.6959, -3.6542, -1.9465, -2.6794, -2.7519, -2.4289, -2.8343, 10.5040, 2.1542],
  [-1.7640, -2.4071, -3.0650, -2.0205, 2.9391, -3.0398, 1.6926, -1.3314, -1.8200, -1.0621, -0.9949, -2.0818, -2.9198, -1.4211, -1.6939, -1.6859, -1.6060, -1.2075, 2.1542, 6.5950],
];

const PBACK_RAW = [
  0.07422, 0.02469, 0.05363, 0.05431, 0.04742, 0.07415, 0.02621, 0.06792, 0.05815, 0.09891,
  0.02499, 0.04465, 0.03854, 0.03426, 0.05161, 0.05723, 0.05089, 0.07292, 0.01303, 0.03228,
  0.00001,
];

// Compact 73-knot SCOPe40 SVA lookup table for aa_weight=1.4 (max interpolation error < 0.0015 vs full CSV)
// Columns: [score, fam_p_low, fam_p_high, sfam_p_low, sfam_p_high, fold_p_low, fold_p_high]
// Adapted under MIT License from ronboger/zerop (Copyright (c) 2026 Ron Boger).
const SVA_AA14_KNOTS: ReadonlyArray<readonly [number, number, number, number, number, number, number]> = [
  [0.0, 0.0, 0.0001, 0.0, 0.0003, 0.001, 0.0013],
  [57.37, 0.0001, 0.0002, 0.0015, 0.0018, 0.0058, 0.0062],
  [60.12, 0.0001, 0.0002, 0.0016, 0.0018, 0.0082, 0.0086],
  [65.12, 0.0001, 0.0002, 0.0016, 0.0018, 0.0084, 0.0091],
  [66.8, 0.0001, 0.0002, 0.0016, 0.0018, 0.0114, 0.0119],
  [71.91, 0.0001, 0.0002, 0.0031, 0.0034, 0.0114, 0.0119],
  [74.54, 0.0001, 0.0003, 0.0031, 0.0034, 0.014, 0.0176],
  [75.49, 0.0001, 0.0003, 0.0031, 0.0034, 0.0172, 0.0179],
  [89.71, 0.0005, 0.0007, 0.004, 0.0054, 0.0178, 0.0182],
  [92.19, 0.0005, 0.0007, 0.0053, 0.0062, 0.0228, 0.0238],
  [94.76, 0.0005, 0.0007, 0.0053, 0.008, 0.0228, 0.0253],
  [96.17, 0.0005, 0.0007, 0.0076, 0.0083, 0.0272, 0.0282],
  [98.9, 0.0005, 0.0007, 0.0078, 0.0083, 0.0274, 0.0283],
  [101.97, 0.0005, 0.0007, 0.0078, 0.0083, 0.0317, 0.0324],
  [106.63, 0.0005, 0.0008, 0.0091, 0.0094, 0.0317, 0.0324],
  [108.43, 0.0005, 0.0009, 0.0091, 0.0095, 0.0461, 0.0467],
  [115.75, 0.0008, 0.001, 0.0091, 0.0095, 0.0461, 0.0467],
  [120.15, 0.0008, 0.001, 0.0091, 0.0095, 0.0498, 0.0503],
  [129.22, 0.0008, 0.001, 0.0113, 0.0119, 0.0498, 0.0509],
  [131.68, 0.0008, 0.001, 0.0113, 0.0119, 0.0583, 0.0598],
  [134.61, 0.0008, 0.001, 0.0113, 0.0119, 0.0583, 0.0598],
  [137.4, 0.0008, 0.001, 0.0127, 0.0138, 0.0682, 0.0708],
  [140.21, 0.0008, 0.001, 0.0129, 0.0141, 0.0805, 0.0869],
  [143.54, 0.0008, 0.001, 0.0129, 0.0149, 0.1125, 0.1171],
  [146.42, 0.0008, 0.001, 0.0183, 0.0189, 0.1174, 0.118],
  [160.7, 0.0008, 0.0022, 0.0183, 0.0205, 0.1174, 0.118],
  [164.91, 0.0018, 0.0023, 0.0209, 0.0251, 0.1402, 0.1412],
  [169.53, 0.0018, 0.0024, 0.0289, 0.0316, 0.1402, 0.1412],
  [174.08, 0.0018, 0.0025, 0.0303, 0.0322, 0.1447, 0.1464],
  [177.85, 0.0018, 0.0031, 0.0319, 0.0334, 0.1807, 0.1848],
  [184.38, 0.0018, 0.004, 0.0319, 0.0337, 0.19, 0.1936],
  [190.81, 0.0029, 0.0065, 0.0415, 0.0444, 0.2463, 0.2493],
  [197.05, 0.0065, 0.0078, 0.0491, 0.0498, 0.2516, 0.2549],
  [203.84, 0.0074, 0.0078, 0.0491, 0.0498, 0.28, 0.288],
  [206.13, 0.0074, 0.0078, 0.0491, 0.0498, 0.2966, 0.3016],
  [211.05, 0.0074, 0.0078, 0.0491, 0.0498, 0.3082, 0.3112],
  [219.42, 0.0074, 0.0078, 0.0498, 0.062, 0.325, 0.3279],
  [228.97, 0.0074, 0.0078, 0.0616, 0.0637, 0.3775, 0.3828],
  [234.41, 0.0074, 0.0078, 0.0616, 0.0722, 0.3997, 0.4025],
  [238.99, 0.0074, 0.0078, 0.0616, 0.0903, 0.4376, 0.4399],
  [249.29, 0.008, 0.0087, 0.0911, 0.0922, 0.4645, 0.4664],
  [259.38, 0.0091, 0.0102, 0.0911, 0.0941, 0.5054, 0.5066],
  [262.68, 0.0092, 0.0102, 0.0924, 0.096, 0.5054, 0.5066],
  [271.25, 0.0092, 0.0102, 0.1042, 0.1085, 0.5054, 0.5066],
  [284.0, 0.0092, 0.0107, 0.1264, 0.1304, 0.5303, 0.5339],
  [290.96, 0.0094, 0.011, 0.1293, 0.1322, 0.55, 0.5539],
  [298.62, 0.01, 0.0112, 0.1297, 0.1324, 0.5612, 0.5634],
  [313.71, 0.01, 0.012, 0.1346, 0.1359, 0.6276, 0.6308],
  [319.23, 0.01, 0.0128, 0.1346, 0.1359, 0.6962, 0.699],
  [329.36, 0.0106, 0.0132, 0.1346, 0.1359, 0.6971, 0.7],
  [347.66, 0.0138, 0.016, 0.1437, 0.1466, 0.7399, 0.7437],
  [367.91, 0.0152, 0.0167, 0.1783, 0.181, 0.7831, 0.7848],
  [375.79, 0.0152, 0.0167, 0.1937, 0.1963, 0.7831, 0.7848],
  [394.72, 0.0165, 0.019, 0.1941, 0.2016, 0.7888, 0.7921],
  [404.06, 0.0204, 0.0261, 0.1951, 0.2176, 0.8061, 0.8139],
  [422.16, 0.0261, 0.0318, 0.2137, 0.2287, 0.8551, 0.8607],
  [432.34, 0.03, 0.0343, 0.2277, 0.2316, 0.8813, 0.8835],
  [455.26, 0.05, 0.0524, 0.2544, 0.257, 0.8814, 0.8847],
  [488.89, 0.0582, 0.0627, 0.3428, 0.3511, 0.8921, 0.9314],
  [517.17, 0.0974, 0.1, 0.3903, 0.3947, 0.928, 0.9318],
  [555.74, 0.0974, 0.1, 0.4465, 0.4521, 0.9332, 0.9363],
  [573.72, 0.1083, 0.1109, 0.4582, 0.4639, 0.9359, 0.94],
  [601.99, 0.1324, 0.1349, 0.4675, 0.473, 0.9401, 0.9468],
  [630.27, 0.1466, 0.1489, 0.4952, 0.5009, 0.9477, 0.9558],
  [686.82, 0.1483, 0.1507, 0.6024, 0.6095, 0.9719, 0.9796],
  [771.65, 0.2828, 0.2896, 0.7111, 0.7152, 0.9781, 0.9817],
  [799.93, 0.3077, 0.322, 0.7185, 0.7283, 0.9787, 0.9845],
  [913.03, 0.395, 0.4431, 0.7301, 0.767, 0.9803, 0.9971],
  [941.31, 0.4175, 0.4634, 0.7395, 0.7748, 0.9819, 0.9978],
  [1139.24, 0.5764, 0.5845, 0.8182, 0.825, 0.9947, 0.9978],
  [1167.52, 0.5883, 0.5935, 0.8275, 0.8331, 0.9956, 0.9979],
  [1648.21, 0.591, 0.5935, 0.9496, 0.9897, 0.996, 1.0],
  [7157.23, 0.8824, 1.0, 0.9935, 1.0, 0.9973, 1.0],
];

function polymerNullMoments(seqLen: number): { mu: Float64Array; sd: Float64Array } {
  const sCos = 1.0 / Math.sqrt(3.0);
  const sChir1 = Math.sqrt(2.0) / 3.0;

  let wSum = 0;
  const rgN = 2049;
  const rgStep = (20.0 - 3.8) / (rgN - 1);
  let muR = 0;
  for (let i = 0; i < rgN; i++) {
    const r = 3.8 + i * rgStep;
    const w = r * r * Math.exp(-(r * r) / 32.0);
    wSum += w;
    muR += w * r;
  }
  muR /= wSum;
  let varR = 0;
  for (let i = 0; i < rgN; i++) {
    const r = 3.8 + i * rgStep;
    const w = (r * r * Math.exp(-(r * r) / 32.0)) / wSum;
    const dr = r - muR;
    varR += w * dr * dr;
  }
  const sdR = Math.sqrt(varR);

  let sdSep4 = 3.0;
  let sdLog = Math.log1p(Math.max(seqLen, 2));
  let muF = 0.1;
  let sdF = 0.15;
  if (seqLen >= 4) {
    let wtSum = 0;
    for (let d = 2; d < seqLen; d++) {
      wtSum += (seqLen - d) * Math.pow(d, -1.5);
    }
    let eSep4Sq = 0;
    let eLogSq = 0;
    let eF = 0;
    let eFSq = 0;
    for (let d = 2; d < seqLen; d++) {
      const wt = ((seqLen - d) * Math.pow(d, -1.5)) / wtSum;
      const m4 = Math.min(d, 4.0);
      const lg = Math.log1p(d);
      const f = d / seqLen;
      eSep4Sq += wt * m4 * m4;
      eLogSq += wt * lg * lg;
      eF += wt * f;
      eFSq += wt * f * f;
    }
    sdSep4 = Math.sqrt(eSep4Sq);
    sdLog = Math.sqrt(eLogSq);
    muF = eF;
    sdF = Math.sqrt(Math.max(eFSq - muF * muF, 1e-6));
  }

  const mu = new Float64Array([1.0 / 3.0, 0, 0, 0, muR, 0, 0, muF, 0, 0]);
  const sd = new Float64Array([0.5 * sCos, sCos, sCos, sCos, sdR, sdSep4, sdLog, sdF, sChir1, sCos]);
  return { mu, sd };
}

/**
 * Compute exact 0p (L * 55) flat Float32Array unit descriptors directly from flat C-alpha coords.
 */
export function featurizeCaReflect(coords: Float64Array, n: number): Float32Array {
  const out = new Float32Array(n * ZEROP_DIM);
  if (n < 3) return out;

  const kNn = Math.min(4, Math.max(n - 1, 1));
  const vc = new Float64Array(n * 3);
  for (let i = 0; i < n; i++) {
    const o = i * 3;
    if (i > 0 && i < n - 1) {
      const x = 2 * coords[o] - 0.5 * (coords[o - 3] + coords[o + 3]);
      const y = 2 * coords[o + 1] - 0.5 * (coords[o - 2] + coords[o + 4]);
      const z = 2 * coords[o + 2] - 0.5 * (coords[o - 1] + coords[o + 5]);
      if (Number.isFinite(x) && Number.isFinite(y) && Number.isFinite(z)) {
        vc[o] = x;
        vc[o + 1] = y;
        vc[o + 2] = z;
      } else {
        vc[o] = coords[o];
        vc[o + 1] = coords[o + 1];
        vc[o + 2] = coords[o + 2];
      }
    } else {
      vc[o] = coords[o];
      vc[o + 1] = coords[o + 1];
      vc[o + 2] = coords[o + 2];
    }
  }

  // Backbone unit tangent vectors u1, u2 and binormal b_i = unit(u1 x u2)
  const u1 = new Float64Array(n * 3);
  const u2 = new Float64Array(n * 3);
  const binorm = new Float64Array(n * 3);
  for (let i = 0; i < n; i++) {
    const prev = Math.max(i - 1, 0) * 3;
    const cur = i * 3;
    const nxt = Math.min(i + 1, n - 1) * 3;
    let dx = coords[cur] - coords[prev];
    let dy = coords[cur + 1] - coords[prev + 1];
    let dz = coords[cur + 2] - coords[prev + 2];
    let norm = Math.max(Math.hypot(dx, dy, dz), 1e-10);
    u1[cur] = dx / norm;
    u1[cur + 1] = dy / norm;
    u1[cur + 2] = dz / norm;

    dx = coords[nxt] - coords[cur];
    dy = coords[nxt + 1] - coords[cur + 1];
    dz = coords[nxt + 2] - coords[cur + 2];
    norm = Math.max(Math.hypot(dx, dy, dz), 1e-10);
    u2[cur] = dx / norm;
    u2[cur + 1] = dy / norm;
    u2[cur + 2] = dz / norm;

    const bx = u1[cur + 1] * u2[cur + 2] - u1[cur + 2] * u2[cur + 1];
    const by = u1[cur + 2] * u2[cur] - u1[cur] * u2[cur + 2];
    const bz = u1[cur] * u2[cur + 1] - u1[cur + 1] * u2[cur];
    const bn = Math.max(Math.hypot(bx, by, bz), 1e-10);
    binorm[cur] = bx / bn;
    binorm[cur + 1] = by / bn;
    binorm[cur + 2] = bz / bn;
  }

  const { mu, sd } = polymerNullMoments(n);
  const invSqrt10 = 1.0 / Math.sqrt(10.0);
  const invSqrt45 = 1.0 / Math.sqrt(45.0);

  const bestIdx = new Int32Array(kNn);
  const bestDist = new Float64Array(kNn);
  const raw = new Float64Array(kNn * 10);
  const weights = new Float64Array(kNn);
  const pBar = new Float64Array(10);
  const feat55 = new Float64Array(ZEROP_DIM);

  for (let i = 1; i < n - 1; i++) {
    const oi = i * 3;
    const vix = vc[oi];
    const viy = vc[oi + 1];
    const viz = vc[oi + 2];
    if (!Number.isFinite(vix) || !Number.isFinite(viy) || !Number.isFinite(viz)) continue;

    bestDist.fill(Infinity);
    bestIdx.fill(1);
    let foundNonAdj = false;

    for (let pass = 0; pass < 2; pass++) {
      for (let j = 1; j < n - 1; j++) {
        if (pass === 0 && Math.abs(j - i) <= 1) continue;
        if (pass === 1 && j === i) continue;
        const oj = j * 3;
        const d = Math.hypot(vc[oj] - vix, vc[oj + 1] - viy, vc[oj + 2] - viz);
        if (d < bestDist[kNn - 1]) {
          foundNonAdj = true;
          let pos = kNn - 1;
          while (pos > 0 && d < bestDist[pos - 1]) {
            bestDist[pos] = bestDist[pos - 1];
            bestIdx[pos] = bestIdx[pos - 1];
            pos--;
          }
          bestDist[pos] = d;
          bestIdx[pos] = j;
        }
      }
      if (foundNonAdj) break;
    }

    let wSum = 0;
    for (let k = 0; k < kNn; k++) {
      const d = bestDist[k];
      const w = Number.isFinite(d) ? Math.exp(-(d * d) / 32.0) : 0;
      weights[k] = w;
      wSum += w;
    }
    if (wSum <= 1e-30) continue;
    for (let k = 0; k < kNn; k++) weights[k] /= wSum;

    const u1x = u1[oi], u1y = u1[oi + 1], u1z = u1[oi + 2];
    const u2x = u2[oi], u2y = u2[oi + 1], u2z = u2[oi + 2];
    const bix = binorm[oi], biy = binorm[oi + 1], biz = binorm[oi + 2];
    const cix = coords[oi], ciy = coords[oi + 1], ciz = coords[oi + 2];

    for (let k = 0; k < kNn; k++) {
      const sj = Math.max(1, Math.min(n - 2, bestIdx[k]));
      const oj = sj * 3;
      const u3x = u1[oj], u3y = u1[oj + 1], u3z = u1[oj + 2];
      const u4x = u2[oj], u4y = u2[oj + 1], u4z = u2[oj + 2];
      const dx = coords[oj] - cix;
      const dy = coords[oj + 1] - ciy;
      const dz = coords[oj + 2] - ciz;
      const distCa = Math.hypot(dx, dy, dz);
      const invD = 1.0 / Math.max(distCa, 1e-10);
      const u5x = dx * invD;
      const u5y = dy * invD;
      const u5z = dz * invD;
      const sep = sj - i;
      const signSep = sep > 0 ? 1 : sep < 0 ? -1 : 0;
      const absSep = Math.abs(sep);

      const cx = u1y * u3z - u1z * u3y;
      const cy = u1z * u3x - u1x * u3z;
      const cz = u1x * u3y - u1y * u3x;

      const rOff = k * 10;
      raw[rOff] = u3x * u4x + u3y * u4y + u3z * u4z;
      raw[rOff + 1] = u1x * u4x + u1y * u4y + u1z * u4z;
      raw[rOff + 2] = u2x * u3x + u2y * u3y + u2z * u3z;
      raw[rOff + 3] = u1x * u3x + u1y * u3y + u1z * u3z;
      raw[rOff + 4] = distCa;
      raw[rOff + 5] = signSep * Math.min(absSep, 4.0);
      raw[rOff + 6] = signSep * Math.log1p(absSep);
      raw[rOff + 7] = absSep / n;
      raw[rOff + 8] = cx * u5x + cy * u5y + cz * u5z;
      raw[rOff + 9] = bix * u5x + biy * u5y + biz * u5z;
    }

    pBar.fill(0);
    for (let k = 0; k < kNn; k++) {
      const wk = weights[k];
      const rOff = k * 10;
      for (let m = 0; m < 10; m++) pBar[m] += wk * raw[rOff + m];
    }

    for (let m = 0; m < 10; m++) {
      feat55[m] = ((pBar[m] - mu[m]) / sd[m]) * invSqrt10;
    }
    for (let q = 0; q < 45; q++) {
      const r = OFF_LP[q];
      const c = OFF_CP[q];
      let pRc = 0;
      for (let k = 0; k < kNn; k++) {
        pRc += weights[k] * raw[k * 10 + r] * raw[k * 10 + c];
      }
      feat55[10 + q] =
        ((pRc - mu[r] * pBar[c] - mu[c] * pBar[r] + mu[r] * mu[c]) / (sd[r] * sd[c])) * invSqrt45;
    }

    let sq = 0;
    for (let d = 0; d < ZEROP_DIM; d++) {
      const v = Number.isFinite(feat55[d]) ? feat55[d] : 0;
      feat55[d] = v;
      sq += v * v;
    }
    const invNorm = 1.0 / Math.max(Math.sqrt(sq), 1e-8);
    const dOff = i * ZEROP_DIM;
    for (let d = 0; d < ZEROP_DIM; d++) out[dOff + d] = feat55[d] * invNorm;
  }

  return out;
}

function computeCompBias(seq: string, aaWeight: number): Float32Array {
  const n = seq.length;
  const out = new Float32Array(n);
  if (n === 0 || aaWeight <= 0) return out;

  const lamOverLn2 = 0.34657 / Math.LN2;
  const pBack = new Float64Array(21);
  for (let i = 0; i < 20; i++) pBack[i] = PBACK_RAW[i] * (1.0 - PBACK_RAW[20]);
  pBack[20] = PBACK_RAW[20];

  const subM = new Int16Array(21 * 21);
  const xv = aaWeight * lamOverLn2 * -1.0;
  const xInt = Math.trunc(xv < 0 ? xv - 0.5 : xv + 0.5);
  for (let i = 0; i < 20; i++) {
    for (let j = 0; j < 20; j++) {
      const v = aaWeight * lamOverLn2 * PROBM[i][j];
      subM[i * 21 + j] = Math.trunc(v < 0 ? v - 0.5 : v + 0.5);
    }
    subM[i * 21 + 20] = xInt;
    subM[20 * 21 + i] = xInt;
  }
  subM[20 * 21 + 20] = xInt;

  const rowBg = new Float64Array(21);
  for (let i = 0; i < 21; i++) {
    let s = 0;
    for (let j = 0; j < 21; j++) s += subM[i * 21 + j] * pBack[j];
    rowBg[i] = s;
  }

  const ids = new Int32Array(n);
  for (let i = 0; i < n; i++) ids[i] = FS_INDEX.get(seq[i].toUpperCase()) ?? 20;

  for (let i = 0; i < n; i++) {
    const lo = Math.max(0, i - 20);
    const hi = Math.min(n, i + 20);
    const wlen = hi - lo;
    const si = ids[i];
    const rowOff = si * 21;
    let sVal = -subM[rowOff + si];
    for (let k = lo; k < hi; k++) sVal += subM[rowOff + ids[k]];
    const deltaS = -sVal / wlen + rowBg[si];
    out[i] = Math.trunc(deltaS < 0 ? deltaS - 0.5 : deltaS + 0.5);
  }
  return out;
}

function gotohAffineSw0p(
  u: Float32Array,
  n: number,
  m: number,
  needPath: boolean,
): { score: number; pairs: Array<[number, number]> } {
  if (n === 0 || m === 0) return { score: 0, pairs: [] };
  const w = m + 1;
  const NEG = -1e30;
  const hPrev = new Float64Array(w);
  const hCur = new Float64Array(w);
  const fCur = new Float64Array(w).fill(NEG);
  const trace = needPath ? new Uint8Array((n + 1) * w) : null;

  let bestScore = 0;
  let bi = 0;
  let bj = 0;

  for (let i = 1; i <= n; i++) {
    hCur[0] = 0;
    let eVal = NEG;
    const uRow = (i - 1) * m;
    const tRow = i * w;
    for (let j = 1; j <= m; j++) {
      const eOpen = hCur[j - 1] - ZEROP_GAP_OPEN;
      const eExt = eVal - ZEROP_GAP_EXTEND;
      const eFromExt = eExt > eOpen;
      eVal = eFromExt ? eExt : eOpen;

      const fOpen = hPrev[j] - ZEROP_GAP_OPEN;
      const fExt = fCur[j] - ZEROP_GAP_EXTEND;
      const fFromExt = fExt > fOpen;
      const fVal = fFromExt ? fExt : fOpen;
      fCur[j] = fVal;

      const hDiag = hPrev[j - 1] + u[uRow + (j - 1)];
      let hVal = 0;
      let hSrc = 0;
      if (hDiag > hVal) {
        hVal = hDiag;
        hSrc = 1;
      }
      if (eVal > hVal) {
        hVal = eVal;
        hSrc = 2;
      }
      if (fVal > hVal) {
        hVal = fVal;
        hSrc = 3;
      }
      hCur[j] = hVal;
      if (trace) {
        trace[tRow + j] = hSrc | (eFromExt ? 4 : 0) | (fFromExt ? 8 : 0);
      }
      if (hVal > bestScore) {
        bestScore = hVal;
        bi = i;
        bj = j;
      }
    }
    hPrev.set(hCur);
  }

  if (!needPath || !trace || bestScore <= 0) return { score: bestScore, pairs: [] };

  const pairs: Array<[number, number]> = [];
  let i = bi;
  let j = bj;
  let state = 0;
  while (i > 0 && j > 0) {
    const t = trace[i * w + j];
    if (state === 0) {
      const hs = t & 3;
      if (hs === 0) break;
      if (hs === 1) {
        pairs.push([i - 1, j - 1]);
        i--;
        j--;
      } else if (hs === 2) {
        state = 1;
      } else {
        state = 2;
      }
    } else if (state === 1) {
      const es = (t >> 2) & 1;
      j--;
      if (es === 0) state = 0;
    } else {
      const fs = (t >> 3) & 1;
      i--;
      if (fs === 0) state = 0;
    }
  }
  pairs.reverse();
  return { score: bestScore, pairs };
}

function computeAlnLddt(
  pairs: Array<[number, number]>,
  coordsA: Float64Array,
  la: number,
  coordsB: Float64Array,
  cutoff = 15.0,
): number {
  const k = pairs.length;
  if (k < 2) return 0;
  const cutSq = cutoff * cutoff;

  // Query neighbor count within cutoff for each aligned residue in A
  const qCounts = new Int32Array(k);
  for (let p = 0; p < k; p++) {
    const ia = pairs[p][0];
    const ax = coordsA[ia * 3], ay = coordsA[ia * 3 + 1], az = coordsA[ia * 3 + 2];
    let cnt = 0;
    for (let j = 0; j < la; j++) {
      if (j === ia) continue;
      const dx = coordsA[j * 3] - ax;
      const dy = coordsA[j * 3 + 1] - ay;
      const dz = coordsA[j * 3 + 2] - az;
      if (dx * dx + dy * dy + dz * dz < cutSq) cnt++;
    }
    qCounts[p] = cnt;
  }

  let lddtSum = 0;
  let validCnt = 0;
  for (let p = 0; p < k; p++) {
    if (qCounts[p] <= 0) continue;
    const ia = pairs[p][0] * 3;
    const ib = pairs[p][1] * 3;
    const ax = coordsA[ia], ay = coordsA[ia + 1], az = coordsA[ia + 2];
    const bx = coordsB[ib], by = coordsB[ib + 1], bz = coordsB[ib + 2];
    let pres = 0;
    for (let q = 0; q < k; q++) {
      if (q === p) continue;
      const ja = pairs[q][0] * 3;
      const dxA = coordsA[ja] - ax;
      const dyA = coordsA[ja + 1] - ay;
      const dzA = coordsA[ja + 2] - az;
      const dASq = dxA * dxA + dyA * dyA + dzA * dzA;
      if (dASq >= cutSq) continue;
      const dA = Math.sqrt(dASq);
      const jb = pairs[q][1] * 3;
      const dB = Math.hypot(coordsB[jb] - bx, coordsB[jb + 1] - by, coordsB[jb + 2] - bz);
      const dl = Math.abs(dA - dB);
      if (dl < 0.5) pres += 1.0;
      else if (dl < 1.0) pres += 0.75;
      else if (dl < 2.0) pres += 0.5;
      else if (dl < 4.0) pres += 0.25;
    }
    lddtSum += pres / qCounts[p];
    validCnt++;
  }
  return validCnt > 0 ? lddtSum / validCnt : 0;
}

function computePathTmAndRmsd(
  pairs: Array<[number, number]>,
  coordsA: Float64Array,
  coordsB: Float64Array,
): { tmPath: number; rmsdA: number } {
  const k = pairs.length;
  if (k < 3) return { tmPath: 0, rmsdA: Number.NaN };

  const baseTf = kabsch(coordsA, coordsB, pairs);
  const r0 = baseTf.rot;
  const [t0x, t0y, t0z] = baseTf.trans;
  let sqSum = 0;
  for (let p = 0; p < k; p++) {
    const ia = pairs[p][0] * 3;
    const ib = pairs[p][1] * 3;
    const x = coordsA[ia], y = coordsA[ia + 1], z = coordsA[ia + 2];
    const dx = r0[0][0] * x + r0[0][1] * y + r0[0][2] * z + t0x - coordsB[ib];
    const dy = r0[1][0] * x + r0[1][1] * y + r0[1][2] * z + t0y - coordsB[ib + 1];
    const dz = r0[2][0] * x + r0[2][1] * y + r0[2][2] * z + t0z - coordsB[ib + 2];
    sqSum += dx * dx + dy * dy + dz * dz;
  }
  const rmsdA = Math.sqrt(sqSum / k);

  const qSpan = pairs[k - 1][0] - pairs[0][0] + 1;
  const tSpan = pairs[k - 1][1] - pairs[0][1] + 1;
  const normLen = Math.max(Math.min(qSpan, tSpan), 1);
  const d0 = normLen > 21 ? Math.max(0.5, 1.24 * Math.cbrt(normLen - 15) - 1.8) : 0.5;
  const d0Sq = d0 * d0;
  const dSearch = Math.max(d0, 1.5);

  const evalTm = (tf: { rot: number[][]; trans: [number, number, number] }) => {
    const r = tf.rot;
    const [tx, ty, tz] = tf.trans;
    const dSq = new Float64Array(k);
    let tm = 0;
    for (let p = 0; p < k; p++) {
      const ia = pairs[p][0] * 3;
      const ib = pairs[p][1] * 3;
      const x = coordsA[ia], y = coordsA[ia + 1], z = coordsA[ia + 2];
      const dx = r[0][0] * x + r[0][1] * y + r[0][2] * z + tx - coordsB[ib];
      const dy = r[1][0] * x + r[1][1] * y + r[1][2] * z + ty - coordsB[ib + 1];
      const dz = r[2][0] * x + r[2][1] * y + r[2][2] * z + tz - coordsB[ib + 2];
      const dd = dx * dx + dy * dy + dz * dz;
      dSq[p] = dd;
      tm += 1.0 / (1.0 + dd / d0Sq);
    }
    return { tm: tm / normLen, dSq };
  };

  let bestTm = evalTm(baseTf).tm;
  const fragLens = [k, Math.floor(k / 2), Math.floor(k / 4), 12, 8];
  const seen = new Set<number>();
  for (const rawFl of fragLens) {
    const fl = Math.max(4, Math.min(k, rawFl));
    if (seen.has(fl)) continue;
    seen.add(fl);
    const step = Math.max(1, Math.floor(fl / 2));
    for (let start = 0; start <= k - fl; start += step) {
      let tf = kabsch(coordsA, coordsB, pairs.slice(start, start + fl));
      for (let it = 0; it < 3; it++) {
        const res = evalTm(tf);
        if (res.tm > bestTm) bestTm = res.tm;
        const cutSq = (dSearch * (it === 0 ? 2.0 : 1.0)) ** 2;
        const sub: Array<[number, number]> = [];
        for (let p = 0; p < k; p++) {
          if (res.dSq[p] <= cutSq) sub.push(pairs[p]);
        }
        if (sub.length < 3) break;
        tf = kabsch(coordsA, coordsB, sub);
      }
      const fin = evalTm(tf);
      if (fin.tm > bestTm) bestTm = fin.tm;
    }
  }
  return { tmPath: bestTm, rmsdA };
}

function makeSvaLevel(lo: number, hi: number): ZeropSvaLevel {
  const denom = 1.0 - lo + hi;
  return {
    pLow: lo,
    pHigh: hi,
    p: denom > 1e-12 ? hi / denom : 0.5,
  };
}

export function lookupZeropSva(swrev3d: number): {
  fam: ZeropSvaLevel;
  sfam: ZeropSvaLevel;
  fold: ZeropSvaLevel;
} {
  const s = Math.max(0, swrev3d);
  const last = SVA_AA14_KNOTS.length - 1;
  if (s <= SVA_AA14_KNOTS[0][0]) {
    const r = SVA_AA14_KNOTS[0];
    return { fam: makeSvaLevel(r[1], r[2]), sfam: makeSvaLevel(r[3], r[4]), fold: makeSvaLevel(r[5], r[6]) };
  }
  if (s >= SVA_AA14_KNOTS[last][0]) {
    const r = SVA_AA14_KNOTS[last];
    return { fam: makeSvaLevel(r[1], r[2]), sfam: makeSvaLevel(r[3], r[4]), fold: makeSvaLevel(r[5], r[6]) };
  }
  let lo = 0;
  let hi = last;
  while (lo + 1 < hi) {
    const mid = (lo + hi) >> 1;
    if (SVA_AA14_KNOTS[mid][0] <= s) lo = mid;
    else hi = mid;
  }
  const a = SVA_AA14_KNOTS[lo];
  const b = SVA_AA14_KNOTS[hi];
  const f = (s - a[0]) / Math.max(b[0] - a[0], 1e-12);
  const lerp = (k: number) => a[k] + f * (b[k] - a[k]);
  return {
    fam: makeSvaLevel(lerp(1), lerp(2)),
    sfam: makeSvaLevel(lerp(3), lerp(4)),
    fold: makeSvaLevel(lerp(5), lerp(6)),
  };
}

export function computeZeropLayer(
  protA: ProteinData,
  protB: ProteinData,
  aaWeight = ZEROP_AA_WEIGHT_PRIMARY,
): ZeropLayerResult {
  const la = protA.seq.length;
  const lb = protB.seq.length;
  const featA = featurizeCaReflect(protA.coords, la);
  const featB = featurizeCaReflect(protB.coords, lb);

  const cosMat = new Float32Array(la * lb);
  for (let i = 0; i < la; i++) {
    const aOff = i * ZEROP_DIM;
    const rowOff = i * lb;
    for (let j = 0; j < lb; j++) {
      const bOff = j * ZEROP_DIM;
      let dot = 0;
      for (let d = 0; d < ZEROP_DIM; d++) dot += featA[aOff + d] * featB[bOff + d];
      cosMat[rowOff + j] = dot;
    }
  }

  const b62 = aaWeight > 0 ? buildBlosumMatrix(protA.seq, protB.seq) : null;
  const biasFwd = aaWeight > 0 ? computeCompBias(protA.seq, aaWeight) : null;
  const uFwd = new Float32Array(la * lb);
  for (let i = 0; i < la; i++) {
    const rowOff = i * lb;
    const bias = biasFwd ? biasFwd[i] : 0;
    for (let j = 0; j < lb; j++) {
      const idx = rowOff + j;
      uFwd[idx] = ZEROP_COS_SCALE * cosMat[idx] + ZEROP_COS_SHIFT + (b62 ? aaWeight * b62[idx] + bias : 0);
    }
  }
  const fwd = gotohAffineSw0p(uFwd, la, lb, true);

  // Reverse-query decoy
  const seqRev = protA.seq.split("").reverse().join("");
  const biasRev = aaWeight > 0 ? computeCompBias(seqRev, aaWeight) : null;
  const uRev = new Float32Array(la * lb);
  for (let i = 0; i < la; i++) {
    const srcRow = (la - 1 - i) * lb;
    const dstRow = i * lb;
    const bias = biasRev ? biasRev[i] : 0;
    for (let j = 0; j < lb; j++) {
      const sIdx = srcRow + j;
      uRev[dstRow + j] = ZEROP_COS_SCALE * cosMat[sIdx] + ZEROP_COS_SHIFT + (b62 ? aaWeight * b62[sIdx] + bias : 0);
    }
  }
  const rev = gotohAffineSw0p(uRev, la, lb, false);

  const fwdMinusRev = fwd.score - rev.score;
  const lddt = computeAlnLddt(fwd.pairs, protA.coords, la, protB.coords);
  const { tmPath, rmsdA } = computePathTmAndRmsd(fwd.pairs, protA.coords, protB.coords);
  const swrev3d = Math.max(0, fwdMinusRev) * Math.sqrt(Math.max(0, lddt) * Math.max(0, tmPath));
  const sva = lookupZeropSva(swrev3d);

  let cosSum = 0;
  let ident = 0;
  for (const [i, j] of fwd.pairs) {
    cosSum += cosMat[i * lb + j];
    if (protA.seq[i] === protB.seq[j]) ident++;
  }
  const alnLen = fwd.pairs.length;
  const spanA: [number, number] | null =
    alnLen > 0 ? [protA.resnums[fwd.pairs[0][0]], protA.resnums[fwd.pairs[alnLen - 1][0]]] : null;
  const spanB: [number, number] | null =
    alnLen > 0 ? [protB.resnums[fwd.pairs[0][1]], protB.resnums[fwd.pairs[alnLen - 1][1]]] : null;

  return {
    aaWeight,
    fwdScore: fwd.score,
    revScore: rev.score,
    fwdMinusRev,
    lddt,
    tmPath,
    rmsdPathA: rmsdA,
    swrev3d,
    alnLen,
    alnIdentPct: alnLen > 0 ? (100 * ident) / alnLen : 0,
    meanCosAln: alnLen > 0 ? cosSum / alnLen : 0,
    spanA,
    spanB,
    pairs: fwd.pairs,
    cosMatrix: cosMat,
    la,
    lb,
    sva,
    crcSfamThreshold: ZEROP_CRC_SFAM_ALPHA10,
    passesCrcSfam: swrev3d >= ZEROP_CRC_SFAM_ALPHA10,
  };
}
