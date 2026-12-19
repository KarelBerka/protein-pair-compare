import assert from "node:assert/strict";
import {
  computeConformalLayer,
  conformalFdrThreshold,
  conformalFnrThreshold,
  conformalPValue,
  getBuiltinCalibration,
  isotonicRegressionPava,
  parseCalibrationCsv,
  vennAbersPredict,
} from "../src/bio/conformal";
import { compareEcHierarchy } from "../src/bio/enzyme";
import { extractMmcifMetadata, extractPdbMetadata } from "../src/bio/fetchProtein";
import { computeEbaMatrix, localPlmAlignment } from "../src/bio/plm";
import {
  computeSequenceLayer,
  longestExactKmer,
  parseResidueRanges,
  sanitizeForBlosum,
} from "../src/bio/sequence";
import { computeStructureLayer } from "../src/bio/structure";
import type { ProteinData } from "../src/bio/types";
import { computeZeropLayer } from "../src/bio/zerop";
import {
  tierBlosum,
  tierConformal,
  tierEcLevel,
  tierPlmEba,
  tierSeqIdentity,
  tierStructProx,
  tierTmScore,
  tierZeropCos,
} from "../src/ui/thresholds";

function makeIdealHelix(
  id: string,
  seq: string,
  opts: { startResnum?: number; rotZDeg?: number; tx?: number; ty?: number; tz?: number; plddt?: number } = {},
): ProteinData {
  const { startResnum = 1, rotZDeg = 0, tx = 0, ty = 0, tz = 0, plddt = 92.0 } = opts;
  const n = seq.length;
  const coords = new Float64Array(n * 3);
  const resnums = new Int32Array(n);
  const plddts = new Float64Array(n);
  const rad = (rotZDeg * Math.PI) / 180;
  const c = Math.cos(rad);
  const s = Math.sin(rad);

  for (let i = 0; i < n; i++) {
    const theta = (i * 100 * Math.PI) / 180;
    const x0 = 2.3 * Math.cos(theta);
    const y0 = 2.3 * Math.sin(theta);
    const z0 = 1.5 * i;
    coords[i * 3] = c * x0 - s * y0 + tx;
    coords[i * 3 + 1] = s * x0 + c * y0 + ty;
    coords[i * 3 + 2] = z0 + tz;
    resnums[i] = startResnum + i;
    plddts[i] = plddt;
  }

  return {
    id,
    label: id,
    fullName: id,
    organism: "Synthetic",
    source: "unit-test",
    chainId: "A",
    trimmedSignalLen: 0,
    seq,
    coords,
    resnums,
    plddt: plddts,
    backboneAtoms: Array.from({ length: n }, (_, i) => ({
      CA: [coords[i * 3], coords[i * 3 + 1], coords[i * 3 + 2]],
    })),
    ecNumbers: [],
    reactions: [],
    activeSites: [],
    bindingSites: [],
  };
}

function runUnitTests(): void {
  console.log("1. Sequence utilities & FAO/WHO rules...");
  assert.equal(sanitizeForBlosum("ACUOXZ*"), "ACCKXZ*");
  const ranges = parseResidueRanges("8-14,18-20,162");
  assert.equal(ranges.has(8) && ranges.has(14) && ranges.has(162) && !ranges.has(15), true);

  const km = longestExactKmer("AAALIVTQTMKBBB", "CCCLIVTQTMKDDD");
  assert.equal(km.longestExactLen, 8);
  assert.equal(km.longestExactSeq, "LIVTQTMK");
  assert.equal(km.exact8aaCount, 1);
  assert.equal(km.exact6aaCount, 3);

  const seqSame = computeSequenceLayer("ACDEFGHIKLMNPQRSTVWY".repeat(5), "ACDEFGHIKLMNPQRSTVWY".repeat(5));
  assert.equal(seqSame.globalIdentityMinlenPct, 100);
  assert.equal(seqSame.fao80.faoWho80aaPositive, true);

  console.log("2. Synthetic 3D helix TM-align & 0p C-alpha invariance...");
  const seqA = "LKAEMEKLFQKLAAELKQLEKALQELAK";
  const seqB = "GLKAEMEKAFQKLAAELKQLDKALQELAKG";
  const pA = makeIdealHelix("HELIX_A", seqA, { startResnum: 1 });
  const pB = makeIdealHelix("HELIX_B", seqB, { startResnum: -2, rotZDeg: 55, tx: 14.5, ty: -7.2, tz: 22.0 });

  const st = computeStructureLayer(pA, pB, new Set([5, 6, 7, 8, 9, 10]));
  assert.ok(st.tmMax > 0.75, `Expected tmMax > 0.75, got ${st.tmMax}`);
  assert.ok(st.rmsdA < 0.5, `Expected rmsdA < 0.5, got ${st.rmsdA}`);
  assert.ok(st.epitopeStats && st.epitopeStats.epitopeRmsdA < 0.5);
  assert.equal(st.nearestDist1dB.length, seqB.length);
  assert.equal(st.alignedDist1dB.length, seqB.length);

  const zp = computeZeropLayer(pA, pB);
  assert.ok(zp.alnLen >= 20);
  assert.ok(zp.lddt > 0.85, `Expected LDDT > 0.85, got ${zp.lddt}`);
  assert.ok(zp.tmPath > 0.8, `Expected TM-path > 0.80, got ${zp.tmPath}`);
  assert.ok(zp.swrev3d > 100, `Expected swrev3d > 100, got ${zp.swrev3d}`);
  assert.equal(zp.cosMatrix.length, seqA.length * seqB.length);

  console.log("3. Conformal Protein Retrieval (PAVA, LTT break fix, CSV parser, exact parity)...");
  const pava = isotonicRegressionPava([1, 2, 2, 3, 4, 5], [0, 1, 0, 0, 1, 1]);
  assert.deepEqual(pava.uniqX, [1, 2, 3, 4, 5]);
  for (let i = 1; i < pava.yFit.length; i++) {
    assert.ok(pava.yFit[i] >= pava.yFit[i - 1] - 1e-12);
  }

  // Strict LTT fixed-sequence testing: top score is a false positive -> MUST return Infinity
  const failScores = Array.from({ length: 60 }, (_, i) => i).concat([100]);
  const failLabels = Array.from({ length: 60 }, () => 1).concat([0]);
  assert.equal(conformalFdrThreshold(failScores, failLabels, 0.1, 0.1), Infinity);

  // Built-in deterministic 400-point illustrative prior
  const cal = getBuiltinCalibration("tm_max");
  assert.equal(cal.scores.length, 400);
  assert.ok(cal.source.includes("non-empirical"));
  assert.equal(conformalPValue(cal.scores.filter((_, i) => cal.labels[i] === 0), 0.95) < 0.05, true);

  const cprIllust = computeConformalLayer(seqSame, st, null, "tm_max", 0.1, null);
  assert.equal(cprIllust.isEmpirical, false);
  assert.ok(cprIllust.p0 <= cprIllust.pCalibrated && cprIllust.pCalibrated <= cprIllust.p1);
  assert.ok(cprIllust.pCalibrated > 0.9);
  assert.equal(cprIllust.passesFdr, true);

  // Deterministic checksum for exact Python <-> TypeScript parity check
  const labelSum = cal.labels.reduce((a, b) => a + b, 0);
  const lamFnr = conformalFnrThreshold(cal.scores, cal.labels, 0.1);
  const lamFdr = conformalFdrThreshold(cal.scores, cal.labels, 0.1, 0.1);
  const va82 = vennAbersPredict(cal.scores, cal.labels, 0.82);
  console.log(
    `   CPR tm_max checksum: pos=${labelSum}, lamFnr=${lamFnr.toFixed(6)}, lamFdr=${lamFdr.toFixed(6)}, pCal(0.82)=${va82.pCalibrated.toFixed(6)}`,
  );

  // CSV parser
  const csvText = ["score,label", "0.10,0", "0.20,0", "0.30,0", "0.70,1", "0.80,1", "0.90,1"].join("\n");
  const parsed = parseCalibrationCsv(csvText, "my_cal.csv");
  assert.equal(parsed.scores.length, 6);
  assert.ok(parsed.source.includes("empirical_csv"));
  const cprEmp = computeConformalLayer(seqSame, st, null, "tm_max", 0.1, parsed);
  assert.equal(cprEmp.isEmpirical, true);
  assert.throws(() => parseCalibrationCsv("a,b\n1,2\n", "bad.csv"));

  console.log("4. EBA, SW, EC hierarchy, thresholds & header parsers...");
  const cosSmall = new Float32Array([1, 0, 0, 0, 1, 0, 0, 0, 1]);
  const ebaSmall = computeEbaMatrix(cosSmall, 3, 3);
  assert.equal(localPlmAlignment(ebaSmall, 3, 3).pairs.length, 3);

  assert.equal(compareEcHierarchy(["3.4.21.4"], ["3.4.21.1"]).maxMatchLevel, 3);
  assert.equal(compareEcHierarchy(["1.1.1.27"], ["1.1.1.27"]).maxMatchLevel, 4);
  assert.equal(compareEcHierarchy([], ["3.4.21.4"]).maxMatchLevel, null);

  assert.equal(tierSeqIdentity(45), "high");
  assert.equal(tierSeqIdentity(25), "mid");
  assert.equal(tierSeqIdentity(12), "low");
  assert.equal(tierBlosum(5), "high");
  assert.equal(tierBlosum(1), "mid");
  assert.equal(tierBlosum(-2), "low");
  assert.equal(tierTmScore(0.72), "high");
  assert.equal(tierTmScore(0.35), "mid");
  assert.equal(tierTmScore(0.12), "low");
  assert.equal(tierStructProx(0.8), "high");
  assert.equal(tierStructProx(0.6), "mid");
  assert.equal(tierStructProx(0.3), "low");
  assert.equal(tierPlmEba(2.5), "high");
  assert.equal(tierPlmEba(1.4), "mid");
  assert.equal(tierPlmEba(0.2), "low");
  assert.equal(tierZeropCos(0.65), "high");
  assert.equal(tierZeropCos(0.32), "mid");
  assert.equal(tierZeropCos(0.05), "low");
  assert.equal(tierConformal(0.95, true, true), "high");
  assert.equal(tierConformal(0.62, false, true), "mid");
  assert.equal(tierConformal(0.12, false, false), "low");
  assert.equal(tierEcLevel(3), "high");
  assert.equal(tierEcLevel(1), "mid");
  assert.equal(tierEcLevel(0), "low");
  assert.equal(tierEcLevel(null), "neutral");

  const samplePdb = [
    "COMPND    MOL_ID: 1;",
    "COMPND   2 MOLECULE: BETA-LACTOGLOBULIN;",
    "COMPND   3 CHAIN: A, B;",
    "SOURCE    MOL_ID: 1;",
    "SOURCE   2 ORGANISM_SCIENTIFIC: BOS TAURUS;",
  ].join("\n");
  const pdbMeta = extractPdbMetadata(samplePdb, "A");
  assert.equal(pdbMeta.name, "BETA-LACTOGLOBULIN");
  assert.equal(pdbMeta.organism, "BOS TAURUS");

  const sampleCif = [
    "data_TEST",
    "loop_",
    "_entity.id",
    "_entity.type",
    "_entity.pdbx_description",
    "1 polymer 'Test hydrolase enzyme'",
    "loop_",
    "_entity_poly.entity_id",
    "_entity_poly.pdbx_strand_id",
    "1 A,B",
    "loop_",
    "_entity_src_nat.entity_id",
    "_entity_src_nat.pdbx_organism_scientific",
    "1 'Gallus gallus'",
    "loop_",
    "_atom_site.group_PDB",
  ].join("\n");
  const cifMeta = extractMmcifMetadata(sampleCif, "B");
  assert.equal(cifMeta.name, "Test hydrolase enzyme");
  assert.equal(cifMeta.organism, "Gallus gallus");

  console.log("ALL OFFLINE UNIT TESTS PASSED.");
}

runUnitTests();
