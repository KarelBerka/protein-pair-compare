/**
 * Cross-implementation parity benchmark: compares TypeScript web algorithms
 * (structure.ts, zerop.ts, conformal.ts) against Python reference outputs produced
 * by benchmarks/run_validation.py on the exact same CA PDB coordinates.
 *
 * Usage (from web/):
 *   npx tsx ../benchmarks/run_web_parity.ts --input ../benchmarks/out/python_results.json --out ../benchmarks/out
 */

import fs from "node:fs";
import path from "node:path";
import { computeConformalLayer } from "../web/src/bio/conformal";
import { computeSequenceLayer } from "../web/src/bio/sequence";
import { computeStructureLayer } from "../web/src/bio/structure";
import type { ProteinData } from "../web/src/bio/types";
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

function parseArg(flag: string, fallback: string): string {
  const idx = process.argv.indexOf(flag);
  return idx >= 0 && process.argv[idx + 1] ? process.argv[idx + 1] : fallback;
}

function main(): void {
  const inputPath = path.resolve(parseArg("--input", "benchmarks/out/python_results.json"));
  const outDir = path.resolve(parseArg("--out", path.dirname(inputPath)));
  fs.mkdirSync(outDir, { recursive: true });

  const pyPayload = JSON.parse(fs.readFileSync(inputPath, "utf-8")) as {
    version: string;
    results: Array<{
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
      pdb_a: string;
      pdb_b: string;
    }>;
  };

  const tmDiffs: number[] = [];
  const zpScoreDiffs: number[] = [];
  const zpLddtDiffs: number[] = [];
  const zpFoldDiffs: number[] = [];
  const cprDiffs: number[] = [];
  const rows: Array<Record<string, string | number>> = [];

  for (const r of pyPayload.results) {
    const paPath = path.resolve(r.pdb_a);
    const pbPath = path.resolve(r.pdb_b);
    const pa = parseSimpleCaPdb(paPath, r.protein_a);
    const pb = parseSimpleCaPdb(pbPath, r.protein_b);

    const seqRes = computeSequenceLayer(pa.seq, pb.seq);
    const stRes = computeStructureLayer(pa, pb);
    const zpRes = computeZeropLayer(pa, pb);
    // Parity check for CPR specifically uses Python's exact tm_max input score
    const cprOnPyTm = computeConformalLayer(
      seqRes,
      { ...stRes, tmMax: r.tm_max },
      null,
      "tm_max",
      0.1,
      null,
    );

    const dTm = stRes.tmMax - r.tm_max;
    const dZp = zpRes.swrev3d - r.zerop_swrev3d;
    const dLddt = zpRes.lddt - r.zerop_lddt;
    const dFold = zpRes.sva.fold.p - r.zerop_fold_p;
    const dCpr = cprOnPyTm.pCalibrated - r.cpr_p_calibrated;

    tmDiffs.push(dTm);
    zpScoreDiffs.push(dZp);
    zpLddtDiffs.push(dLddt);
    zpFoldDiffs.push(dFold);
    cprDiffs.push(dCpr);

    rows.push({
      id: r.id,
      category: r.category,
      py_tm: Number(r.tm_max.toFixed(4)),
      ts_tm: Number(stRes.tmMax.toFixed(4)),
      diff_tm: Number(dTm.toFixed(4)),
      py_zp_swrev3d: Number(r.zerop_swrev3d.toFixed(2)),
      ts_zp_swrev3d: Number(zpRes.swrev3d.toFixed(2)),
      py_cpr_p: Number(r.cpr_p_calibrated.toFixed(6)),
      ts_cpr_p: Number(cprOnPyTm.pCalibrated.toFixed(6)),
      diff_cpr_p: Number(dCpr.toFixed(6)),
    });
  }

  const summary = {
    version: pyPayload.version,
    nPairs: rows.length,
    tmMax: stats(tmDiffs),
    zeropSwrev3d: stats(zpScoreDiffs),
    zeropLddt: stats(zpLddtDiffs),
    zeropFoldProb: stats(zpFoldDiffs),
    conformalPCalibrated: stats(cprDiffs),
    rows,
  };

  fs.writeFileSync(path.join(outDir, "parity_summary.json"), JSON.stringify(summary, null, 2), "utf-8");

  const mdLines = [
    `# Python vs. TypeScript Parity Report (${pyPayload.version})`,
    "",
    `Pairs evaluated: **${rows.length}**`,
    "",
    "| Metric | MAE | Max Abs Diff |",
    "| :--- | :---: | :---: |",
    `| TM-score (\`ts\` vs \`tmtools\`) | ${summary.tmMax.mae.toFixed(4)} | ${summary.tmMax.maxAbs.toFixed(4)} |`,
    `| 0p \`swrev3d\` | ${summary.zeropSwrev3d.mae.toFixed(2)} | ${summary.zeropSwrev3d.maxAbs.toFixed(2)} |`,
    `| 0p Cα \`LDDT\` | ${summary.zeropLddt.mae.toFixed(4)} | ${summary.zeropLddt.maxAbs.toFixed(4)} |`,
    `| 0p \`P(Fold)\` (73-knot vs full CSV) | ${summary.zeropFoldProb.mae.toFixed(4)} | ${summary.zeropFoldProb.maxAbs.toFixed(4)} |`,
    `| CPR \`p_calibrated\` (given identical TM) | ${summary.conformalPCalibrated.mae.toExponential(2)} | ${summary.conformalPCalibrated.maxAbs.toExponential(2)} |`,
    "",
    "| Pair ID | Category | Py TM | TS TM | ΔTM | Py CPR P | TS CPR P |",
    "| :--- | :--- | :---: | :---: | :---: | :---: | :---: |",
    ...rows.map(
      (r) =>
        `| \`${r.id}\` | ${r.category} | ${r.py_tm} | ${r.ts_tm} | ${r.diff_tm} | ${r.py_cpr_p} | ${r.ts_cpr_p} |`,
    ),
    "",
  ];
  const mdPath = path.join(outDir, "parity_report.md");
  fs.writeFileSync(mdPath, mdLines.join("\n"), "utf-8");
  console.log(mdLines.join("\n"));
}

main();
