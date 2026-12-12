import * as $3Dmol from "3dmol";
import type { MotifRow, ProteinData, StructureLayerResult } from "../bio/types";

function formatPdbResseq(rn: number): number {
  if (rn >= -999 && rn <= 9999) return rn;
  return ((rn - 1) % 9999) + 1;
}

function buildChainPdb(
  prot: ProteinData,
  chainChar: string,
  rotMatrix?: number[][],
  translation?: [number, number, number],
): string {
  const aa1To3: Record<string, string> = {
    A: "ALA", R: "ARG", N: "ASN", D: "ASP", C: "CYS",
    Q: "GLN", E: "GLU", G: "GLY", H: "HIS", I: "ILE",
    L: "LEU", K: "LYS", M: "MET", F: "PHE", P: "PRO",
    S: "SER", T: "THR", W: "TRP", Y: "TYR", V: "VAL",
  };

  const lines: string[] = [];
  let serial = 1;
  const r0 = rotMatrix?.[0];
  const r1 = rotMatrix?.[1];
  const r2 = rotMatrix?.[2];
  const tx = translation?.[0] ?? 0;
  const ty = translation?.[1] ?? 0;
  const tz = translation?.[2] ?? 0;

  for (let i = 0; i < prot.seq.length; i++) {
    const res3 = aa1To3[prot.seq[i]] ?? "UNK";
    const resseq = formatPdbResseq(prot.resnums[i]);
    const bb = prot.backboneAtoms[i];
    const atomNames: Array<"N" | "CA" | "C" | "O"> = ["N", "CA", "C", "O"];
    for (const atomName of atomNames) {
      const pt =
        bb?.[atomName] ??
        (atomName === "CA" ? [prot.coords[i * 3], prot.coords[i * 3 + 1], prot.coords[i * 3 + 2]] : undefined);
      if (!pt) continue;
      let x = pt[0];
      let y = pt[1];
      let z = pt[2];
      if (r0 && r1 && r2) {
        const nx = r0[0] * x + r0[1] * y + r0[2] * z + tx;
        const ny = r1[0] * x + r1[1] * y + r1[2] * z + ty;
        const nz = r2[0] * x + r2[1] * y + r2[2] * z + tz;
        x = nx;
        y = ny;
        z = nz;
      }
      const serStr = String(((serial - 1) % 99999) + 1).padStart(5, " ");
      const atomStr = atomName.padEnd(4, " ");
      const resStr = res3.padStart(3, " ");
      const rnStr = String(resseq).padStart(4, " ");
      const xs = x.toFixed(3).padStart(8, " ");
      const ys = y.toFixed(3).padStart(8, " ");
      const zs = z.toFixed(3).padStart(8, " ");
      lines.push(
        `ATOM  ${serStr} ${atomStr} ${resStr} ${chainChar}${rnStr}    ${xs}${ys}${zs}  1.00 50.00           ${atomName[0]}`,
      );
      serial++;
    }
  }
  lines.push("END");
  return lines.join("\n");
}

export interface Viewer3DController {
  applyHighlights: (opts: {
    showEpitopes: boolean;
    showActiveSites?: boolean;
    showMotif: boolean;
    activeMotif: MotifRow | null;
  }) => void;
  resetCamera: () => void;
  destroy: () => void;
}

export function createViewer3D(
  container: HTMLElement,
  protA: ProteinData,
  protB: ProteinData,
  structRes: StructureLayerResult,
  epitopeSetA: Set<number>,
  activeSiteSetA: Set<number> = new Set(),
): Viewer3DController {
  container.innerHTML = "";
  const viewer = $3Dmol.createViewer(container, {
    backgroundColor: "#f8fafc",
  });

  const pdbA = buildChainPdb(protA, "A", structRes.rotMatrix, structRes.translation);
  const pdbB = buildChainPdb(protB, "B");

  viewer.addModel(pdbA, "pdb");
  viewer.addModel(pdbB, "pdb");

  const applyHighlights = (opts: {
    showEpitopes: boolean;
    showActiveSites?: boolean;
    showMotif: boolean;
    activeMotif: MotifRow | null;
  }) => {
    viewer.setStyle({ model: 0 }, { cartoon: { color: "#2563eb", thickness: 0.45 } });
    viewer.setStyle({ model: 1 }, { cartoon: { color: "#94a3b8", opacity: 0.78, thickness: 0.45 } });

    if (opts.showEpitopes && epitopeSetA.size > 0) {
      const epiList = Array.from(epitopeSetA).map(formatPdbResseq);
      viewer.setStyle(
        { model: 0, resi: epiList },
        {
          cartoon: { color: "#dc2626", thickness: 0.72 },
          sphere: { color: "#dc2626", radius: 0.75 },
        },
      );
    }

    if (opts.showActiveSites && activeSiteSetA.size > 0) {
      const actList = Array.from(activeSiteSetA).map(formatPdbResseq);
      viewer.setStyle(
        { model: 0, resi: actList },
        {
          cartoon: { color: "#f59e0b", thickness: 0.8 },
          sphere: { color: "#f59e0b", radius: 0.95 },
        },
      );
    }

    if (opts.showMotif && opts.activeMotif) {
      const resiA = opts.activeMotif.resnumsA.map(formatPdbResseq);
      const resiB = opts.activeMotif.resnumsB.map(formatPdbResseq);
      viewer.setStyle(
        { model: 0, resi: resiA },
        {
          cartoon: { color: "#ea580c", thickness: 0.9 },
          sphere: { color: "#ea580c", radius: 0.92 },
        },
      );
      viewer.setStyle(
        { model: 1, resi: resiB },
        {
          cartoon: { color: "#be185d", thickness: 0.9 },
          sphere: { color: "#be185d", radius: 0.92 },
        },
      );
    }

    viewer.render();
  };

  applyHighlights({ showEpitopes: true, showMotif: true, activeMotif: null });
  viewer.zoomTo();
  viewer.render();

  return {
    applyHighlights,
    resetCamera: () => {
      viewer.zoomTo();
      viewer.render();
    },
    destroy: () => {
      viewer.clear();
      container.innerHTML = "";
    },
  };
}
