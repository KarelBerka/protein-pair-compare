import type {
  ActiveSiteStats,
  EcHierarchyResult,
  EnzymeLayerResult,
  ProteinData,
  StructureLayerResult,
  UniProtSiteAnnotation,
} from "./types";

function parseEcParts(ec: string): [string, string, string, string] {
  const parts = ec
    .trim()
    .split(".")
    .map((p) => p.trim() || "-");
  while (parts.length < 4) parts.push("-");
  return [parts[0], parts[1], parts[2], parts[3]];
}

export function compareEcHierarchy(ecA: string[], ecB: string[]): EcHierarchyResult {
  if (ecA.length === 0 || ecB.length === 0) {
    return {
      ecA: [...ecA],
      ecB: [...ecB],
      maxMatchLevel: null,
      bestPair: null,
      topClassCode: ecA[0] ? parseEcParts(ecA[0])[0] : null,
    };
  }

  let bestLevel = -1;
  let bestPair: [string, string] | null = null;
  for (const ea of ecA) {
    const pa = parseEcParts(ea);
    for (const eb of ecB) {
      const pb = parseEcParts(eb);
      let level = 0;
      for (let k = 0; k < 4; k++) {
        if (pa[k] !== "-" && pb[k] !== "-" && pa[k] === pb[k]) {
          level++;
        } else {
          break;
        }
      }
      if (level > bestLevel) {
        bestLevel = level;
        bestPair = [ea, eb];
      }
    }
  }

  return {
    ecA: [...ecA],
    ecB: [...ecB],
    maxMatchLevel: bestLevel,
    bestPair,
    topClassCode: bestPair ? parseEcParts(bestPair[0])[0] : null,
  };
}

export function expandSiteResnums(sites: UniProtSiteAnnotation[]): Set<number> {
  const out = new Set<number>();
  for (const s of sites) {
    for (let r = s.start; r <= s.end; r++) out.add(r);
  }
  return out;
}

export function computeEnzymeLayer(
  protA: ProteinData,
  protB: ProteinData,
  structRes: StructureLayerResult,
): EnzymeLayerResult {
  const ec = compareEcHierarchy(protA.ecNumbers ?? [], protB.ecNumbers ?? []);

  const rheaSetA = new Set<string>();
  for (const rxn of protA.reactions ?? []) {
    for (const rid of rxn.rheaIds) rheaSetA.add(rid);
  }
  const rheaSetB = new Set<string>();
  for (const rxn of protB.reactions ?? []) {
    for (const rid of rxn.rheaIds) rheaSetB.add(rid);
  }
  const rheaA = Array.from(rheaSetA).sort();
  const rheaB = Array.from(rheaSetB).sort();
  const sharedRhea = rheaA.filter((id) => rheaSetB.has(id));

  const activeSitesA = protA.activeSites ?? [];
  const activeSiteResnumsA = expandSiteResnums(activeSitesA);
  const activeSitesB = protB.activeSites ?? [];
  const activeSiteResnumsB = expandSiteResnums(activeSitesB);

  let activeSiteStats: ActiveSiteStats | null = null;
  if (activeSiteResnumsA.size > 0) {
    const actResnums: number[] = [];
    for (let i = 0; i < protA.resnums.length; i++) {
      const rn = protA.resnums[i];
      if (activeSiteResnumsA.has(rn)) actResnums.push(rn);
    }
    if (actResnums.length > 0) {
      const alignedAct = structRes.alignedPairs.filter(([i]) => activeSiteResnumsA.has(protA.resnums[i]));
      let rmsdA = Number.NaN;
      let conservedAa = 0;
      let conservedPct = 0;
      if (alignedAct.length > 0) {
        let sumSq = 0;
        for (const [i, j] of alignedAct) {
          const d = structRes.distMatrix[i * structRes.lb + j];
          sumSq += d * d;
          if (protA.seq[i] === protB.seq[j]) conservedAa++;
        }
        rmsdA = Math.sqrt(sumSq / alignedAct.length);
        conservedPct = (100.0 * conservedAa) / alignedAct.length;
      }
      activeSiteStats = {
        totalRes: actResnums.length,
        alignedRes: alignedAct.length,
        conservedAa,
        conservedPct,
        rmsdA,
        resnumsA: actResnums.sort((a, b) => a - b),
      };
    }
  }

  return {
    ec,
    rheaA,
    rheaB,
    sharedRhea,
    reactionsA: (protA.reactions ?? []).map((r) => r.name).filter(Boolean),
    reactionsB: (protB.reactions ?? []).map((r) => r.name).filter(Boolean),
    activeSitesA,
    activeSiteResnumsA,
    activeSitesB,
    activeSiteResnumsB,
    activeSiteStats,
  };
}
