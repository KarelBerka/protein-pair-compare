/**
 * Semantic threshold color mapping for every pairwise protein similarity metric.
 *
 * Colors reflect biologically meaningful similarity boundaries:
 * - high    (#059669, emerald): strong similarity / same fold / conserved / passes threshold
 * - mid     (#d97706, amber):   moderate / twilight-zone / candidate / partial overlap
 * - low     (#dc2626, red):     divergent / random / below threshold
 * - neutral (#64748b, slate):   unannotated / not computed / N/A
 */

export type ThresholdTier = "high" | "mid" | "low" | "neutral";

export const TIER_HEX: Record<ThresholdTier, string> = {
  high: "#059669",
  mid: "#d97706",
  low: "#dc2626",
  neutral: "#64748b",
};

export const TIER_BAND_BG: Record<Exclude<ThresholdTier, "neutral">, string> = {
  high: "rgba(16, 185, 129, 0.11)",
  mid: "rgba(245, 158, 11, 0.12)",
  low: "rgba(239, 68, 68, 0.08)",
};

export function tierSeqIdentity(pct: number): ThresholdTier {
  if (!Number.isFinite(pct)) return "neutral";
  if (pct >= 35.0) return "high";
  if (pct >= 20.0) return "mid";
  return "low";
}

export function tierFao80(pct: number): ThresholdTier {
  if (!Number.isFinite(pct)) return "neutral";
  if (pct >= 35.0) return "high";
  if (pct >= 25.0) return "mid";
  return "low";
}

export function tierBlosum(score: number): ThresholdTier {
  if (!Number.isFinite(score)) return "neutral";
  if (score >= 4.0) return "high";
  if (score >= 0.0) return "mid";
  return "low";
}

export function tierTmScore(tm: number): ThresholdTier {
  if (!Number.isFinite(tm)) return "neutral";
  if (tm >= 0.5) return "high";
  if (tm >= 0.17) return "mid";
  return "low";
}

export function tierRmsdGlobal(rmsd: number): ThresholdTier {
  if (!Number.isFinite(rmsd)) return "neutral";
  if (rmsd <= 2.5) return "high";
  if (rmsd <= 4.5) return "mid";
  return "low";
}

export function tierRmsdEpitope(rmsd: number): ThresholdTier {
  if (!Number.isFinite(rmsd)) return "neutral";
  if (rmsd <= 3.0) return "high";
  if (rmsd <= 5.0) return "mid";
  return "low";
}

export function tierRmsdActiveSite(rmsd: number): ThresholdTier {
  if (!Number.isFinite(rmsd)) return "neutral";
  if (rmsd <= 1.5) return "high";
  if (rmsd <= 3.0) return "mid";
  return "low";
}

export function tierStructProx(prox: number): ThresholdTier {
  if (!Number.isFinite(prox)) return "neutral";
  // prox = 1 / (1 + (d/5)^2): d <= 3 A => >= 0.735; d <= 5 A => >= 0.50
  if (prox >= 0.735) return "high";
  if (prox >= 0.5) return "mid";
  return "low";
}

export function tierDist3d(distA: number): ThresholdTier {
  if (!Number.isFinite(distA)) return "neutral";
  if (distA <= 3.0) return "high";
  if (distA <= 5.0) return "mid";
  return "low";
}

export function tierZeropCos(cos: number): ThresholdTier {
  if (!Number.isFinite(cos)) return "neutral";
  if (cos >= 0.5) return "high";
  if (cos >= 0.2) return "mid";
  return "low";
}

export function tierZeropFoldProb(p: number): ThresholdTier {
  if (!Number.isFinite(p)) return "neutral";
  if (p >= 0.8) return "high";
  if (p >= 0.5) return "mid";
  return "low";
}

export function tierConformal(pCal: number, passesFdr: boolean, passesFnr: boolean): ThresholdTier {
  if (!Number.isFinite(pCal)) return "neutral";
  if (passesFdr || pCal >= 0.8) return "high";
  if (passesFnr || pCal >= 0.5) return "mid";
  return "low";
}

export function tierPlmEba(ebaZ: number): ThresholdTier {
  if (!Number.isFinite(ebaZ)) return "neutral";
  if (ebaZ >= 2.0) return "high";
  if (ebaZ >= 1.0) return "mid";
  return "low";
}

export function tierPlmCos(cos: number): ThresholdTier {
  if (!Number.isFinite(cos)) return "neutral";
  if (cos >= 0.85) return "high";
  if (cos >= 0.65) return "mid";
  return "low";
}

export function tierCorrR(r: number): ThresholdTier {
  if (!Number.isFinite(r)) return "neutral";
  if (r >= 0.5) return "high";
  if (r >= 0.25) return "mid";
  return "low";
}

export function tierEcLevel(level: number | null): ThresholdTier {
  if (level === null) return "neutral";
  if (level >= 3) return "high";
  if (level >= 1) return "mid";
  return "low";
}
