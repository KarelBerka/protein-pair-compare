export interface BackboneResidueAtoms {
  N?: [number, number, number];
  CA: [number, number, number];
  C?: [number, number, number];
  O?: [number, number, number];
}

export interface UniProtSiteAnnotation {
  start: number;
  end: number;
  description: string;
}

export interface UniProtReaction {
  name: string;
  ecNumber: string | null;
  rheaIds: string[];
}

export interface ProteinData {
  id: string;
  label: string;
  source: string;
  fullName: string;
  organism: string;
  chainId: string;
  seq: string;
  /** Flat Float64Array of length L * 3: [x0, y0, z0, x1, y1, z1, ...] */
  coords: Float64Array;
  resnums: Int32Array;
  plddt: Float64Array;
  backboneAtoms: BackboneResidueAtoms[];
  trimmedSignalLen: number;
  ecNumbers: string[];
  reactions: UniProtReaction[];
  activeSites: UniProtSiteAnnotation[];
  bindingSites: UniProtSiteAnnotation[];
}

export interface EcHierarchyResult {
  ecA: string[];
  ecB: string[];
  maxMatchLevel: number | null;
  bestPair: [string, string] | null;
  topClassCode: string | null;
}

export interface ActiveSiteStats {
  totalRes: number;
  alignedRes: number;
  conservedAa: number;
  conservedPct: number;
  rmsdA: number;
  resnumsA: number[];
}

export interface EnzymeLayerResult {
  ec: EcHierarchyResult;
  rheaA: string[];
  rheaB: string[];
  sharedRhea: string[];
  reactionsA: string[];
  reactionsB: string[];
  activeSitesA: UniProtSiteAnnotation[];
  activeSiteResnumsA: Set<number>;
  activeSitesB: UniProtSiteAnnotation[];
  activeSiteResnumsB: Set<number>;
  activeSiteStats: ActiveSiteStats | null;
}

export interface KmerHit {
  posA: number;
  posB: number;
  peptide: string;
}

export interface FaoWho80Result {
  max80aaIdentityPct: number;
  bestMatches: number;
  bestWindowStartA: number;
  faoWho80aaPositive: boolean;
}

export interface KmerResult {
  longestExactLen: number;
  longestExactSeq: string;
  longestPosA: number | null;
  longestPosB: number | null;
  exact6aaCount: number;
  exact8aaCount: number;
  exact6aaExamples: KmerHit[];
}

export interface SequenceLayerResult {
  globalScore: number;
  globalIdentityMinlenPct: number;
  globalIdentityAlnPct: number;
  globalSimilarityPct: number;
  localScore: number;
  localIdentityPct: number;
  localSimilarityPct: number;
  localSpanA: [number, number] | null;
  localSpanB: [number, number] | null;
  localPairs: Array<[number, number]>;
  /** Row-major Float32Array (L_A * L_B) */
  seqMatrix: Float32Array;
  la: number;
  lb: number;
  fao80: FaoWho80Result;
  kmers: KmerResult;
}

export interface EpitopeStats {
  epitopeTotalRes: number;
  epitopeAlignedRes: number;
  epitopeRmsdA: number;
  epitopeWithin3APct: number;
  epitopeWithin5APct: number;
  epitopeMeanNearestA: number;
}

export interface StructureLayerResult {
  tmNormA: number;
  tmNormB: number;
  tmMax: number;
  rmsdA: number;
  alignedLen: number;
  structSeqIdentityPct: number;
  alignedPairs: Array<[number, number]>;
  /** Flat Float64Array of length L_A * 3 */
  coordsASup: Float64Array;
  /** 3x3 row-major matrix applied as p_sup = p * rotMatrix^T? Stored so transformPoint(p) = [dot(r0,p)+t0, dot(r1,p)+t1, dot(r2,p)+t2] */
  rotMatrix: number[][];
  translation: [number, number, number];
  /** Row-major Float32Array (L_A * L_B) */
  distMatrix: Float32Array;
  /** Row-major Float32Array (L_A * L_B) */
  structSimMatrix: Float32Array;
  alignedDist1d: Float32Array;
  alignedPairB: Int32Array;
  nearestDist1d: Float32Array;
  alignedDist1dB: Float32Array;
  alignedPairA: Int32Array;
  nearestDist1dB: Float32Array;
  la: number;
  lb: number;
  epitopeStats: EpitopeStats | null;
}

export type EmbeddingKind = "last_hidden_state" | "logits_profile";

export interface PlmAlignmentResult {
  rawScore: number;
  normScore: number;
  pairs: Array<[number, number]>;
}

export interface MotifRow {
  rank: number;
  spanA: string;
  seqA: string;
  spanB: string;
  seqB: string;
  meanEbaZ: number;
  meanCos: number;
  seqIdentityPct: number;
  meanDistA: number;
  epitopeOverlap: string;
  resnumsA: number[];
  resnumsB: number[];
}

export interface PlmLayerResult {
  modelName: string;
  embeddingDim: number;
  embeddingKind: EmbeddingKind;
  backend: string;
  la: number;
  lb: number;
  globalCosine: number;
  /** Row-major Float32Array (la * lb) */
  cosMatrix: Float32Array;
  /** Row-major Float32Array (la * lb) */
  ebaMatrix: Float32Array;
  plmAln: PlmAlignmentResult;
  plmAlnLen: number;
  plmSpanA: [number, number] | null;
  plmSpanB: [number, number] | null;
  plmIdentPct: number;
  plmMeanCos: number;
  plmMeanEba: number;
  corrCosStruct: number;
  corrEbaStruct: number;
  motifs: MotifRow[];
}

export interface ZeropSvaLevel {
  pLow: number;
  pHigh: number;
  p: number;
}

export interface ZeropLayerResult {
  aaWeight: number;
  fwdScore: number;
  revScore: number;
  fwdMinusRev: number;
  lddt: number;
  tmPath: number;
  rmsdPathA: number;
  swrev3d: number;
  alnLen: number;
  alnIdentPct: number;
  meanCosAln: number;
  spanA: [number, number] | null;
  spanB: [number, number] | null;
  pairs: Array<[number, number]>;
  /** Row-major Float32Array (la * lb) of 55D ca_reflect cosine similarities */
  cosMatrix: Float32Array;
  la: number;
  lb: number;
  sva: {
    fam: ZeropSvaLevel;
    sfam: ZeropSvaLevel;
    fold: ZeropSvaLevel;
  };
  crcSfamThreshold: number;
  passesCrcSfam: boolean;
}

export type ConformalMetric = "tm_max" | "plm_mean_eba" | "seq_identity";

export interface ConformalCalibrationData {
  scores: number[];
  labels: number[];
  source: string;
}

export interface ConformalLayerResult {
  metric: ConformalMetric;
  score: number;
  calibrationSource: string;
  isEmpirical: boolean;
  nCal: number;
  p0: number;
  p1: number;
  pCalibrated: number;
  intervalWidth: number;
  pValue: number;
  alpha: number;
  lambdaFnr: number;
  lambdaFdr: number;
  passesFnr: boolean;
  passesFdr: boolean;
}

export interface PresetPair {
  id: string;
  shortLabel: string;
  badge: string;
  proteinAId: string;
  proteinAName: string;
  proteinBId: string;
  proteinBName: string;
  epitopesA: string;
  epitopeMode: boolean;
  enzymeMode: boolean;
  description: string;
}
