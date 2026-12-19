import type { BackboneResidueAtoms, ProteinData, UniProtReaction, UniProtSiteAnnotation } from "./types";

const PROTEIN_LETTERS_3TO1_EXTENDED: Record<string, string> = {
  ALA: "A", ARG: "R", ASN: "N", ASP: "D", CYS: "C",
  GLN: "Q", GLU: "E", GLY: "G", HIS: "H", ILE: "I",
  LEU: "L", LYS: "K", MET: "M", PHE: "F", PRO: "P",
  SER: "S", THR: "T", TRP: "W", TYR: "Y", VAL: "V",
  SEC: "U", PYL: "O", MSE: "M", ASX: "B", GLX: "Z",
  XAA: "X", UNK: "X",
  // Common modified residues mapped to canonical parent
  SEP: "S", TPO: "T", PTR: "Y", HYP: "P", CSO: "C",
  CSD: "C", CME: "C", OCS: "C", MLY: "K", ALY: "K",
  KCX: "K", HIC: "H", NEP: "H", FME: "M",
};

function threeToOne(resname: string): string {
  const clean = resname.trim().toUpperCase();
  const mapped = PROTEIN_LETTERS_3TO1_EXTENDED[clean];
  return mapped && mapped.length === 1 ? mapped : "X";
}

function isExtendedProteinResname(resname: string): boolean {
  return resname.trim().toUpperCase() in PROTEIN_LETTERS_3TO1_EXTENDED;
}

interface ParsedResidue {
  chain: string;
  resnum: number;
  insCode: string;
  resname: string;
  isHet: boolean;
  atoms: Partial<Record<"N" | "CA" | "C" | "O", [number, number, number]>>;
  caBfactor: number;
}

function finalizeChainResidues(chainId: string, residues: ParsedResidue[]): Omit<
  ProteinData,
  | "id"
  | "label"
  | "source"
  | "fullName"
  | "organism"
  | "trimmedSignalLen"
  | "ecNumbers"
  | "reactions"
  | "activeSites"
  | "bindingSites"
> {
  const valid = residues.filter((r) => {
    if (!r.atoms.CA) return false;
    if (!r.isHet) return true;
    return isExtendedProteinResname(r.resname);
  });

  if (valid.length === 0) {
    throw new Error(`Řetězec '${chainId}' neobsahuje žádná proteinová rezidua s atomem CA.`);
  }

  const len = valid.length;
  let seq = "";
  const coords = new Float64Array(len * 3);
  const resnums = new Int32Array(len);
  const plddt = new Float64Array(len);
  const backboneAtoms: BackboneResidueAtoms[] = new Array(len);

  for (let i = 0; i < len; i++) {
    const r = valid[i];
    seq += threeToOne(r.resname);
    const ca = r.atoms.CA!;
    coords[i * 3] = ca[0];
    coords[i * 3 + 1] = ca[1];
    coords[i * 3 + 2] = ca[2];
    resnums[i] = r.resnum;
    plddt[i] = r.caBfactor;
    backboneAtoms[i] = {
      N: r.atoms.N,
      CA: ca,
      C: r.atoms.C,
      O: r.atoms.O,
    };
  }

  return { chainId, seq, coords, resnums, plddt, backboneAtoms };
}

export function parsePdbText(text: string, targetChainId?: string) {
  const chainsOrder: string[] = [];
  const chainMap = new Map<string, ParsedResidue[]>();
  const resLookup = new Map<string, ParsedResidue>();

  const lines = text.split(/\r?\n/);
  for (const line of lines) {
    if (line.startsWith("ENDMDL") && chainsOrder.length > 0) break;
    const rec = line.slice(0, 6).trim();
    if (rec !== "ATOM" && rec !== "HETATM") continue;

    const atomName = line.slice(12, 16).trim();
    if (atomName !== "N" && atomName !== "CA" && atomName !== "C" && atomName !== "O") continue;

    const altLoc = line[16] ?? " ";
    if (altLoc !== " " && altLoc !== "A") continue;

    const resname = line.slice(17, 20).trim();
    const chain = (line[21] ?? "A").trim() || "A";
    const resnum = parseInt(line.slice(22, 26).trim(), 10);
    if (Number.isNaN(resnum)) continue;
    const insCode = (line[26] ?? " ").trim();

    const x = parseFloat(line.slice(30, 38));
    const y = parseFloat(line.slice(38, 46));
    const z = parseFloat(line.slice(46, 54));
    if (Number.isNaN(x) || Number.isNaN(y) || Number.isNaN(z)) continue;
    const bfac = parseFloat(line.slice(60, 66));

    const resKey = `${chain}:${resnum}:${insCode}:${resname}`;
    let res = resLookup.get(resKey);
    if (!res) {
      res = {
        chain,
        resnum,
        insCode,
        resname,
        isHet: rec === "HETATM",
        atoms: {},
        caBfactor: Number.isNaN(bfac) ? 50 : bfac,
      };
      resLookup.set(resKey, res);
      if (!chainMap.has(chain)) {
        chainMap.set(chain, []);
        chainsOrder.push(chain);
      }
      chainMap.get(chain)!.push(res);
    }

    if (!res.atoms[atomName]) {
      res.atoms[atomName] = [x, y, z];
      if (atomName === "CA" && !Number.isNaN(bfac)) {
        res.caBfactor = bfac;
      }
    }
  }

  let chosenChain = targetChainId?.trim();
  if (chosenChain) {
    if (!chainMap.has(chosenChain)) {
      throw new Error(`Řetězec '${chosenChain}' nebyl nalezen. Dostupné řetězce: ${chainsOrder.join(", ")}`);
    }
  } else {
    chosenChain = chainsOrder.find((c) =>
      chainMap.get(c)!.some((r) => r.atoms.CA && (!r.isHet || isExtendedProteinResname(r.resname))),
    );
  }

  if (!chosenChain) {
    throw new Error("V PDB souboru nebyl nalezen žádný peptidový řetězec s atomy CA.");
  }

  return finalizeChainResidues(chosenChain, chainMap.get(chosenChain)!);
}

function tokenizeCifLine(line: string): string[] {
  const tokens: string[] = [];
  let i = 0;
  const n = line.length;
  while (i < n) {
    while (i < n && (line[i] === " " || line[i] === "\t")) i++;
    if (i >= n) break;
    const ch = line[i];
    if (ch === "#") break;
    if (ch === "'" || ch === '"') {
      const quote = ch;
      i++;
      const start = i;
      while (i < n && !(line[i] === quote && (i + 1 >= n || line[i + 1] === " " || line[i + 1] === "\t"))) {
        i++;
      }
      tokens.push(line.slice(start, i));
      if (i < n && line[i] === quote) i++;
    } else {
      const start = i;
      while (i < n && line[i] !== " " && line[i] !== "\t") i++;
      tokens.push(line.slice(start, i));
    }
  }
  return tokens;
}

export function parseMmcifText(text: string, targetChainId?: string) {
  const lines = text.split(/\r?\n/);
  const columns: string[] = [];
  let inAtomLoop = false;
  let readingColumns = false;

  const chainsOrder: string[] = [];
  const chainMap = new Map<string, ParsedResidue[]>();
  const resLookup = new Map<string, ParsedResidue>();

  let firstModelId: string | null = null;
  let colMap: {
    group: number;
    atom: number;
    alt: number;
    comp: number;
    authAsym: number;
    labelAsym: number;
    authSeq: number;
    labelSeq: number;
    ins: number;
    x: number;
    y: number;
    z: number;
    b: number;
    model: number;
  } | null = null;

  for (let li = 0; li < lines.length; li++) {
    const trimmed = lines[li].trim();
    if (!trimmed || trimmed.startsWith("#")) continue;

    if (trimmed === "loop_") {
      inAtomLoop = false;
      readingColumns = true;
      columns.length = 0;
      colMap = null;
      continue;
    }

    if (readingColumns) {
      if (trimmed.startsWith("_atom_site.")) {
        columns.push(trimmed.slice("_atom_site.".length));
        inAtomLoop = true;
        continue;
      } else if (trimmed.startsWith("_")) {
        readingColumns = false;
        inAtomLoop = false;
        continue;
      } else {
        readingColumns = false;
      }
    }

    if (!inAtomLoop) continue;

    if (trimmed.startsWith("_") || trimmed.startsWith("loop_") || trimmed.startsWith("data_")) {
      break;
    }

    if (!colMap) {
      colMap = {
        group: columns.indexOf("group_PDB"),
        atom: columns.indexOf("label_atom_id"),
        alt: columns.indexOf("label_alt_id"),
        comp: columns.indexOf("label_comp_id"),
        authAsym: columns.indexOf("auth_asym_id"),
        labelAsym: columns.indexOf("label_asym_id"),
        authSeq: columns.indexOf("auth_seq_id"),
        labelSeq: columns.indexOf("label_seq_id"),
        ins: columns.indexOf("pdbx_PDB_ins_code"),
        x: columns.indexOf("Cartn_x"),
        y: columns.indexOf("Cartn_y"),
        z: columns.indexOf("Cartn_z"),
        b: columns.indexOf("B_iso_or_equiv"),
        model: columns.indexOf("pdbx_PDB_model_num"),
      };
    }

    const row = tokenizeCifLine(trimmed);
    if (row.length < columns.length) continue;

    const {
      group: idxGroup,
      atom: idxAtom,
      alt: idxAlt,
      comp: idxComp,
      authAsym: idxAuthAsym,
      labelAsym: idxLabelAsym,
      authSeq: idxAuthSeq,
      labelSeq: idxLabelSeq,
      ins: idxIns,
      x: idxX,
      y: idxY,
      z: idxZ,
      b: idxB,
      model: idxModel,
    } = colMap;

    if (idxModel >= 0) {
      const m = row[idxModel];
      if (firstModelId === null) firstModelId = m;
      else if (m !== firstModelId) break;
    }

    const rec = idxGroup >= 0 ? row[idxGroup] : "ATOM";
    if (rec !== "ATOM" && rec !== "HETATM") continue;

    const atomName = idxAtom >= 0 ? row[idxAtom] : "";
    if (atomName !== "N" && atomName !== "CA" && atomName !== "C" && atomName !== "O") continue;

    const alt = idxAlt >= 0 ? row[idxAlt] : ".";
    if (alt !== "." && alt !== "?" && alt !== "A") continue;

    const resname = idxComp >= 0 ? row[idxComp] : "UNK";
    const chain = (idxAuthAsym >= 0 && row[idxAuthAsym] !== "." && row[idxAuthAsym] !== "?")
      ? row[idxAuthAsym]
      : (idxLabelAsym >= 0 ? row[idxLabelAsym] : "A");

    const rawSeq = (idxAuthSeq >= 0 && row[idxAuthSeq] !== "." && row[idxAuthSeq] !== "?")
      ? row[idxAuthSeq]
      : (idxLabelSeq >= 0 ? row[idxLabelSeq] : "0");
    const resnum = parseInt(rawSeq, 10);
    if (Number.isNaN(resnum)) continue;

    const insCode = idxIns >= 0 && row[idxIns] !== "?" && row[idxIns] !== "." ? row[idxIns] : "";
    const x = parseFloat(row[idxX]);
    const y = parseFloat(row[idxY]);
    const z = parseFloat(row[idxZ]);
    if (Number.isNaN(x) || Number.isNaN(y) || Number.isNaN(z)) continue;
    const bfac = idxB >= 0 ? parseFloat(row[idxB]) : 50;

    const resKey = `${chain}:${resnum}:${insCode}:${resname}`;
    let res = resLookup.get(resKey);
    if (!res) {
      res = {
        chain,
        resnum,
        insCode,
        resname,
        isHet: rec === "HETATM",
        atoms: {},
        caBfactor: Number.isNaN(bfac) ? 50 : bfac,
      };
      resLookup.set(resKey, res);
      if (!chainMap.has(chain)) {
        chainMap.set(chain, []);
        chainsOrder.push(chain);
      }
      chainMap.get(chain)!.push(res);
    }

    if (!res.atoms[atomName]) {
      res.atoms[atomName] = [x, y, z];
      if (atomName === "CA" && !Number.isNaN(bfac)) {
        res.caBfactor = bfac;
      }
    }
  }

  let chosenChain = targetChainId?.trim();
  if (chosenChain) {
    if (!chainMap.has(chosenChain)) {
      throw new Error(`Řetězec '${chosenChain}' nebyl nalezen. Dostupné řetězce: ${chainsOrder.join(", ")}`);
    }
  } else {
    chosenChain = chainsOrder.find((c) =>
      chainMap.get(c)!.some((r) => r.atoms.CA && (!r.isHet || isExtendedProteinResname(r.resname))),
    );
  }

  if (!chosenChain) {
    throw new Error("V mmCIF souboru nebyl nalezen žádný peptidový řetězec s atomy CA.");
  }

  return finalizeChainResidues(chosenChain, chainMap.get(chosenChain)!);
}

interface UniprotMeta {
  fullName: string;
  organism: string;
  precursorLen: number | null;
  signalEnd: number | null;
  pdbIds: string[];
  ecNumbers: string[];
  reactions: UniProtReaction[];
  activeSites: UniProtSiteAnnotation[];
  bindingSites: UniProtSiteAnnotation[];
}

export async function fetchUniprotMetadata(uniprotId: string): Promise<UniprotMeta> {
  const resp = await fetch(`https://rest.uniprot.org/uniprotkb/${encodeURIComponent(uniprotId)}.json`);
  if (!resp.ok) {
    throw new Error(`UniProt API vrátilo chybu HTTP ${resp.status} pro ${uniprotId}.`);
  }
  const data = await resp.json();
  const pd = data.proteinDescription ?? {};
  const recName =
    pd.recommendedName?.fullName?.value ||
    pd.submissionNames?.[0]?.fullName?.value ||
    uniprotId;
  const organism = data.organism?.scientificName ?? "Neznámý organismus";
  const precursorLen = typeof data.sequence?.length === "number" ? data.sequence.length : null;

  let signalEnd: number | null = null;
  const activeSites: UniProtSiteAnnotation[] = [];
  const bindingSites: UniProtSiteAnnotation[] = [];

  for (const feat of data.features ?? []) {
    const ftype = feat.type;
    const sVal = feat.location?.start?.value;
    const eVal = feat.location?.end?.value;
    if (ftype === "Signal" && signalEnd === null && typeof eVal === "number") {
      signalEnd = eVal;
    } else if (ftype === "Active site" && typeof sVal === "number") {
      activeSites.push({
        start: sVal,
        end: typeof eVal === "number" ? eVal : sVal,
        description: feat.description || "Active site",
      });
    } else if (ftype === "Binding site" && typeof sVal === "number") {
      bindingSites.push({
        start: sVal,
        end: typeof eVal === "number" ? eVal : sVal,
        description: feat.ligand?.name || feat.description || "Binding site",
      });
    }
  }

  const ecNumbers: string[] = [];
  for (const ecObj of pd.recommendedName?.ecNumbers ?? []) {
    if (ecObj?.value && !ecNumbers.includes(ecObj.value)) {
      ecNumbers.push(ecObj.value);
    }
  }

  const reactions: UniProtReaction[] = [];
  for (const comment of data.comments ?? []) {
    if (comment.commentType === "CATALYTIC ACTIVITY" && comment.reaction) {
      const rxn = comment.reaction;
      const ecNum: string | null = typeof rxn.ecNumber === "string" ? rxn.ecNumber : null;
      if (ecNum && !ecNumbers.includes(ecNum)) {
        ecNumbers.push(ecNum);
      }
      const rheaIds: string[] = [];
      for (const ref of rxn.reactionCrossReferences ?? []) {
        if (ref.database === "Rhea" && ref.id) rheaIds.push(String(ref.id));
      }
      reactions.push({
        name: typeof rxn.name === "string" ? rxn.name : "",
        ecNumber: ecNum,
        rheaIds,
      });
    }
  }

  const pdbIds: string[] = [];
  for (const ref of data.uniProtKBCrossReferences ?? []) {
    if (ref.database === "PDB" && ref.id) pdbIds.push(ref.id);
  }

  return {
    fullName: recName,
    organism,
    precursorLen,
    signalEnd,
    pdbIds,
    ecNumbers,
    reactions,
    activeSites,
    bindingSites,
  };
}

async function fetchAlphafoldStructureText(uniprotId: string): Promise<{ text: string; isCif: boolean }> {
  let apiError: unknown = null;
  try {
    const apiResp = await fetch(`https://alphafold.ebi.ac.uk/api/prediction/${encodeURIComponent(uniprotId)}`, {
      headers: { Accept: "application/json" },
    });
    if (!apiResp.ok) {
      throw new Error(`AlphaFold API vrátilo HTTP ${apiResp.status} pro ${uniprotId}.`);
    }
    const entries = await apiResp.json();
    if (!Array.isArray(entries) || entries.length === 0) {
      throw new Error(`AlphaFold DB neobsahuje záznam pro ${uniprotId}.`);
    }
    const entry = entries[0];
    const structUrl: string | undefined = entry.cifUrl || entry.pdbUrl;
    if (!structUrl) {
      throw new Error(`AlphaFold záznam pro ${uniprotId} neobsahuje PDB ani mmCIF URL.`);
    }
    const sResp = await fetch(structUrl);
    if (!sResp.ok) {
      throw new Error(`Stažení AlphaFold struktury selhalo (HTTP ${sResp.status}).`);
    }
    return { text: await sResp.text(), isCif: structUrl.toLowerCase().endsWith(".cif") };
  } catch (err) {
    apiError = err;
  }

  // Fallback to direct AlphaFold static CDN files if /api/prediction is rate-limited/403
  for (const version of ["v6", "v4"]) {
    const cdnUrl = `https://alphafold.ebi.ac.uk/files/AF-${encodeURIComponent(uniprotId)}-F1-model_${version}.cif`;
    const cdnResp = await fetch(cdnUrl);
    if (cdnResp.ok) {
      return { text: await cdnResp.text(), isCif: true };
    }
  }

  throw apiError instanceof Error ? apiError : new Error(String(apiError));
}

async function fetchRcsbStructureText(pdbId: string): Promise<{ text: string; isCif: boolean }> {
  const pdbCode = pdbId.toUpperCase();
  const resp = await fetch(`https://files.rcsb.org/download/${encodeURIComponent(pdbCode)}.cif`);
  if (!resp.ok) {
    throw new Error(`RCSB PDB vrátilo HTTP ${resp.status} pro ${pdbCode}.`);
  }
  return { text: await resp.text(), isCif: true };
}

const PROTEIN_CACHE = new Map<string, ProteinData>();

export interface StructureHeaderMetadata {
  name: string | null;
  organism: string | null;
}

function cleanHeaderValue(val: string | undefined | null): string | null {
  if (!val) return null;
  const trimmed = val.replace(/\s+/g, " ").trim().replace(/;$/, "").trim();
  if (!trimmed || trimmed === "?" || trimmed === ".") return null;
  return trimmed;
}

function parseCifRecords(text: string): {
  kv: Record<string, string>;
  loops: Map<string, { columns: string[]; rows: string[][] }>;
} {
  const kv: Record<string, string> = {};
  const loops = new Map<string, { columns: string[]; rows: string[][] }>();
  const lines = text.split(/\r?\n/);

  const readMultiline = (startIdx: number): { value: string; nextIdx: number } => {
    const first = lines[startIdx].slice(1);
    const parts: string[] = [first];
    let idx = startIdx + 1;
    while (idx < lines.length && !lines[idx].startsWith(";")) {
      parts.push(lines[idx]);
      idx++;
    }
    return { value: parts.join(" ").trim(), nextIdx: idx };
  };

  const targetCategories = new Set([
    "_entity.",
    "_entity_poly.",
    "_entity_src_gen.",
    "_entity_src_nat.",
    "_struct.",
    "_ma_target_ref_db_details.",
  ]);

  const isTargetTag = (tag: string): boolean => {
    for (const cat of targetCategories) {
      if (tag.startsWith(cat)) return true;
    }
    return false;
  };

  let i = 0;
  while (i < lines.length) {
    const trimmed = lines[i].trim();
    if (!trimmed || trimmed.startsWith("#")) {
      i++;
      continue;
    }
    if (trimmed === "loop_") {
      const cols: string[] = [];
      i++;
      while (i < lines.length && lines[i].trim().startsWith("_")) {
        cols.push(lines[i].trim());
        i++;
      }
      if (cols.length === 0) continue;
      if (cols[0].startsWith("_atom_site.")) {
        break;
      }
      const keep = cols.some(isTargetTag);
      const tokens: string[] = [];
      while (i < lines.length) {
        const raw = lines[i];
        const t = raw.trim();
        if (!t || t.startsWith("#")) {
          i++;
          continue;
        }
        if (t.startsWith("_") || t === "loop_" || t.startsWith("data_") || t.startsWith("save_")) {
          break;
        }
        if (raw.startsWith(";")) {
          const ml = readMultiline(i);
          if (keep) tokens.push(ml.value);
          i = ml.nextIdx + 1;
          continue;
        }
        if (keep) {
          tokens.push(...tokenizeCifLine(t));
        }
        i++;
      }
      if (keep) {
        const rows: string[][] = [];
        for (let off = 0; off + cols.length <= tokens.length; off += cols.length) {
          rows.push(tokens.slice(off, off + cols.length));
        }
        const cat = cols[0].slice(0, cols[0].indexOf(".") + 1);
        loops.set(cat, { columns: cols, rows });
      }
      continue;
    }

    if (trimmed.startsWith("_")) {
      if (trimmed.startsWith("_atom_site.")) break;
      const wsIdx = trimmed.search(/\s/);
      if (wsIdx === -1) {
        const tag = trimmed;
        if (i + 1 < lines.length && lines[i + 1].startsWith(";")) {
          const ml = readMultiline(i + 1);
          if (isTargetTag(tag)) kv[tag] = ml.value;
          i = ml.nextIdx + 1;
          continue;
        }
        if (i + 1 < lines.length) {
          const nextLine = lines[i + 1].trim();
          if (nextLine && !nextLine.startsWith("_") && nextLine !== "loop_") {
            const toks = tokenizeCifLine(nextLine);
            if (isTargetTag(tag) && toks.length > 0) kv[tag] = toks[0];
            i += 2;
            continue;
          }
        }
      } else {
        const tag = trimmed.slice(0, wsIdx);
        if (isTargetTag(tag)) {
          const rest = trimmed.slice(wsIdx).trim();
          const toks = tokenizeCifLine(rest);
          if (toks.length > 0) kv[tag] = toks[0];
        }
      }
    }
    i++;
  }

  return { kv, loops };
}

function getLoopRows(
  parsed: ReturnType<typeof parseCifRecords>,
  category: string,
): Array<Record<string, string>> {
  const loop = parsed.loops.get(category);
  if (loop) {
    return loop.rows.map((r) => {
      const obj: Record<string, string> = {};
      loop.columns.forEach((c, idx) => {
        obj[c] = r[idx] ?? "";
      });
      return obj;
    });
  }
  const single: Record<string, string> = {};
  let found = false;
  for (const [k, v] of Object.entries(parsed.kv)) {
    if (k.startsWith(category)) {
      single[k] = v;
      found = true;
    }
  }
  return found ? [single] : [];
}

export function extractMmcifMetadata(text: string, chainId?: string): StructureHeaderMetadata {
  const parsed = parseCifRecords(text);
  const polyRows = getLoopRows(parsed, "_entity_poly.");
  const entityRows = getLoopRows(parsed, "_entity.");
  const srcGenRows = getLoopRows(parsed, "_entity_src_gen.");
  const srcNatRows = getLoopRows(parsed, "_entity_src_nat.");
  const targetRefRows = getLoopRows(parsed, "_ma_target_ref_db_details.");

  const wantChain = chainId?.trim().toUpperCase();
  let targetEntityId: string | null = null;

  if (wantChain) {
    for (const row of polyRows) {
      const strands = (row["_entity_poly.pdbx_strand_id"] ?? "")
        .split(",")
        .map((s) => s.trim().toUpperCase())
        .filter(Boolean);
      if (strands.includes(wantChain)) {
        targetEntityId = cleanHeaderValue(row["_entity_poly.entity_id"]);
        break;
      }
    }
  }

  if (!targetEntityId && polyRows.length > 0) {
    targetEntityId = cleanHeaderValue(polyRows[0]["_entity_poly.entity_id"]);
  }

  let name: string | null = null;
  if (targetEntityId) {
    const match = entityRows.find((r) => cleanHeaderValue(r["_entity.id"]) === targetEntityId);
    name = cleanHeaderValue(match?.["_entity.pdbx_description"]);
  }
  if (!name) {
    const firstPoly = entityRows.find((r) => cleanHeaderValue(r["_entity.type"])?.toLowerCase() === "polymer");
    name = cleanHeaderValue(firstPoly?.["_entity.pdbx_description"]);
  }
  if (!name) {
    name = cleanHeaderValue(parsed.kv["_struct.title"]);
  }

  let organism: string | null = null;
  const pickOrgFromRows = (rows: Array<Record<string, string>>, idKey: string, orgKey: string): string | null => {
    if (targetEntityId) {
      const match = rows.find((r) => cleanHeaderValue(r[idKey]) === targetEntityId);
      const val = cleanHeaderValue(match?.[orgKey]);
      if (val) return val;
    }
    for (const r of rows) {
      const val = cleanHeaderValue(r[orgKey]);
      if (val) return val;
    }
    return null;
  };

  organism =
    pickOrgFromRows(srcGenRows, "_entity_src_gen.entity_id", "_entity_src_gen.pdbx_gene_src_scientific_name") ??
    pickOrgFromRows(srcNatRows, "_entity_src_nat.entity_id", "_entity_src_nat.pdbx_organism_scientific") ??
    pickOrgFromRows(targetRefRows, "_ma_target_ref_db_details.target_entity_id", "_ma_target_ref_db_details.organism_scientific");

  return { name, organism };
}

function parsePdbKeyValueBlocks(lines: string[], recordPrefix: string): Array<Record<string, string>> {
  const chunks: string[] = [];
  for (const line of lines) {
    if (line.startsWith(recordPrefix)) {
      chunks.push(line.slice(10, 80).trim());
    }
  }
  if (chunks.length === 0) return [];
  const joined = chunks.join(" ");
  const blocks: Array<Record<string, string>> = [];
  let current: Record<string, string> | null = null;

  for (const part of joined.split(";")) {
    const seg = part.trim();
    if (!seg) continue;
    const colon = seg.indexOf(":");
    if (colon === -1) continue;
    const key = seg.slice(0, colon).trim().toUpperCase();
    const val = seg.slice(colon + 1).trim();
    if (key === "MOL_ID" || !current) {
      current = {};
      blocks.push(current);
    }
    current[key] = val;
  }
  return blocks;
}

export function extractPdbMetadata(text: string, chainId?: string): StructureHeaderMetadata {
  const lines = text.split(/\r?\n/);
  const compndBlocks = parsePdbKeyValueBlocks(lines, "COMPND");
  const sourceBlocks = parsePdbKeyValueBlocks(lines, "SOURCE");
  const wantChain = chainId?.trim().toUpperCase();

  let chosenCompnd: Record<string, string> | undefined;
  if (wantChain) {
    chosenCompnd = compndBlocks.find((b) =>
      (b.CHAIN ?? "")
        .split(",")
        .map((c) => c.trim().toUpperCase())
        .includes(wantChain),
    );
  }
  if (!chosenCompnd && compndBlocks.length > 0) {
    chosenCompnd = compndBlocks[0];
  }

  let name = cleanHeaderValue(chosenCompnd?.MOLECULE);
  if (!name) {
    const titleParts = lines
      .filter((l) => l.startsWith("TITLE"))
      .map((l) => l.slice(10, 80).trim())
      .filter(Boolean);
    if (titleParts.length > 0) {
      name = cleanHeaderValue(titleParts.join(" "));
    }
  }

  const molId = chosenCompnd?.MOL_ID;
  let chosenSource = molId ? sourceBlocks.find((b) => b.MOL_ID === molId) : undefined;
  if (!chosenSource && sourceBlocks.length > 0) {
    chosenSource = sourceBlocks[0];
  }
  const organism = cleanHeaderValue(chosenSource?.ORGANISM_SCIENTIFIC);

  return { name, organism };
}

export function extractStructureMetadata(
  text: string,
  isCif: boolean,
  chainId?: string,
): StructureHeaderMetadata {
  return isCif ? extractMmcifMetadata(text, chainId) : extractPdbMetadata(text, chainId);
}

export async function loadProtein(
  identifier: string,
  label: string,
  options: {
    trimSignal?: boolean;
    uploadedFile?: { name: string; text: string } | null;
  } = {},
): Promise<ProteinData> {
  const trimSignal = options.trimSignal ?? true;
  const ident = identifier.trim();
  const cleanLabel = label.trim();
  const uploaded = options.uploadedFile ?? null;

  if (!uploaded && !ident) {
    throw new Error("Zadejte UniProt ID, PDB kód (např. 2R56:A) nebo nahrajte soubor .pdb/.cif.");
  }

  const cacheKey = uploaded
    ? `file:${uploaded.name}:${uploaded.text.length}:${ident}`
    : `remote:${ident}:trim=${trimSignal}`;
  const cached = PROTEIN_CACHE.get(cacheKey);
  if (cached) {
    return { ...cached, label: cleanLabel || cached.fullName || cached.label };
  }

  let chainId: string | undefined;
  let source = "";
  let structText = "";
  let isCif = false;
  let isUniprot = false;
  let uniprotAcc = "";
  let meta: UniprotMeta = {
    fullName: "",
    organism: "N/A",
    precursorLen: null,
    signalEnd: null,
    pdbIds: [],
    ecNumbers: [],
    reactions: [],
    activeSites: [],
    bindingSites: [],
  };

  if (uploaded) {
    structText = uploaded.text;
    const lower = uploaded.name.toLowerCase();
    isCif = lower.endsWith(".cif") || lower.endsWith(".mmcif");
    if (ident.includes(":")) {
      chainId = ident.split(":", 2)[1].trim() || undefined;
    }
    source = `Lokální soubor (${uploaded.name})`;
  } else if (/^[0-9][A-Za-z0-9]{3}(:[A-Za-z0-9]+)?$/.test(ident)) {
    const [pdbCode, ch] = ident.split(":", 2);
    chainId = ch;
    const fetched = await fetchRcsbStructureText(pdbCode);
    structText = fetched.text;
    isCif = fetched.isCif;
    source = `RCSB PDB (${pdbCode.toUpperCase()})`;
  } else {
    const [rawAcc, ch] = ident.split(":", 2);
    const acc = rawAcc.toUpperCase();
    uniprotAcc = acc;
    isUniprot = true;
    chainId = ch;
    meta = await fetchUniprotMetadata(acc);
    try {
      const fetched = await fetchAlphafoldStructureText(acc);
      structText = fetched.text;
      isCif = fetched.isCif;
      source = `AlphaFold DB (${acc})`;
    } catch (afErr) {
      if (meta.pdbIds.length > 0) {
        const fallbackPdb = meta.pdbIds[0];
        const fetched = await fetchRcsbStructureText(fallbackPdb);
        structText = fetched.text;
        isCif = fetched.isCif;
        source = `RCSB PDB (${fallbackPdb}, fallback pro ${acc})`;
      } else {
        throw new Error(
          `Nepodařilo se stáhnout AlphaFold model pro ${acc} ani záložní PDB strukturu: ${
            afErr instanceof Error ? afErr.message : String(afErr)
          }`,
        );
      }
    }
  }

  const parsed = isCif ? parseMmcifText(structText, chainId) : parsePdbText(structText, chainId);
  const fileMeta = extractStructureMetadata(structText, isCif, parsed.chainId);

  if (isUniprot) {
    if (!meta.fullName || meta.fullName.toUpperCase() === uniprotAcc) {
      meta.fullName = fileMeta.name || meta.fullName || ident;
    }
    if (!meta.organism || meta.organism === "Neznámý organismus" || meta.organism === "N/A") {
      meta.organism = fileMeta.organism || meta.organism || "N/A";
    }
  } else {
    meta.fullName = fileMeta.name || ident || uploaded?.name || "Protein";
    meta.organism = fileMeta.organism || "N/A";
  }
  let trimmedSignalLen = 0;

  if (
    trimSignal &&
    source.startsWith("AlphaFold DB") &&
    meta.signalEnd !== null &&
    meta.precursorLen === parsed.seq.length &&
    meta.signalEnd < parsed.seq.length
  ) {
    const sigEnd = meta.signalEnd;
    const newLen = parsed.seq.length - sigEnd;
    const newResnums = new Int32Array(newLen);
    for (let i = 0; i < newLen; i++) newResnums[i] = i + 1;

    parsed.seq = parsed.seq.slice(sigEnd);
    parsed.coords = parsed.coords.slice(sigEnd * 3);
    parsed.plddt = parsed.plddt.slice(sigEnd);
    parsed.backboneAtoms = parsed.backboneAtoms.slice(sigEnd);
    parsed.resnums = newResnums;
    trimmedSignalLen = sigEnd;
  }

  const shiftSites = (sites: UniProtSiteAnnotation[], offset: number): UniProtSiteAnnotation[] => {
    const out: UniProtSiteAnnotation[] = [];
    for (const s of sites) {
      const ns = s.start - offset;
      const ne = s.end - offset;
      if (ne >= 1) {
        out.push({ start: Math.max(1, ns), end: ne, description: s.description });
      }
    }
    return out;
  };

  const result: ProteinData = {
    id: ident || uploaded?.name || "Protein",
    label: cleanLabel || meta.fullName || ident,
    source,
    fullName: meta.fullName,
    organism: meta.organism,
    trimmedSignalLen,
    ecNumbers: meta.ecNumbers,
    reactions: meta.reactions,
    activeSites: shiftSites(meta.activeSites, trimmedSignalLen),
    bindingSites: shiftSites(meta.bindingSites, trimmedSignalLen),
    ...parsed,
  };

  PROTEIN_CACHE.set(cacheKey, result);
  return result;
}
