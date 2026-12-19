"""Structure fetching, parsing, Kabsch-Sander DSSP secondary structure, RSA, and PDB serialization."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import numpy as np
import requests
from Bio.Data.PDBData import protein_letters_3to1_extended
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Chain import Chain as BioChain
from Bio.PDB.SASA import ShrakeRupley

# Permitted backbone-incorporated modified residues in experimental PDB structures (e.g., selenomethionine MSE)
ALLOWED_MOD_RESIDUES = frozenset({
    "MSE", "SEC", "PYL", "SEP", "TPO", "PTR", "MLY", "M3L", "KCX", "CSO", "CSD", "CME", "HYP",
})

# Theoretical MaxASA values (A^2) for Relative Solvent Accessibility (Tien et al., PLoS ONE 2013)
TIEN_MAX_ASA: dict[str, float] = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}

AA1_TO_3: dict[str, str] = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}


def parse_residue_ranges(spec: str | set[int] | list[int] | None) -> set[int]:
    """Parse residue range syntax such as '8-14,18-20,43-47' (supports negative PDB numbers and en-dashes)."""
    if spec is None:
        return set()
    if isinstance(spec, (set, list, tuple)):
        return {int(x) for x in spec}
    selected: set[int] = set()
    if not spec.strip():
        return selected
    for part in spec.split(","):
        token = part.strip()
        if not token:
            continue
        m_range = re.fullmatch(r"(-?\d+)\s*[-–]\s*(-?\d+)", token)
        if m_range:
            start_i, end_i = int(m_range.group(1)), int(m_range.group(2))
            if end_i < start_i:
                start_i, end_i = end_i, start_i
            selected.update(range(start_i, end_i + 1))
        elif re.fullmatch(r"-?\d+", token):
            selected.add(int(token))
        else:
            raise ValueError(
                f"Invalid residue range specification: '{token}' (expected e.g. '8-14' or '42')."
            )
    return selected


def _three_to_one(resname: str) -> str:
    clean = resname.strip().upper()
    if clean in protein_letters_3to1_extended:
        aa = protein_letters_3to1_extended[clean]
        return aa if len(aa) == 1 else "X"
    return "X"


def _is_protein_residue(res: Any) -> bool:
    if "CA" not in res:
        return False
    hetflag = res.id[0]
    if hetflag == " ":
        return True
    resname = res.get_resname().strip().upper()
    return hetflag.startswith("H_") and resname in ALLOWED_MOD_RESIDUES and ("N" in res and "C" in res)


def fetch_uniprot_metadata(uniprot_id: str, timeout: int = 30) -> dict[str, Any]:
    """Fetch protein name, organism, precursor length, and signal peptide end from UniProt REST API."""
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"
    resp = requests.get(url, timeout=timeout)
    resp.raise_for_status()
    data = resp.json()

    protein_desc = data.get("proteinDescription", {})
    rec_name = protein_desc.get("recommendedName", {}).get("fullName", {}).get("value")
    if not rec_name:
        sub_names = protein_desc.get("submissionNames", [])
        if sub_names:
            rec_name = sub_names[0].get("fullName", {}).get("value", uniprot_id)
        else:
            rec_name = uniprot_id

    organism = data.get("organism", {}).get("scientificName", "Unknown organism")
    seq_len = data.get("sequence", {}).get("length")

    signal_end = None
    active_sites: list[dict[str, Any]] = []
    binding_sites: list[dict[str, Any]] = []
    for feat in data.get("features", []):
        ftype = feat.get("type")
        loc = feat.get("location", {})
        s_val = loc.get("start", {}).get("value")
        e_val = loc.get("end", {}).get("value")
        if ftype == "Signal" and signal_end is None and isinstance(e_val, int):
            signal_end = e_val
        elif ftype == "Active site" and isinstance(s_val, int):
            active_sites.append({
                "start": s_val,
                "end": e_val if isinstance(e_val, int) else s_val,
                "description": feat.get("description") or "Active site",
            })
        elif ftype == "Binding site" and isinstance(s_val, int):
            ligand_name = feat.get("ligand", {}).get("name") or feat.get("description") or "Binding site"
            binding_sites.append({
                "start": s_val,
                "end": e_val if isinstance(e_val, int) else s_val,
                "description": ligand_name,
            })

    ec_set: list[str] = []
    for ec_obj in protein_desc.get("recommendedName", {}).get("ecNumbers", []):
        val = ec_obj.get("value")
        if val and val not in ec_set:
            ec_set.append(val)

    reactions: list[dict[str, Any]] = []
    for comment in data.get("comments", []):
        if comment.get("commentType") == "CATALYTIC ACTIVITY":
            rxn = comment.get("reaction", {})
            ec_num = rxn.get("ecNumber")
            if ec_num and ec_num not in ec_set:
                ec_set.append(ec_num)
            rhea_ids = [
                ref.get("id")
                for ref in rxn.get("reactionCrossReferences", [])
                if ref.get("database") == "Rhea" and ref.get("id")
            ]
            reactions.append({
                "name": rxn.get("name", ""),
                "ec_number": ec_num,
                "rhea_ids": rhea_ids,
            })

    pdb_ids = [
        ref.get("id")
        for ref in data.get("uniProtKBCrossReferences", [])
        if ref.get("database") == "PDB" and ref.get("id")
    ]

    return {
        "full_name": rec_name,
        "organism": organism,
        "precursor_len": seq_len,
        "signal_end": signal_end,
        "pdb_ids": pdb_ids,
        "ec_numbers": ec_set,
        "reactions": reactions,
        "active_sites": active_sites,
        "binding_sites": binding_sites,
    }


def download_alphafold_structure(
    uniprot_id: str,
    cache_dir: str | Path = "structures_cache",
    timeout: int = 60,
) -> Path:
    """Query the AlphaFold DB API for the latest model URL and download (.pdb or .cif)."""
    cdir = Path(cache_dir)
    cdir.mkdir(parents=True, exist_ok=True)

    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"
    resp = requests.get(api_url, timeout=min(timeout, 30))
    resp.raise_for_status()
    entries = resp.json()
    if not entries:
        raise ValueError(f"AlphaFold DB has no entry for {uniprot_id}.")

    entry = entries[0]
    struct_url = entry.get("pdbUrl") or entry.get("cifUrl")
    if not struct_url:
        raise ValueError(f"AlphaFold DB record for {uniprot_id} contains neither pdbUrl nor cifUrl.")

    ext = ".cif" if struct_url.endswith(".cif") else ".pdb"
    out_path = cdir / f"AF_{uniprot_id}{ext}"
    if not out_path.exists():
        r = requests.get(struct_url, timeout=timeout)
        r.raise_for_status()
        out_path.write_bytes(r.content)
    return out_path


def download_rcsb_structure(
    pdb_id: str,
    cache_dir: str | Path = "structures_cache",
    timeout: int = 60,
) -> Path:
    """Download an experimental structure in mmCIF format from RCSB PDB."""
    cdir = Path(cache_dir)
    cdir.mkdir(parents=True, exist_ok=True)
    pdb_code = pdb_id.upper()
    out_path = cdir / f"PDB_{pdb_code}.cif"
    if not out_path.exists():
        url = f"https://files.rcsb.org/download/{pdb_code}.cif"
        r = requests.get(url, timeout=timeout)
        r.raise_for_status()
        out_path.write_bytes(r.content)
    return out_path


def assign_secondary_structure_dssp(residues: list[Any]) -> str:
    """Pure-NumPy Kabsch-Sander (1983) backbone H-bond secondary structure assignment (H, G, E, C)."""
    n = len(residues)
    if n < 4:
        return "C" * n

    n_pos = np.full((n, 3), np.nan, dtype=np.float64)
    c_pos = np.full((n, 3), np.nan, dtype=np.float64)
    o_pos = np.full((n, 3), np.nan, dtype=np.float64)
    has_backbone = 0
    for idx, res in enumerate(residues):
        if "N" in res and "C" in res and "O" in res:
            n_pos[idx] = res["N"].get_coord()
            c_pos[idx] = res["C"].get_coord()
            o_pos[idx] = res["O"].get_coord()
            has_backbone += 1

    if has_backbone < max(4, int(0.5 * n)):
        return "C" * n

    h_pos = np.full((n, 3), np.nan, dtype=np.float64)
    for i in range(1, n):
        if residues[i].get_resname().strip().upper() == "PRO":
            continue
        if not (np.isnan(n_pos[i]).any() or np.isnan(c_pos[i - 1]).any() or np.isnan(o_pos[i - 1]).any()):
            if np.linalg.norm(n_pos[i] - c_pos[i - 1]) < 2.0:
                co = o_pos[i - 1] - c_pos[i - 1]
                norm_co = np.linalg.norm(co)
                if norm_co > 1e-6:
                    h_pos[i] = n_pos[i] - 1.01 * (co / norm_co)

    def _dmat(a: np.ndarray, b: np.ndarray) -> np.ndarray:
        diff = a[:, None, :] - b[None, :, :]
        return np.sqrt(np.sum(diff * diff, axis=-1))

    with np.errstate(divide="ignore", invalid="ignore"):
        # E[donor_i, acceptor_j] in kcal/mol; H-bond cutoff < -0.5 kcal/mol
        E = 27.888 * (
            1.0 / _dmat(n_pos, o_pos)
            + 1.0 / _dmat(h_pos, c_pos)
            - 1.0 / _dmat(h_pos, o_pos)
            - 1.0 / _dmat(n_pos, c_pos)
        )

    idx_arr = np.arange(n)
    # HB[acceptor, donor] = True iff C=O(acceptor) forms an H-bond with H-N(donor)
    HB = (E.T < -0.5) & (np.abs(idx_arr[:, None] - idx_arr[None, :]) >= 2) & np.isfinite(E.T)

    ss = np.full(n, "C", dtype="<U1")

    if n >= 5:
        ii = np.arange(1, n - 1)
        sep = np.abs(ii[:, None] - ii[None, :]) >= 3
        anti1 = HB[1:-1, 1:-1] & HB[1:-1, 1:-1].T
        anti2 = HB[:-2, 2:] & HB[:-2, 2:].T
        para1 = HB[:-2, 1:-1] & HB[1:-1, 2:].T
        para2 = HB[:-2, 1:-1].T & HB[1:-1, 2:]
        bridge = np.zeros(n, dtype=bool)
        bridge[1:-1] = np.any((anti1 | anti2 | para1 | para2) & sep, axis=1)
        for i in range(n):
            if bridge[i] and ((i > 0 and bridge[i - 1]) or (i + 1 < n and bridge[i + 1])):
                ss[i] = "E"

    turn4 = np.array([bool(HB[i, i + 4]) if i + 4 < n else False for i in range(n)])
    for i in range(1, n - 3):
        if turn4[i - 1] and turn4[i]:
            ss[i : i + 4] = "H"

    turn3 = np.array([bool(HB[i, i + 3]) if i + 3 < n else False for i in range(n)])
    for i in range(1, n - 2):
        if turn3[i - 1] and turn3[i]:
            for k in range(i, i + 3):
                if ss[k] == "C":
                    ss[k] = "G"

    return "".join(ss)


def compute_rsa_shrake_rupley(residues: list[Any], seq: str) -> np.ndarray:
    """Compute Relative Solvent Accessibility (RSA, 0-100%) on the mature chain using Shrake-Rupley."""
    n = len(residues)
    if n == 0:
        return np.array([], dtype=float)
    mean_atoms = float(np.mean([len(list(r.get_atoms())) for r in residues]))
    if mean_atoms < 3.0:
        return np.full(n, np.nan, dtype=float)

    clean_chain = BioChain("A")
    for idx, res in enumerate(residues):
        rc = res.copy()
        rc.id = (" ", idx + 1, " ")
        clean_chain.add(rc)

    sr = ShrakeRupley(n_points=100)
    sr.compute(clean_chain, level="R")

    rsa = np.full(n, np.nan, dtype=float)
    for idx, (rc, aa) in enumerate(zip(clean_chain, seq, strict=True)):
        max_asa = TIEN_MAX_ASA.get(aa)
        if max_asa and hasattr(rc, "sasa"):
            rsa[idx] = float(np.clip(100.0 * rc.sasa / max_asa, 0.0, 100.0))
    return rsa


def _extract_residue_atoms(residues: list[Any]) -> list[list[tuple[str, str, np.ndarray, float]]]:
    """Extract heavy atoms per residue for full-atom 3D superposition."""
    all_atoms = []
    for res in residues:
        res_atoms = []
        for atom in res.get_atoms():
            el = (atom.element or "").strip().upper()
            if el == "H":
                continue
            if not el:
                el = re.sub(r"[^A-Za-z]", "", atom.get_name())[:1].upper() or "C"
            res_atoms.append(
                (atom.get_name().strip(), el, atom.get_coord().astype(np.float64), float(atom.get_bfactor()))
            )
        all_atoms.append(res_atoms)
    return all_atoms


def extract_chain_data(
    struct_path: str | Path,
    chain_id: str | None = None,
    trim_prefix: int = 0,
    compute_annotations: bool = True,
) -> dict[str, Any]:
    """Extract sequence, C-alpha coordinates, heavy atoms, residue numbers, pLDDT/B-factor, SS, and RSA."""
    path = Path(struct_path)
    parser = MMCIFParser(QUIET=True) if path.suffix.lower() in {".cif", ".mmcif"} else PDBParser(QUIET=True)
    structure = parser.get_structure(path.stem, str(path))
    model = structure[0]

    target_chain = None
    if chain_id:
        if chain_id in model:
            target_chain = model[chain_id]
        else:
            available = [c.id for c in model]
            raise ValueError(f"Chain '{chain_id}' not found in {path.name}. Available chains: {available}")
    else:
        for chain in model:
            ca_count = sum(1 for res in chain if _is_protein_residue(res))
            if ca_count > 0:
                target_chain = chain
                break

    if target_chain is None:
        raise ValueError(f"No peptide chain with CA atoms found in {path.name}.")

    residues = [res for res in target_chain if _is_protein_residue(res)]
    if not residues:
        raise ValueError(f"Chain '{target_chain.id}' in {path.name} contains no valid protein residues.")

    trimmed_len = 0
    if trim_prefix > 0 and trim_prefix < len(residues):
        residues = residues[trim_prefix:]
        trimmed_len = trim_prefix

    seq_chars = [_three_to_one(res.get_resname()) for res in residues]
    seq = "".join(seq_chars)
    coords = np.vstack([res["CA"].get_coord().astype(np.float64) for res in residues])
    bfactors = np.array([float(res["CA"].get_bfactor()) for res in residues], dtype=float)
    if trimmed_len > 0:
        resnums = np.arange(1, len(residues) + 1, dtype=int)
    else:
        resnums = np.array([int(res.id[1]) for res in residues], dtype=int)

    ss = assign_secondary_structure_dssp(residues) if compute_annotations else ("C" * len(residues))
    rsa = (
        compute_rsa_shrake_rupley(residues, seq)
        if compute_annotations
        else np.full(len(residues), np.nan, dtype=float)
    )
    atoms_per_res = _extract_residue_atoms(residues) if compute_annotations else []

    return {
        "chain_id": target_chain.id,
        "seq": seq,
        "coords": coords,
        "resnums": resnums,
        "plddt": bfactors,
        "ss": ss,
        "rsa": rsa,
        "atoms_per_res": atoms_per_res,
        "trimmed_signal_len": trimmed_len,
        "has_full_atoms": bool(atoms_per_res and np.mean([len(a) for a in atoms_per_res]) >= 3.0),
    }


def _clean_header_val(val: Any) -> str | None:
    if val is None:
        return None
    s = re.sub(r"\s+", " ", str(val)).strip().rstrip(";").strip()
    if not s or s in {"?", "."}:
        return None
    return s


def _extract_structure_header_metadata(
    struct_path: Path,
    chain_id: str | None = None,
) -> tuple[str | None, str | None]:
    """Extract (protein_name, organism) from mmCIF or PDB header records."""
    suffix = struct_path.suffix.lower()
    want_chain = chain_id.strip().upper() if chain_id else None

    if suffix in {".cif", ".mmcif"}:
        try:
            from Bio.PDB.MMCIF2Dict import MMCIF2Dict

            mm = MMCIF2Dict(str(struct_path))
        except Exception:
            return None, None

        def _as_list(key: str) -> list[str]:
            val = mm.get(key)
            if val is None:
                return []
            return list(val) if isinstance(val, list) else [str(val)]

        poly_ids = _as_list("_entity_poly.entity_id")
        poly_strands = _as_list("_entity_poly.pdbx_strand_id")
        target_eid: str | None = None
        if want_chain and poly_ids and poly_strands:
            for eid, strand_str in zip(poly_ids, poly_strands, strict=False):
                strands = {s.strip().upper() for s in strand_str.split(",") if s.strip()}
                if want_chain in strands:
                    target_eid = _clean_header_val(eid)
                    break
        if target_eid is None and poly_ids:
            target_eid = _clean_header_val(poly_ids[0])

        ent_ids = _as_list("_entity.id")
        ent_types = _as_list("_entity.type")
        ent_descs = _as_list("_entity.pdbx_description")
        name: str | None = None
        if target_eid and ent_ids and ent_descs:
            for eid, desc in zip(ent_ids, ent_descs, strict=False):
                if _clean_header_val(eid) == target_eid:
                    name = _clean_header_val(desc)
                    break
        if name is None and ent_types and ent_descs:
            for etype, desc in zip(ent_types, ent_descs, strict=False):
                if (_clean_header_val(etype) or "").lower() == "polymer":
                    name = _clean_header_val(desc)
                    if name:
                        break
        if name is None:
            titles = _as_list("_struct.title")
            if titles:
                name = _clean_header_val(" ".join(titles))

        def _pick_org(id_key: str, org_key: str) -> str | None:
            ids = _as_list(id_key)
            orgs = _as_list(org_key)
            if not orgs:
                return None
            if target_eid and ids:
                for eid, org in zip(ids, orgs, strict=False):
                    if _clean_header_val(eid) == target_eid:
                        cleaned = _clean_header_val(org)
                        if cleaned:
                            return cleaned
            for org in orgs:
                cleaned = _clean_header_val(org)
                if cleaned:
                    return cleaned
            return None

        organism = (
            _pick_org("_entity_src_gen.entity_id", "_entity_src_gen.pdbx_gene_src_scientific_name")
            or _pick_org("_entity_src_nat.entity_id", "_entity_src_nat.pdbx_organism_scientific")
            or _pick_org("_ma_target_ref_db_details.target_entity_id", "_ma_target_ref_db_details.organism_scientific")
        )
        return name, organism

    # PDB header records: COMPND / SOURCE / TITLE
    try:
        lines = struct_path.read_text(encoding="utf-8", errors="replace").splitlines()
    except Exception:
        return None, None

    def _parse_kv_blocks(prefix: str) -> list[dict[str, str]]:
        chunks = [line[10:80].strip() for line in lines if line.startswith(prefix)]
        if not chunks:
            return []
        blocks: list[dict[str, str]] = []
        current: dict[str, str] | None = None
        for seg in " ".join(chunks).split(";"):
            seg = seg.strip()
            if not seg or ":" not in seg:
                continue
            k, v = seg.split(":", 1)
            key = k.strip().upper()
            val = v.strip()
            if key == "MOL_ID" or current is None:
                current = {}
                blocks.append(current)
            current[key] = val
        return blocks

    compnd_blocks = _parse_kv_blocks("COMPND")
    source_blocks = _parse_kv_blocks("SOURCE")
    chosen_compnd: dict[str, str] | None = None
    if want_chain:
        for blk in compnd_blocks:
            chains = {c.strip().upper() for c in blk.get("CHAIN", "").split(",") if c.strip()}
            if want_chain in chains:
                chosen_compnd = blk
                break
    if chosen_compnd is None and compnd_blocks:
        chosen_compnd = compnd_blocks[0]

    name = _clean_header_val(chosen_compnd.get("MOLECULE")) if chosen_compnd else None
    if name is None:
        title_parts = [line[10:80].strip() for line in lines if line.startswith("TITLE")]
        if title_parts:
            name = _clean_header_val(" ".join(title_parts))

    mol_id = chosen_compnd.get("MOL_ID") if chosen_compnd else None
    chosen_source: dict[str, str] | None = None
    if mol_id:
        for blk in source_blocks:
            if blk.get("MOL_ID") == mol_id:
                chosen_source = blk
                break
    if chosen_source is None and source_blocks:
        chosen_source = source_blocks[0]
    organism = _clean_header_val(chosen_source.get("ORGANISM_SCIENTIFIC")) if chosen_source else None
    return name, organism


def load_protein(
    identifier: str,
    label: str | None = None,
    trim_signal: bool = True,
    compute_annotations: bool = True,
    cache_dir: str | Path = "structures_cache",
) -> dict[str, Any]:
    """Load a protein from a local file, RCSB PDB ('2R56:A'), or UniProt + AlphaFold DB ('P02144')."""
    ident = identifier.strip()
    local_path = Path(ident)

    chain_id: str | None = None
    source = ""
    is_alphafold = False
    meta: dict[str, Any] = {
        "full_name": label or ident,
        "organism": "N/A",
        "precursor_len": None,
        "signal_end": None,
        "ec_numbers": [],
        "reactions": [],
        "active_sites": [],
        "binding_sites": [],
    }

    if local_path.exists() and local_path.is_file():
        struct_path = local_path
        source = f"Local file ({local_path.name})"
    elif ":" in ident and Path(ident.rsplit(":", 1)[0]).exists():
        path_str, chain_id = ident.rsplit(":", 1)
        struct_path = Path(path_str)
        source = f"Local file ({struct_path.name})"
    elif re.fullmatch(r"[0-9][A-Za-z0-9]{3}(:[A-Za-z0-9]+)?", ident):
        if ":" in ident:
            pdb_code, chain_id = ident.split(":", 1)
        else:
            pdb_code = ident
        struct_path = download_rcsb_structure(pdb_code, cache_dir=cache_dir)
        source = f"RCSB PDB ({pdb_code.upper()})"
    else:
        acc = ident.split(":", 1)[0].upper()
        if ":" in ident:
            chain_id = ident.split(":", 1)[1]
        meta = fetch_uniprot_metadata(acc)
        try:
            struct_path = download_alphafold_structure(acc, cache_dir=cache_dir)
            source = f"AlphaFold DB ({acc})"
            is_alphafold = True
        except Exception as af_err:
            if meta.get("pdb_ids"):
                fallback_pdb = meta["pdb_ids"][0]
                struct_path = download_rcsb_structure(fallback_pdb, cache_dir=cache_dir)
                source = f"RCSB PDB ({fallback_pdb}, fallback for {acc})"
            else:
                raise RuntimeError(
                    f"Failed to download AlphaFold model for {acc} and no fallback PDB structure found: {af_err}"
                ) from af_err

    trim_prefix = 0
    if trim_signal and is_alphafold and meta["signal_end"] is not None:
        probe = extract_chain_data(struct_path, chain_id=chain_id, trim_prefix=0, compute_annotations=False)
        if meta["precursor_len"] == len(probe["seq"]) and meta["signal_end"] < len(probe["seq"]):
            trim_prefix = int(meta["signal_end"])

    chain_data = extract_chain_data(
        struct_path,
        chain_id=chain_id,
        trim_prefix=trim_prefix,
        compute_annotations=compute_annotations,
    )

    is_uniprot = source.startswith("AlphaFold DB") or "fallback for " in source
    header_name, header_org = _extract_structure_header_metadata(struct_path, chain_data["chain_id"])
    if is_uniprot:
        acc_upper = ident.split(":", 1)[0].upper()
        if not meta.get("full_name") or str(meta["full_name"]).upper() == acc_upper:
            if header_name:
                meta["full_name"] = header_name
        if not meta.get("organism") or meta["organism"] in {"Unknown organism", "N/A"}:
            if header_org:
                meta["organism"] = header_org
    else:
        meta["full_name"] = header_name or ident
        if header_org:
            meta["organism"] = header_org

    def _shift_sites(sites: list[dict[str, Any]], offset: int) -> list[dict[str, Any]]:
        shifted = []
        for s in sites:
            ns = int(s["start"]) - offset
            ne = int(s["end"]) - offset
            if ne >= 1:
                shifted.append({"start": max(1, ns), "end": ne, "description": s.get("description", "")})
        return shifted

    offset = int(chain_data["trimmed_signal_len"])
    active_sites = _shift_sites(meta.get("active_sites", []), offset)
    binding_sites = _shift_sites(meta.get("binding_sites", []), offset)

    return {
        "id": ident,
        "label": label or meta["full_name"],
        "source": source,
        "is_alphafold": is_alphafold,
        "structure_path": str(struct_path),
        "full_name": meta["full_name"],
        "organism": meta["organism"],
        "ec_numbers": meta.get("ec_numbers", []),
        "reactions": meta.get("reactions", []),
        "active_sites": active_sites,
        "binding_sites": binding_sites,
        **chain_data,
    }


def _format_chain_pdb_lines(
    prot: dict[str, Any],
    chain_id: str = "A",
    rot_matrix: np.ndarray | None = None,
    trans_vec: np.ndarray | None = None,
    ca_coords_override: np.ndarray | None = None,
    start_serial: int = 1,
) -> tuple[list[str], int]:
    """Serialize heavy atoms (or CA-only fallback) of one chain into PDB ATOM lines."""
    lines: list[str] = []
    serial = start_serial
    atoms_per_res = prot.get("atoms_per_res") or []

    if atoms_per_res and len(atoms_per_res) == len(prot["seq"]):
        for res_atoms, rn, aa in zip(atoms_per_res, prot["resnums"], prot["seq"], strict=True):
            res3 = AA1_TO_3.get(aa, "UNK")
            for atom_name, el, coord, bf in res_atoms:
                xyz = (coord @ rot_matrix + trans_vec) if (rot_matrix is not None and trans_vec is not None) else coord
                aname = f" {atom_name:<3s}" if len(atom_name) < 4 else atom_name[:4]
                lines.append(
                    f"ATOM  {serial % 100000:5d} {aname:4s} {res3:>3s} {chain_id:1s}{int(rn):4d}    "
                    f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00{min(max(bf, 0.0), 99.99):6.2f}          {el:>2s}"
                )
                serial += 1
    else:
        coords = ca_coords_override if ca_coords_override is not None else prot["coords"]
        for xyz, rn, aa in zip(coords, prot["resnums"], prot["seq"], strict=True):
            res3 = AA1_TO_3.get(aa, "UNK")
            lines.append(
                f"ATOM  {serial % 100000:5d}  CA  {res3:>3s} {chain_id:1s}{int(rn):4d}    "
                f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00 50.00           C"
            )
            serial += 1

    lines.append(f"TER   {serial % 100000:5d}")
    return lines, serial + 1


def build_pdb_string(
    prot: dict[str, Any],
    chain_id: str = "A",
    rot_matrix: np.ndarray | None = None,
    trans_vec: np.ndarray | None = None,
    ca_coords_override: np.ndarray | None = None,
) -> str:
    """Generate a full-atom PDB string (with CA-only fallback) for 3D visualization."""
    lines, _ = _format_chain_pdb_lines(
        prot,
        chain_id=chain_id,
        rot_matrix=rot_matrix,
        trans_vec=trans_vec,
        ca_coords_override=ca_coords_override,
        start_serial=1,
    )
    lines.append("END")
    return "\n".join(lines)


def build_combined_superposed_pdb(
    prot_a: dict[str, Any],
    prot_b: dict[str, Any],
    struct_res: dict[str, Any],
) -> str:
    """Build a single 2-chain superposed PDB string (Chain A = superposed Protein A, Chain B = Protein B)."""
    lines_a, next_serial = _format_chain_pdb_lines(
        prot_a,
        chain_id="A",
        rot_matrix=struct_res["rot_matrix"],
        trans_vec=struct_res["trans_vec"],
        ca_coords_override=struct_res["coords_a_sup"],
        start_serial=1,
    )
    lines_b, _ = _format_chain_pdb_lines(
        prot_b,
        chain_id="B",
        start_serial=next_serial,
    )
    return "\n".join(lines_a + lines_b + ["END"])
