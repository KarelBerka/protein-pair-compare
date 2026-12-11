"""Shared offline PDB fixtures and deterministic mock ESM-2 helpers for pytest."""

from __future__ import annotations

import math
import sys
import types
from pathlib import Path

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")


def _ideal_alpha_helix_pdb(
    seq: str,
    *,
    chain_id: str = "A",
    start_resnum: int = 1,
    rot: np.ndarray | None = None,
    trans: np.ndarray | None = None,
    mse_index: int | None = None,
    ca_only: bool = False,
) -> str:
    """Synthesize a geometrically realistic right-handed alpha-helix PDB (3.6 res/turn, 1.5 A rise)
    with valid N, CA, C, O, CB backbone geometry so Kabsch-Sander H-bonds and Shrake-Rupley SASA work offline.
    """
    aa1_to_3 = {
        "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
        "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
        "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
        "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
    }
    R = np.eye(3) if rot is None else np.asarray(rot, dtype=float)
    T = np.zeros(3) if trans is None else np.asarray(trans, dtype=float)

    n_res = len(seq)
    omega = math.radians(100.0)  # 3.6 residues per turn
    r_ca = 2.30
    rise = 1.50

    ca_pts = np.array(
        [[r_ca * math.cos(i * omega), r_ca * math.sin(i * omega), i * rise] for i in range(n_res)],
        dtype=float,
    )

    lines: list[str] = []
    serial = 1
    for i, aa in enumerate(seq):
        rn = start_resnum + i
        is_mse = mse_index is not None and i == mse_index
        rec = "HETATM" if is_mse else "ATOM  "
        res3 = "MSE" if is_mse else aa1_to_3.get(aa, "ALA")

        theta = i * omega
        radial = np.array([math.cos(theta), math.sin(theta), 0.0])
        tangent = np.array([-math.sin(theta), math.cos(theta), 0.0])
        z_axis = np.array([0.0, 0.0, 1.0])

        ca = ca_pts[i]
        # Realistic backbone atom offsets along ideal right-handed helix (C=O points along +z toward N_{i+4})
        n_pos = ca - 0.85 * tangent - 0.90 * z_axis - 0.30 * radial
        c_pos = ca + 0.85 * tangent + 0.90 * z_axis - 0.30 * radial
        o_pos = c_pos + 1.23 * (0.94 * z_axis + 0.34 * radial)
        cb_pos = ca + 1.52 * (0.90 * radial - 0.30 * z_axis)

        if ca_only:
            atoms = [("CA", "C", ca)]
        else:
            atoms = [("N", "N", n_pos), ("CA", "C", ca), ("C", "C", c_pos), ("O", "O", o_pos)]
            if aa != "G":
                atoms.append(("CB", "C", cb_pos))

        for aname, el, xyz in atoms:
            p = xyz @ R + T
            an = f" {aname:<3s}"
            lines.append(
                f"{rec}{serial:5d} {an:4s} {res3:>3s} {chain_id:1s}{rn:4d}    "
                f"{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00 92.50          {el:>2s}"
            )
            serial += 1

    lines.append("END")
    return "\n".join(lines) + "\n"


@pytest.fixture()
def helix_pair_pdbs(tmp_path: Path) -> tuple[Path, Path]:
    """Create a homologous full-atom helix pair (A: 28 AA with MSE, B: rotated/mutated 30 AA)."""
    seq_a = "LKAEMEKLFQKLAAELKQLEKALQELAK"
    seq_b = "GLKAEMEKAFQKLAAELKQLDKALQELAKG"

    # Non-trivial 3D rotation + translation
    ang = math.radians(55.0)
    rot = np.array([
        [math.cos(ang), -math.sin(ang), 0.0],
        [math.sin(ang), math.cos(ang), 0.0],
        [0.0, 0.0, 1.0],
    ])
    trans = np.array([14.5, -7.2, 22.0])

    path_a = tmp_path / "helix_a.pdb"
    path_b = tmp_path / "helix_b.pdb"
    path_a.write_text(_ideal_alpha_helix_pdb(seq_a, chain_id="A", mse_index=4), encoding="utf-8")
    path_b.write_text(
        _ideal_alpha_helix_pdb(seq_b, chain_id="B", start_resnum=-2, rot=rot, trans=trans),
        encoding="utf-8",
    )
    return path_a, path_b


@pytest.fixture()
def ca_only_pdb(tmp_path: Path) -> Path:
    """Create a CA-only PDB fixture to verify graceful fallbacks."""
    path = tmp_path / "ca_only.pdb"
    path.write_text(
        _ideal_alpha_helix_pdb("ACDEFGHIKLMNPQRSTVWY", chain_id="A", ca_only=True),
        encoding="utf-8",
    )
    return path


@pytest.fixture()
def mock_esm_env(monkeypatch: pytest.MonkeyPatch):
    """Inject a fast deterministic mock torch + transformers stack for offline pLM tests."""
    from protein_pair_compare.plm import clear_plm_caches

    clear_plm_caches()

    class FakeTensor:
        def __init__(self, arr):
            self.arr = np.asarray(arr, dtype=np.float32)

        def to(self, device):
            return self

        def detach(self):
            return self

        def cpu(self):
            return self

        def numpy(self):
            return self.arr

        def __getitem__(self, idx):
            return FakeTensor(self.arr[idx])

    class FakeNoGrad:
        def __enter__(self):
            return None

        def __exit__(self, *args):
            return False

    fake_torch = types.ModuleType("torch")
    fake_torch.__version__ = "2.5.0-mock"
    fake_torch.cuda = types.SimpleNamespace(is_available=lambda: False)
    fake_torch.no_grad = lambda: FakeNoGrad()

    state = {"calls": 0}

    class FakeTokenizer:
        @classmethod
        def from_pretrained(cls, name):
            return cls()

        def __call__(self, seq, return_tensors="pt", add_special_tokens=True):
            return {"input_ids": FakeTensor([ord(c) for c in seq])}

    class FakeModel:
        @classmethod
        def from_pretrained(cls, name):
            return cls()

        def to(self, device):
            return self

        def eval(self):
            return self

        def __call__(self, **inputs):
            state["calls"] += 1
            ids = inputs["input_ids"].numpy().astype(int)
            dim = 64
            rng = np.random.default_rng(42)
            aa_vecs = rng.normal(0, 1, size=(128, dim)).astype(np.float32)
            base = aa_vecs[ids % 128]
            ctx = np.zeros_like(base)
            for k in range(-2, 3):
                ctx += np.roll(base, k, axis=0) * (0.45 if k == 0 else 0.14)
            aniso = np.ones((1, dim), dtype=np.float32) * 1.4
            raw = np.vstack([np.zeros((1, dim)), ctx + aniso, np.zeros((1, dim))]).astype(np.float32)
            return types.SimpleNamespace(last_hidden_state=FakeTensor(raw[None, :, :]))

    fake_tf = types.ModuleType("transformers")
    fake_tf.AutoTokenizer = FakeTokenizer
    fake_tf.AutoModel = FakeModel

    monkeypatch.setitem(sys.modules, "torch", fake_torch)
    monkeypatch.setitem(sys.modules, "transformers", fake_tf)
    yield state
    clear_plm_caches()
