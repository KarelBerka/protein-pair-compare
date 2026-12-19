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
    """Inject a fast deterministic mock torch + transformers + huggingface_hub stack for offline pLM & CREEP tests."""
    from protein_pair_compare.enzyme import clear_creep_caches
    from protein_pair_compare.plm import CANONICAL_AAS, clear_plm_caches

    clear_plm_caches()
    clear_creep_caches()

    aa_to_tok = {aa: idx + 4 for idx, aa in enumerate(CANONICAL_AAS)}
    aa_to_tok["X"] = 24
    aa_to_tok["<AA2fold>"] = 25
    mask_tok = 32

    class FakeTensor:
        def __init__(self, arr):
            self.arr = np.asarray(arr)

        def to(self, device):
            return self

        def detach(self):
            return self

        def cpu(self):
            return self

        def numpy(self):
            return self.arr

        def unsqueeze(self, dim: int):
            return FakeTensor(np.expand_dims(self.arr, axis=dim))

        def repeat(self, *sizes: int):
            return FakeTensor(np.tile(self.arr, sizes))

        def mean(self, dim: int = 1):
            return FakeTensor(np.mean(self.arr, axis=dim))

        def __getitem__(self, idx):
            val = self.arr[idx]
            return FakeTensor(val) if isinstance(val, np.ndarray) else val

        def __setitem__(self, idx, val):
            self.arr[idx] = val.arr if isinstance(val, FakeTensor) else val

    class FakeNoGrad:
        def __enter__(self):
            return None

        def __exit__(self, *args):
            return False

    class FakeLinear:
        def __init__(self, in_features: int, out_features: int):
            rng = np.random.default_rng(123)
            self.w = rng.normal(0.0, 0.08, size=(in_features, out_features)).astype(np.float32)

        def load_state_dict(self, sd):
            return None

        def to(self, device):
            return self

        def eval(self):
            return self

        def __call__(self, x: FakeTensor) -> FakeTensor:
            return FakeTensor(x.numpy().astype(np.float32) @ self.w)

    fake_torch = types.ModuleType("torch")
    fake_torch.__version__ = "2.5.0-mock"
    fake_torch.cuda = types.SimpleNamespace(is_available=lambda: False)
    fake_torch.no_grad = lambda: FakeNoGrad()
    fake_torch.load = lambda path, map_location="cpu", weights_only=True: {}
    fake_nn = types.ModuleType("torch.nn")
    fake_nn.Linear = FakeLinear
    fake_torch.nn = fake_nn

    state: dict = {"calls": 0, "loaded_models": [], "hf_downloads": [], "hf_download_kwargs": []}

    class FakeTokenizer:
        mask_token_id = mask_tok

        @classmethod
        def from_pretrained(cls, name, **kwargs):
            state["loaded_models"].append(("tokenizer", name, kwargs))
            return cls()

        def convert_tokens_to_ids(self, tok: str) -> int:
            return aa_to_tok.get(tok, -1)

        def __call__(self, seq: str, return_tensors="pt", add_special_tokens=True):
            if " " in seq:
                toks = seq.split()
                ids = [aa_to_tok.get(t, 24) for t in toks] + [2]
            else:
                ids = [0] + [aa_to_tok.get(c, 24) for c in seq] + [2]
            arr = np.asarray([ids], dtype=np.int64)
            return {
                "input_ids": FakeTensor(arr),
                "attention_mask": FakeTensor(np.ones_like(arr)),
            }

    def _encode_ids(ids_2d: np.ndarray, dim: int) -> tuple[np.ndarray, np.ndarray]:
        rng = np.random.default_rng(42)
        aa_vecs = rng.normal(0, 1, size=(64, dim)).astype(np.float32)
        vocab = 34
        batch_size, seq_len = ids_2d.shape
        hidden = np.zeros((batch_size, seq_len, dim), dtype=np.float32)
        logits = np.zeros((batch_size, seq_len, vocab), dtype=np.float32)
        aniso = np.ones((1, dim), dtype=np.float32) * 1.4
        for b in range(batch_size):
            base = aa_vecs[ids_2d[b] % 64]
            ctx = np.zeros_like(base)
            for k in range(-2, 3):
                ctx += np.roll(base, k, axis=0) * (0.45 if k == 0 else 0.14)
            hidden[b] = ctx + aniso
            for pos in range(seq_len):
                tid = int(ids_2d[b, pos])
                # Deterministic context-dependent logits over vocab (masked positions predict neighbors)
                anchor = tid if tid != mask_tok else int(ids_2d[b, max(0, pos - 1)])
                logits[b, pos, :] = -2.5
                for aa_i in range(len(CANONICAL_AAS)):
                    tok_id = aa_i + 4
                    dist = abs(tok_id - anchor)
                    logits[b, pos, tok_id] = 3.2 - 0.35 * min(dist, 12)
        return hidden, logits

    class FakeMaskedLMModel:
        def __init__(self, dim: int = 64):
            self.dim = dim

        @classmethod
        def from_pretrained(cls, name, **kwargs):
            state["loaded_models"].append(("mlm", name, kwargs))
            return cls(dim=64)

        def to(self, device):
            return self

        def eval(self):
            return self

        def __call__(self, output_hidden_states=False, **inputs):
            state["calls"] += 1
            ids = inputs["input_ids"].numpy().astype(int)
            if ids.ndim == 1:
                ids = ids[None, :]
            hidden, logits = _encode_ids(ids, self.dim)
            h_t = FakeTensor(hidden)
            l_t = FakeTensor(logits)
            return types.SimpleNamespace(
                last_hidden_state=h_t,
                hidden_states=(h_t,) if output_hidden_states else None,
                logits=l_t,
            )

    class FakeT5EncoderModel:
        @classmethod
        def from_pretrained(cls, name, **kwargs):
            state["loaded_models"].append(("t5", name, kwargs))
            return cls()

        def load_state_dict(self, sd):
            return None

        def half(self):
            return self

        def to(self, device):
            return self

        def eval(self):
            return self

        def __call__(self, **inputs):
            state["calls"] += 1
            ids = inputs["input_ids"].numpy().astype(int)
            if ids.ndim == 1:
                ids = ids[None, :]
            hidden, _ = _encode_ids(ids, dim=1024)
            return types.SimpleNamespace(last_hidden_state=FakeTensor(hidden))

    fake_tf = types.ModuleType("transformers")
    fake_tf.AutoTokenizer = FakeTokenizer
    fake_tf.AutoModel = FakeMaskedLMModel
    fake_tf.AutoModelForMaskedLM = FakeMaskedLMModel
    fake_tf.T5Tokenizer = FakeTokenizer
    fake_tf.T5EncoderModel = FakeT5EncoderModel

    fake_hf = types.ModuleType("huggingface_hub")

    def _fake_hf_download(repo_id: str, filename: str, **kwargs) -> str:
        state["hf_downloads"].append((repo_id, filename))
        state["hf_download_kwargs"].append((repo_id, filename, kwargs))
        return f"mock://{repo_id}/{filename}"

    fake_hf.hf_hub_download = _fake_hf_download

    monkeypatch.setitem(sys.modules, "torch", fake_torch)
    monkeypatch.setitem(sys.modules, "torch.nn", fake_nn)
    monkeypatch.setitem(sys.modules, "transformers", fake_tf)
    monkeypatch.setitem(sys.modules, "huggingface_hub", fake_hf)
    yield state
    clear_plm_caches()
    clear_creep_caches()


@pytest.fixture()
def mock_esm_if1_env(monkeypatch: pytest.MonkeyPatch, mock_esm_env):
    """Inject a fast deterministic mock fair-esm + esm.inverse_folding stack for offline ESM-IF1 tests."""
    from protein_pair_compare.inverse_folding import clear_esm_if1_caches
    from protein_pair_compare.plm import CANONICAL_AAS

    clear_esm_if1_caches()
    aa_to_idx = {aa: idx + 4 for idx, aa in enumerate(CANONICAL_AAS)}

    class FakeIfTensor:
        def __init__(self, arr):
            self.arr = np.asarray(arr)

        def to(self, device):
            return self

        def detach(self):
            return self

        def cpu(self):
            return self

        def numpy(self):
            return self.arr

        def transpose(self, d0: int, d1: int):
            axes = list(range(self.arr.ndim))
            axes[d0], axes[d1] = axes[d1], axes[d0]
            return FakeIfTensor(np.transpose(self.arr, axes))

        def __getitem__(self, idx):
            val = self.arr[idx]
            return FakeIfTensor(val) if isinstance(val, np.ndarray) else val

    class FakeAlphabet:
        def get_idx(self, tok: str) -> int:
            return aa_to_idx.get(tok, 24)

    class FakeCoordBatchConverter:
        def __init__(self, alphabet):
            self.alphabet = alphabet

        def __call__(self, batch, device="cpu"):
            coords, _conf, seq = batch[0]
            seq_len = len(seq)
            toks = np.array([[0] + [self.alphabet.get_idx(c) for c in seq] + [2]], dtype=np.int64)
            return (
                FakeIfTensor(coords[None, ...]),
                FakeIfTensor(np.ones((1, seq_len), dtype=np.float32)),
                [seq],
                FakeIfTensor(toks),
                FakeIfTensor(np.zeros((1, seq_len), dtype=bool)),
            )

    class FakeEncoder:
        def forward(self, coords, padding_mask, confidence, return_all_hiddens=False):
            arr = coords.numpy()[0]  # (L, 3, 3)
            seq_len = arr.shape[0]
            ca = np.nan_to_num(arr[:, 1, :], nan=0.0)
            # Deterministic geometry-derived 64D structural embedding (L+2, 1, 64)
            enc = np.zeros((seq_len + 2, 1, 64), dtype=np.float32)
            for i in range(seq_len):
                # Local tangent + radial geometry features (rotation-insensitive norms/steps)
                d_prev = float(np.linalg.norm(ca[i] - ca[max(0, i - 1)]))
                d_next = float(np.linalg.norm(ca[min(seq_len - 1, i + 1)] - ca[i]))
                d_span = float(np.linalg.norm(ca[min(seq_len - 1, i + 3)] - ca[max(0, i - 3)]))
                freqs = np.arange(1, 65, dtype=np.float32) * 0.15
                enc[i + 1, 0, :] = np.sin(freqs * (d_prev + 1.0)) + 0.5 * np.cos(freqs * (d_next + 0.5)) + 0.25 * np.sin(freqs * d_span)
            return {"encoder_out": [FakeIfTensor(enc)]}

    class FakeDecoder:
        def __call__(self, prev_output_tokens, encoder_out=None):
            toks = prev_output_tokens.numpy()  # (1, L+1)
            seq_len = toks.shape[1] - 1
            vocab = 32
            # Return shape (B, V, L_out) matching fair-esm GVPTransformerDecoder
            logits = np.full((1, vocab, seq_len + 1), -2.5, dtype=np.float32)
            for i in range(seq_len):
                # Favor the native residue encoded at prev_output_tokens[0, i+1] (plus close neighbors)
                target_tok = int(toks[0, i + 1])
                for aa_idx in range(len(CANONICAL_AAS)):
                    tid = aa_idx + 4
                    dist = abs(tid - target_tok)
                    logits[0, tid, i] = 3.5 - 0.55 * min(dist, 10)
            return FakeIfTensor(logits), {}

    class FakeIf1Model:
        def __init__(self):
            self.encoder = FakeEncoder()
            self.decoder = FakeDecoder()

        def to(self, device):
            return self

        def eval(self):
            return self

    fake_esm = types.ModuleType("esm")
    fake_esm.pretrained = types.SimpleNamespace(
        esm_if1_gvp4_t16_142M_UR50=lambda: (FakeIf1Model(), FakeAlphabet())
    )
    fake_if_pkg = types.ModuleType("esm.inverse_folding")
    fake_if_util = types.ModuleType("esm.inverse_folding.util")
    fake_if_util.CoordBatchConverter = FakeCoordBatchConverter
    fake_if_pkg.util = fake_if_util
    fake_esm.inverse_folding = fake_if_pkg

    fake_pyg = types.ModuleType("torch_geometric")
    fake_biotite = types.ModuleType("biotite")
    fake_biotite_struct = types.ModuleType("biotite.structure")
    fake_biotite.structure = fake_biotite_struct

    monkeypatch.setitem(sys.modules, "esm", fake_esm)
    monkeypatch.setitem(sys.modules, "esm.inverse_folding", fake_if_pkg)
    monkeypatch.setitem(sys.modules, "esm.inverse_folding.util", fake_if_util)
    monkeypatch.setitem(sys.modules, "torch_geometric", fake_pyg)
    monkeypatch.setitem(sys.modules, "biotite", fake_biotite)
    monkeypatch.setitem(sys.modules, "biotite.structure", fake_biotite_struct)
    yield mock_esm_env
    clear_esm_if1_caches()
