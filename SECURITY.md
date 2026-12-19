# Security Policy

## Supported Versions

| Version | Supported |
| :--- | :---: |
| `0.5.x` | Yes |
| `< 0.5.0` | No (please upgrade) |

## Reporting a Vulnerability

Please report security issues privately by emailing **karel.berka@upol.cz** (rather than opening a public issue) with a clear description, reproduction steps, and affected component (`python` package, `web/` app, or CI workflows).

## Supply-Chain & Model-Loading Safeguards

- **Pinned remote-code models:** Built-in HuggingFace ESM-C aliases (`esmc-300m`, `esmc-600m`) requiring `trust_remote_code=True` are pinned to immutable commit SHAs in `PLM_MODEL_REVISIONS`. Unpinned custom ESM-C repositories are **refused by default** unless the user explicitly passes `trust_remote_code=True` (`--trust-remote-code`).
- **Pinned CREEP checkpoints:** Pretrained weights downloaded from `jsunn-y/CARE_pretrained` are pinned to an immutable commit SHA (`CREEP_HF_REVISION`) and loaded with `torch.load(..., weights_only=True)`.
- **Browser app isolation:** The static web app runs 100% client-side in the browser with no backend server and no user credential storage. All external fetches go directly over HTTPS to public scientific repositories (UniProt, AlphaFold DB, RCSB PDB, Hugging Face).
- **Web lockfile:** JavaScript dependencies are pinned via `web/package-lock.json` and installed with `npm ci` in CI and GitHub Pages builds.
