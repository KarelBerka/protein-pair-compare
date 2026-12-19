# Changelog

All notable changes to **protein-pair-compare** are documented in this file.
Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.5.1] — 2026-12-19

Audit and hardening release addressing Avila et al. (2026), *Ten quick tips for releasing trustworthy bioinformatics tools built with artificial intelligence* (*PLOS Comput Biol* 22(12): e1015015):

### Fixed
- **Conformal Protein Retrieval (LTT FDR):** Fixed fixed-sequence testing bug in both `conformal.py` and `web/src/bio/conformal.ts` so testing stops immediately at the first failing non-empty threshold (returning `inf` / `passes_fdr=False` when top threshold fails).
- **Python ↔ TypeScript CPR parity:** Unified FNR quantile formula and built-in 400-point calibration grid (deterministic 32-bit Knuth hash) so CLI and Web yield identical values on identical inputs.

### Added
- **Illustrative vs. empirical CPR distinction:** Added `is_empirical` flag, renamed default prior clearly to `illustrative_parametric_prior (...; non-empirical)`, and added optional empirical `.csv` upload (`#conformal-cal-file`) in the web app.
- **Dependency security pinning:** Pinned immutable HuggingFace commit SHAs for ESM-C (`PLM_MODEL_REVISIONS`) and CREEP (`CREEP_HF_REVISION`); unpinned custom ESM-C repos require explicit `--trust-remote-code` / `trust_remote_code=True`.
- **Transparent web UI limitations:** Dynamic `#limitations-banner` warning on `>1022 AA` truncation, 33-dim `logits_profile`, and illustrative CPR prior; added collapsible **Scope & Known Limitations** card.
- **Stronger CI & test suites:** Cross-platform CI (`ubuntu`, `windows`, `macos`), offline `web` unit tests (`npm run test:unit`) gating both CI and GitHub Pages deploy, offline edge-case tests, and live `@pytest.mark.network` smoke tests.
- **Validation benchmark suite (`benchmarks/`):** 16 independent non-preset protein pairs with Python & TypeScript parity scripts and weekly GitHub Actions benchmark workflow.
- **Governance & reproducibility:** Added `CONTRIBUTING.md` (crediting Natálie Housková, Program Badatel, Palacký University Olomouc), `SECURITY.md`, `CHANGELOG.md`, `Dockerfile`, and expanded `README.md` with motivation, scope/testable claims, limitations, and life-cycle/deprecation policy.

## [0.5.0] — 2026-12-13
- Added zero-parameter `0p` Cα structural alignment + SCOPe40 SVA/CRC calibration (Python & Web).
- Added Conformal Protein Retrieval (`CPR`) layer (Python & Web).
- Added opt-in `ESM-IF1` 3D backbone inverse folding (`[inverse-folding]` extra).
- Added symmetric Protein B-axis 1D profiles and similarity-threshold color coding.
- Added automatic protein name/organism extraction from PDB/mmCIF headers and UniProt.
- Added English-first CZ/EN language switcher and metric explanation bubbles in the web app.

## [0.4.0] — 2026-12-12
- Added multi-backbone pLM aliases (`ESM-2`, `ESM-C`, `ProstT5`), zero-shot `ΔLLR`, and opt-in enzyme / `CREEP` layer.
- Added complete DOI-linked method references across package, reports, notebook, README, and web app.

## [0.3.0] — 2026-12-11
- Refactored into modular Python package (`src/protein_pair_compare`), CLI, synchronized PDBe-KB + Mol\* HTML report, CI, and static web app (`web/`) deployed via GitHub Pages.

## [0.2.1] — 2026-12-09
- Translated entire repository, notebook, and PDBe-KB viewer to English.

## [0.2.0] — 2026-12-08
- Fixed analysis edge cases, added PDBe-KB sequence viewer, DSSP/RSA annotations, and full-atom 3D view.
