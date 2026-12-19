# Contributing to `protein-pair-compare`

Thank you for your interest in improving **protein-pair-compare**. This project follows the lifecycle and trustworthiness recommendations of Avila et al. (2026), *Ten quick tips for releasing trustworthy bioinformatics tools built with artificial intelligence* (*PLOS Computational Biology* 22(12): e1015015, [doi:10.1371/journal.pcbi.1015015](https://doi.org/10.1371/journal.pcbi.1015015)).

## Contributors

- **Karel Berka** (Palacký University Olomouc, Department of Physical Chemistry) — lead author, architecture, statistical/structural methods, and maintenance.
- **Natálie Housková** (Program Badatel, Palacký University Olomouc) — student researcher, allergen cross-reactivity benchmark design, biological curation, and validation workflows.

## Local Development Setup

### Python package (core, without PyTorch)
```bash
pip install -e ".[dev]"
ruff check src tests
pytest -v -m "not network"
```

### Live integration tests & validation benchmarks
```bash
pytest -v -m network
python benchmarks/run_validation.py --pairs benchmarks/pairs.json --out benchmarks/out
```

### Static web application (`web/`)
```bash
cd web
npm ci
npm run test:unit   # offline unit tests & Python/TS CPR parity check
npm run test:bio    # live AlphaFold/UniProt + ESM-2 ONNX integration test
npm run build       # TypeScript strict check + Vite production bundle
```

## AI-Assisted Contributions & Review Policy

AI coding assistants (e.g., Google Antigravity / Gemini, Claude, Codex, Copilot) may be used to accelerate prototyping, refactoring, and test generation, provided contributors follow these rules:

1. **Transparent disclosure:** Note in your Pull Request description if AI tools generated or substantially modified code, documentation, or citations.
2. **Human verification required:** All statistical assumptions, biological interpretations, dependency pins, default thresholds, and bibliographic DOIs must be verified by a human against primary sources and official documentation before merge.
3. **Separate verification from validation:** Confirm unit tests pass *and* check scientific behavior on representative real data (see [`benchmarks/README.md`](benchmarks/README.md)).
4. **Scope discipline:** Avoid adding speculative features that lack offline tests, clear documentation of limitations, and maintenance ownership.

## Reporting Bugs & Suggesting Features

Please open an issue at [GitHub Issues](https://github.com/KarelBerka/protein-pair-compare/issues) with:
- Command / URL / browser version and OS
- Protein identifiers or minimal anonymized `.pdb`/`.cif` input
- Expected vs. observed output and full traceback (if applicable)

For security vulnerabilities, see [`SECURITY.md`](SECURITY.md).
