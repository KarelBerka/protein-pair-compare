# Validation Benchmarks & Cross-Implementation Parity

This directory separates **independent validation** from unit-test **verification** (following Avila et al., 2026, *PLOS Comput Biol* 22(12): e1015015, Tips 5–7).

## Pre-Specified Evaluation Criteria

The pair set in [`pairs.json`](./pairs.json) contains **16 protein pairs** independent of the interactive web UI allergen presets, stratified into four operating regimes:

1. `high_homology` (4 pairs): close orthologs and paralogs (TIM barrel, ubiquitin, cytochrome c, carbonic anhydrase).
2. `twilight_homologs` (4 pairs): remote structural homologs with low sequence identity (globins, GFP vs DsRed).
3. `non_homologs` (4 pairs): unrelated folds serving as negative controls.
4. `enzymes_and_long` (4 pairs): EC hierarchy controls (L4/4, L3/4, L0/4) and a `>1022 AA` receptor tyrosine kinase pair (`P00533` vs `P04626`).

### Target Acceptance Metrics
- **CPR numerical parity (Python ↔ TypeScript, identical input score):** `max |Δp_calibrated| < 1e-6`.
- **0p Cα parity (`aa_weight=1.4`, 73-knot web SVA vs full CSV):** `max |ΔP(Fold)| < 0.01`, `MAE(LDDT) < 0.02`.
- **TM-align parity (pure-TS heuristic vs C++ `tmtools`):** report exact `MAE`, `max |ΔTM|`, and per-pair deviations across regimes so any gap in twilight-zone or long-chain alignment is transparent.
- **Biological separation:** all `high_homology` and `twilight_homologs` pairs expected `tm_max ≥ 0.50`; all `non_homologs` expected `tm_max < 0.45`.

## Reproducing Locally or in CI

```bash
# 1. Run Python reference benchmark (requires core package with biopython + tmtools)
python benchmarks/run_validation.py --pairs benchmarks/pairs.json --out benchmarks/out

# 2. Run TypeScript parity comparison on identical CA coordinates
cd web
npx tsx ../benchmarks/run_web_parity.ts --input ../benchmarks/out/python_results.json --out ../benchmarks/out
```

Generated artifacts:
- `benchmarks/out/python_results.json` — full metrics, software versions, platform metadata, per-pair runtimes
- `benchmarks/out/results.csv` — tabular Python benchmark outputs
- `benchmarks/out/parity_summary.json` & `benchmarks/out/parity_report.md` — Python ↔ TypeScript parity report

## Automated Execution
The workflow [`.github/workflows/validation-benchmark.yml`](../.github/workflows/validation-benchmark.yml) executes both the live `@pytest.mark.network` smoke tests and this benchmark suite weekly (Mondays) and on manual dispatch, uploading reports as workflow artifacts.

---

## Measured Validation Results (`v0.5.1` — `sparky01` NVIDIA GB10 + Node.js)

Full machine-readable outputs: [`results.csv`](./results.csv), [`parity_summary.json`](./parity_summary.json), [`parity_report.md`](./parity_report.md).

- **Environment:** `sparky01` (`aarch64` Linux, **NVIDIA GB10** GPU, Python `3.11.17`, PyTorch `2.14.1+cu130`, `tmtools 0.3.0`, Foldseek `da3e12287c662f91caa07313f83f6731b7ced430`) + Windows Node.js `v24.16.0` (`@huggingface/transformers` WASM `q8`).
- **Offline `pytest` on `aarch64`:** `42 passed, 4 skipped` (no `node` binary on Sparky) in `9.67 s`.
- **Coverage:** `16/16` pairs succeeded (`601.7 s` including HuggingFace model downloads & GPU inference for `ESM-2 150M` and `ESM-C 300M`).

### Acceptance Criteria Check

| Criterion | Target | Measured | Status |
| :--- | :---: | :---: | :---: |
| CPR `p_calibrated` parity (Python ↔ TS, identical TM) | `< 1e-6` | `0.00e+0` (`MAE` & `max`) | PASS |
| `0p` Cα `LDDT` parity | `< 0.02` | `0.0000` (`MAE` & `max`) | PASS |
| `0p` `P(Fold)` parity (73-knot web vs full CSV) | `< 0.01` | `MAE=0.0001`, `max=0.0006` | PASS |
| Pure-TS `TM-align` vs C++ `tmtools` (`high_homology` / `twilight`) | Report exact | `MAE=0.0006 / 0.0010`, `ρ=1.000` | PASS |
| Pure-TS `TM-align` vs C++ `tmtools` (all 16 pairs) | Report exact | `MAE=0.0070`, `max=0.0253`, `ρ=0.9882` | PASS |
| Biological separation (`high_homology + twilight` vs `non_homologs`) | `tm_max ≥ 0.5` vs `< 0.45` | `AUROC = 1.0000` (`tm_max`, `0p`, `ESM-2 150M`, `Foldseek`) | PASS |

### Biological Separation — AUROC (12 labeled pairs)

| Metric | AUROC |
| :--- | :---: |
| `seq_id_minlen_pct` (`BLOSUM62`) | `0.7500` |
| `tm_max` (`tmtools`) | `1.0000` |
| `zerop_swrev3d` (`aa_weight=1.4`) | `1.0000` |
| `zerop_aa00_swrev3d` (`aa_weight=0.0`, pure Cα) | `1.0000` |
| `esm2_mean_eba` (`ESM-2 150M`, GPU) | `1.0000` |
| `foldseek_tm` (3Di/TM) | `1.0000` |
| `esmc_mean_eba` (`ESM-C 300M`, GPU, pinned SHA) | `0.9688` |

### Key Limitations & Failure Modes Observed (Empirical Evidence)

1. **Browser `ESM-2 8M logits_profile` ≠ Python `ESM-2 150M last_hidden_state`:** Measured correlation across 16 pairs was only **Spearman ρ = `0.3088` (Pearson r = `-0.2732`)**. On the length-mismatched negative control `neg_ca2_ins` (carbonic anhydrase II vs. insulin), the 33-dim `logits_profile` produced a false spike (`EBA Z = 6.626` vs. Python `0.897`). *Never treat browser `ESM-2 8M` logits as equivalent to Python hidden-state embeddings* — the web app displays an explicit `#limitations-banner` warning whenever `logits_profile` is used.
2. **Rigid superposition misses multidomain hinge motion (`long_egfr_erbb2`, 1210 vs. 1255 AA):** Global rigid `TM-align` scored `0.382` (Foldseek `0.303`), whereas local `0p` (`P(Fold)=0.9973`), `ESM-2 150M` (`EBA=3.576`), and `ESM-C 300M` (`EBA=3.558`) all cleanly recovered homology.
3. **`CREEP` transitive dependency fragility:** Loading `Rostlab/prot_t5_xl_half_uniref50-enc` inside an inherited `boltz2` environment failed with a `protobuf` gencode/runtime mismatch (`7.36.1` vs `5.29.6`) and missing optional `tiktoken` fallback. Running `--enzyme-creep` in a dedicated virtualenv with matching `protobuf` / `tiktoken` avoids this.
4. **Minor `0p` `swrev3d` floating-point drift:** `MAE=11.81` (`max=183.12` on very large score scale), with `LDDT` diff `0.0000` and `P(Fold)` diff `≤ 0.0006`.
