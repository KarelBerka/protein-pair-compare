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
