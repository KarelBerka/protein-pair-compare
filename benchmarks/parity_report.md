# Python vs. TypeScript Parity & Validation Report (0.5.1)

- **Pairs evaluated:** 16
- **Compute env:** Python 3.11.17 / PyTorch 2.14.1+cu130 / GPU: NVIDIA GB10 / Foldseek: da3e12287c662f91caa07313f83f6731b7ced430 / Node.js v24.16.0

## Cross-Implementation Parity (Python ↔ TypeScript)

| Metric | MAE | Max Abs Diff | Spearman ρ |
| :--- | :---: | :---: | :---: |
| TM-score (`ts` vs `tmtools`) | 0.0070 | 0.0253 | 0.9882 |
| 0p `swrev3d` | 11.81 | 183.12 | — |
| 0p Cα `LDDT` | 0.0000 | 0.0000 | — |
| 0p `P(Fold)` (73-knot vs full CSV) | 0.0001 | 0.0006 | — |
| CPR `p_calibrated` (identical TM) | 0.00e+0 | 0.00e+0 | — |
| Web `ESM-2 8M logits` vs Py `ESM-2 150M` EBA | — | — | 0.3088 (Pearson r=-0.2732, n=16) |

## TM-score Parity by Category

| Category | n | MAE | Max Abs Diff | Spearman ρ |
| :--- | :---: | :---: | :---: | :---: |
| `twilight_homologs` | 4 | 0.0010 | 0.0030 | 1.0000 |
| `high_homology` | 4 | 0.0006 | 0.0023 | 1.0000 |
| `non_homologs` | 4 | 0.0152 | 0.0253 | 0.8000 |
| `enzymes_and_long` | 4 | 0.0111 | 0.0235 | 0.8000 |

## Biological Separation — AUROC (homologs vs. non_homologs)

| Metric | AUROC |
| :--- | :---: |
| `seq_id_minlen_pct` | 0.7500 |
| `tm_max` | 1.0000 |
| `zerop_swrev3d` | 1.0000 |
| `zerop_aa00_swrev3d` | 1.0000 |
| `esm2_mean_eba` | 1.0000 |
| `esmc_mean_eba` | 0.9688 |
| `foldseek_tm` | 1.0000 |

## Per-Pair Results

| Pair ID | Category | Py TM | TS TM | ΔTM | Foldseek TM | Py 0p P(Fold) | TS 0p P(Fold) | Py ESM2 EBA | Web ESM2 EBA | Py ESMC EBA |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `globin_hba_hbb` | twilight_homologs | 0.9181 | 0.9179 | -0.0002 | 0.9229 | 0.9963 | 0.9964 | 3.487 | 1.291 | 3.685 |
| `globin_mb_hbb` | twilight_homologs | 0.9027 | 0.9026 | -0.0001 | 0.9141 | 0.9963 | 0.9963 | 3.095 | 1.035 | 3.041 |
| `globin_mb_leghem` | twilight_homologs | 0.7691 | 0.7661 | -0.003 | 0.7514 | 0.996 | 0.9961 | 2.775 | 0.891 | 2.654 |
| `gfp_dsred_distant` | twilight_homologs | 0.9081 | 0.9091 | 0.001 | 0.9101 | 0.9965 | 0.9966 | 2.035 | 0.916 | 1.385 |
| `tim_human_yeast` | high_homology | 0.9824 | 0.9824 | 0 | 0.9805 | 0.9973 | 0.9973 | 4.075 | 1.419 | 4.24 |
| `ubq_human_yeast` | high_homology | 0.8314 | 0.8291 | -0.0023 | 0.8151 | 0.9973 | 0.9973 | 3.891 | 2.441 | 3.541 |
| `cyto_c_human_horse` | high_homology | 0.999 | 0.999 | 0 | 0.9993 | 0.9965 | 0.9966 | 4.359 | 1.527 | 4.619 |
| `ca_isoforms` | high_homology | 0.9794 | 0.9794 | 0 | 0.9815 | 0.9973 | 0.9973 | 3.981 | 1.293 | 4.743 |
| `neg_mb_ubq` | non_homologs | 0.2776 | 0.2986 | 0.021 | 0.0771 | 0.0032 | 0.0032 | 1.403 | 1.128 | 0.964 |
| `neg_gfp_lyz` | non_homologs | 0.3542 | 0.3616 | 0.0074 | 0.0442 | 0.0028 | 0.0024 | 0.886 | 1.086 | 2.176 |
| `neg_ca2_ins` | non_homologs | 0.2877 | 0.2624 | -0.0253 | 0.0588 | 0.0014 | 0.002 | 0.897 | 6.626 | 1.19 |
| `neg_tim_cytc` | non_homologs | 0.372 | 0.379 | 0.007 | 0.0947 | 0.0024 | 0.0022 | 1.172 | 0.619 | 1.058 |
| `enz_ldha_ldhb` | enzymes_and_long | 0.9955 | 0.9955 | 0 | 0.9953 | 0.9973 | 0.9973 | 4.275 | 1.473 | 4.476 |
| `enz_trypsin_elastase` | enzymes_and_long | 0.9465 | 0.9459 | -0.0005 | 0.9221 | 0.9968 | 0.9969 | 4.243 | 1.596 | 3.559 |
| `enz_diff_class` | enzymes_and_long | 0.395 | 0.3744 | -0.0205 | 0.2205 | 0.0467 | 0.0467 | 1.125 | 2.371 | 1.354 |
| `long_egfr_erbb2` | enzymes_and_long | 0.382 | 0.4055 | 0.0235 | 0.3027 | 0.9973 | 0.9973 | 3.576 | 1.225 | 3.558 |
