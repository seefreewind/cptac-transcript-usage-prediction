# Real predictor-only numerical audit

Date:2026-11-28. Scope: all3,116 frozen genes, ten cancers, Literal A/B, plus every applicable case deletion. No protein outcomes were read. The process installed an open-file audit hook that rejects the protein-matrix path; only RNA isoforms, CNV, purity, annotations and frozen historical case-membership metadata were used. Protein-dependent complete-case support was reused as frozen metadata, not reconstructed from protein values. Thus support is conditioned upon, not independently revalidated against outcomes.

## Coverage and support

| Cancer | Complete cases A | Complete cases B | Active-case union | Max condition A | Max condition B | Different A/B masks |
|---|---:|---:|---:|---:|---:|---:|
| BRCA | 80–109 | 80–109 | 109 | 14.9444 | 5.4451 | 14 |
| CCRCC | 73–103 | 73–103 | 103 | 16.6473 | 5.6567 | 6 |
| COAD | 71–95 | 71–95 | 95 | 16.6141 | 4.2018 | 16 |
| GBM | 71–98 | 71–98 | 98 | 13.3771 | 5.4067 | 10 |
| HNSCC | 72–107 | 72–107 | 107 | 15.3878 | 6.6802 | 6 |
| LSCC | 97–107 | 97–107 | 107 | 17.0095 | 5.0704 | 2 |
| LUAD | 89–108 | 89–108 | 108 | 14.2801 | 4.5068 | 2 |
| OV | 71–78 | 71–78 | 78 | 14.8023 | 4.4701 | 25 |
| PDAC | 73–105 | 73–105 | 105 | 13.0581 | 5.8912 | 0 |
| UCEC | 71–86 | 71–86 | 86 | 13.3453 | 7.1391 | 7 |


There are 62,320 full designs and 6,186,123 informative within-gene case-deletion designs. An additional 20,949 active-case deletions remove a case outside the gene's mask and leave its geometry unchanged. Case unions are the A/B union for that cancer; they do not assert identical A/B gene-level case support. Exact historical A-only/B-only/shared IDs determine each mask. There are 88 gene–cancer pairs with differing A/B case supports; numerical counts and A-only/B-only gene-case entry totals are in qc/AGGREGATE_DIAGNOSTICS.json. Identical case counts do not imply identical IDs. Predictor-only NPZ caches preserve these IDs and masks. Every combination contains exactly the same frozen3,116 genes. Minimum complete-case count is 71.

## Frozen boundaries

Let epsilon=2.220446049250313e-16, m=max(n,p), tau=m epsilon s_max, and kappa=s_max/s_min for the identical standardized design. Numerical rank counts singular values greater than tau. The screening indicator is [64m epsilon/(1−64m epsilon)]kappa. REGULAR means indicator≤1e-10; MODERATE means1e-10<indicator≤1e-8; HIGH means indicator>1e-8 while rank margin s_min/tau>10; NEAR_RANK_THRESHOLD takes priority when margin≤10. Any SD, raw-P residual-RSS or rank margin≤10 is separately flagged as approaching its historical threshold.

These machine-precision/size-based rules were frozen before the real audit in config/FROZEN_GEOMETRY_RULES.json. The indicator is a conservative screening heuristic, not a rigorous bound on partial-R² error. It is checked against high-precision calculations and cannot certify arbitrary responses with nearly zero restricted RSS. The new response guard is specified separately; real outcomes were not inspected to apply it.

## Results

All62,320 full designs are REGULAR and rank5. Maximum full-design condition number is 17.0094792238; maximum after any informative deletion is 18.4951317545. Maximum screening indicators are 2.5864e-11 and 2.78602e-11. All deletions remain rank5. There are **zero** near-threshold full designs, zero near-threshold deletions and zero numerical eligibility failures.

The smallest full/deletion rank margins are 2.47449e+12/2.29719e+12; raw-P residual-RSS threshold ratios are 2.28593e+09/8.81402e+08; SD threshold ratios are 4982/3014.86. Minimum raw-P residual variances (RSS/n) are 2.28589e-09/8.81397e-10. These raw-scale values must not be confused with standardized-P residual variances in the synthetic adjudication.

Geometry-only selection of the three largest-condition full designs and the smallest P-residual threshold margin per cancer/representation produced 80 distinct high-precision checks (overlap deduplicated). All passed. Largest double/MP100 M0 subspace gap is 3.1647e-15; largest P-unit-vector gap is 1.78687e-15. MP50/MP100 geometry was also compared. These are targeted independent numerical checks, not a high-precision recomputation of every real design or any real outcome.

The three historical problem designs have conditions approximately1.90e10,1.90e12 and1.90e13. They lie far outside the real predictor region observed here. Their numerical discrepancy cannot be assumed to explain the historical Type-I errors in regular simulation designs. No genes were deleted to obtain these audit results. Predictor numerical eligibility passes; outcome-dependent RSS eligibility and real-data bootstrap validity remain untested.

## Reproduction

code/launch_real.py runs code/real_designs.py with one-thread arithmetic and hash-checked per-cancer checkpoints. REAL_DESIGN_NUMERICAL_AUDIT.tsv supplies full singular spectra and worst-deletion spectra, worst-case IDs, rank and residual-variance margins. Per-cancer *_failures.tsv contain NO_RECORDS when empty. The audit took351.685 seconds and peaked at623,132,672 bytes RSS. Its output does not change any historical estimator.
