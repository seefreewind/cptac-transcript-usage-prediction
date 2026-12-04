# Prospective independent confirmation — frozen, not executed

Version:HC2_RADEMACHER_V2. Date:2026-11-28. Configuration SHA256:`4d76ba3a2de8c1921b64d5ed2810ce58f2af93379d06bb66866c2371bb1e1c14`. Execution requires a subsequent human decision. All Phase1B1, real-data-bootstrap, CV, manuscript and public-archive authorizations remain FALSE.

## Primary design

Exactly the original26 qualification cells:13 DGPs×Literal A/B,12 synthetic genes each,90 cases except the frozen E_real_masks support. Preserve historical distributions, effect-free null generation, errors, masks, statistic and historical panel-selection rule. DGP definitions are the unchanged old engine source with SHA256 `d7d2aaa1f4f04cd7f8952af6cb51e587f3cedd1d19d52a17a5aaf8296d698f57` and old frozen plan `ca85642f847611a71fda6eb3f0292bda10e92251921b66de323c92c4f1abda5d`. A future driver must load those definitions without editing historical files, substituting the new RNG seed mapping and Version2 kernel in memory.

1. A_normal
2. B_fitted
3. B_purity
4. B_RNA
5. C_rho025
6. C_rho070
7. D_skew
8. D_t3
9. D_mixture
10. E_real_masks
11. F_high_leverage
12. F_collinear
13. F_nearconstant

The scientific gene target remains the frozen3,116 genes. The primary historical qualification panel is12 genes; passing it cannot establish statistical calibration for all3,116 genes,20 real design combinations or every missingness pattern. A thirteen-scenario×twenty-combination×3,116-gene expansion has260 cells and is a separate, much larger resource projection, not a silent change to this26-cell design.

## Randomness and fixed sample sizes

New master seed2026112803. NumPy SeedSequence keys: design [master,10,scenario_index]; synthetic outcome [master,1101,scenario_index,outer_index]; shared weights [master,1102,scenario_index,outer_index]. The complete inner weight matrix is generated from that outer weight stream with rows indexed by inner replicate and columns by stable case ID. A/B reuse it. Scenarios and outer replicates have independent streams. A future multicancer extension must add a stable cancer index to the key; it is not part of these26 historical cells. No historical development or independent-qualification stream is reused.

N_outer=2,000 and B_inner=1,999, fixed once. At true rejection probability.05, outer Monte Carlo SE is.0048734 and approximate95% half-width.00955. The initial precision target.01 requires about1,825 outer trials, rounded prospectively to2,000. Inner p-value MCSE near.05 is also approximately.0048734 with2,000 denominator and resolution.0005; a target.005 requires at least1,900 draws/denominator, rounded prospectively. These are planning approximations; report exact Wilson intervals on realized counts, not normal intervals alone. Neither quantity establishes biological validity or removes finite inner-MC randomness.

## Unchanged qualification gates

For each outer synthetic outcome use T=mean gene partial R² with the fixed panel denominator. Compute p=(1+#{T*≥T})/(B+1), reject when p≤.05. Report rate and per-cell95% Wilson interval. Require Wilson upper≤.12, Wilson lower≤.075 and Wilson upper≥.025. These are the original permissive inflation/conservatism screens, not equivalence to exactly5% or familywise guarantees. All26 cells must pass.

For central95% bootstrap null-reference coverage, use the historical quantile/interpolation rule and count whether the observed null statistic falls inside the central null interval. Require Wilson lower≤.95 and upper≥.90. Preserve the old definition even though it is a reference-interval diagnostic, not confidence-interval coverage for a biological effect. Zero numerical failures are allowed. Record mean, median,95%/99% null quantiles, empirical p-values, Monte Carlo uncertainty and failures without dropping draws or genes. Shared-weight dependence checks and A/B stream checks remain diagnostic prerequisites; do not reselect a method on them.

If any cell or numerical prerequisite fails, terminate the current candidate application. Do not increase N/B, change thresholds, choose a runner-up method, revise masks or omit a scenario. Hard resource interruption resumes the same planned trials; it is not a statistical pass or fail. A later all-pass conclusion would be Version2 conditional qualification only; all old failures must remain reported.

## Execution and checkpoint specification

One arithmetic thread; stream inner outcomes in blocks of at most25; store summaries/counts and full random seed indices. Atomic checkpoints every50 outer trials, with config, engine/kernel, input-mask and completed-block hashes. Resume only matching hashes, with exact remaining outer indices; never skip an invalid trial. Validate first resumed block against deterministic seed replay. Three-GiB memory stop and four-hour wall budget are frozen; a resource stop preserves incomplete cells as NA. No trial-dependent extension of the budget or simulation count is permitted.

The present phase implemented the kernel and deterministic timing checks, not a new expanded statistical runner or any of these2,000×1,999 confirmation trials. Before future execution, review this design, implement a thin runner against the pinned engine, verify seed/mask equivalence and checkpoint replay, and obtain explicit authorization. The 26-cell candidate design is feasible within the planning budget; the full260-cell extension is not under the current implementation.

## Statistical interpretation boundaries

The analytic gene-level null reference is Beta(1/2, df_M1/2), with mean 1/(df_M1+1), for one added regressor under fixed, full-rank design and independent homoscedastic Gaussian errors. It is an assumption-based finite-sample reference. The mean observed partial R² minus the mean gene-specific analytic reference can remain a **descriptive analytic null-excess sensitivity**, retaining negative values and actual residual degrees of freedom. It is not empirical error calibration or an unbiased biological effect.

A synthetic empirical null describes the specified artificial data-generating process. A future real-data conditional null would condition on observed designs, masks, restricted fits/residuals and the selected stability set. Neither is the unconditional sampling distribution of the observed biological effect. Central 95% or99% null-reference intervals are not confidence intervals for that effect. Existing observed-effect Jackknife/Hartung–Knapp intervals retain their original meaning and are not replaced here.

Shared case weights preserve, in expectation conditional on the adjusted residuals, the within-case cross-gene second-moment products on intersecting masks: E[(a_gi W_i)(a_hi W_i)]=a_gi a_hi. This is a statement about adjusted residuals and verified second-order structure; it does not reproduce the full joint residual distribution, MNAR mechanisms, across-case dependence or uncertainty from selecting S2_DS3116. HC2 scales residuals and thus does not exactly preserve the unadjusted residual covariance. A/B share weights by stable case ID; differing case supports do not become paired estimates merely because gene membership is identical.

Any future REML calibration using fixed observed cancer-level Jackknife SEs and re-estimating tau² in every draw is **conditional calibration**. An equal-weight ten-cancer mean must also be reported. Missing cancer estimates must remain unavailable; a six-cancer substitute is not acceptable. This phase computes neither statistic from real protein outcomes. No inference about causality, isoform-specific protein abundance, protein functional loss or external predictive improvement is supported.
