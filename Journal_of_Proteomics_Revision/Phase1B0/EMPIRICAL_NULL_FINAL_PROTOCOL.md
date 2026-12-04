# Empirical null final protocol — Phase1B0 frozen specification

Status: **LIMITED_REDESIGN; NOT AUTHORIZED FOR REAL-OUTCOME EXECUTION**. Qualified primary method: **NONE**. Diagnostic candidate: **HC2_Rademacher**. This document records the final B0 specification and its failed qualification; it does not authorize Phase1B1.

## Frozen target and provenance

Target S2_DS3116; label POST_HOC_NUMERICAL_STABILITY_SENSITIVITY. Membership SHA256 `b8f5c7505d333820f37b3cbcc8a1d2310a082077e0baff2514df49dae0a03206`; canonical sorted-ID SHA256 `a18942db86d91d3e4f14445e62c0e17dbba03a297b09ed942e6a15c41f09a213`. Original S2=3,126 and its unavailable inferences remain unchanged. Conditioning on the selected stability membership does not account for selection uncertainty; an empirical null would not remove it. No result-based gene removal or substituted population is allowed. Config hash: `ca85642f847611a71fda6eb3f0292bda10e92251921b66de323c92c4f1abda5d`. FROZEN_PLAN.json was saved before outcome simulation. Its development/qualification counts, random seeds, selection rule and gates remain unchanged.

## Conditional null-generation algorithm

For each cancer and representation, align cases by exact ID and retain every gene-specific complete-case mask. M0 contains intercept, log2(G), WES purity and CNV. M1 adds the principal-transcript proportion. Fit M0 on each gene's own mask, retaining fitted values, residuals and M0 leverage. Use HC2 `e/sqrt(1-h)` or HC3 `e/(1-h)` as specified by a method frozen before any real-outcome inference.

Generate `Ystar_gi = fitted0_gi + adjusted_residual_gi * W_ci`. One weight vector is shared by all genes and A/B at the same cancer-case ID; cancers and bootstrap rows have independent RNG keys. Different representations retain their own restricted fitted values/residuals and own masks. Never generate independent gene weights for primary inference. Do not center or normalize the sampled weights afterward. No leverage clipping, residual winsorization, outcome imputation or dynamic gene omission is allowed.

Rademacher takes−1/+1 with probabilities1/2. Mammen takes(1−sqrt5)/2 with probability(sqrt5+1)/(2sqrt5), and(1+sqrt5)/2 with the complementary probability. Both have mean0 and variance1; third/fourth moments are0/1 and1/2 respectively. Reusing the same uniform draws across methods is a common-random-number comparison device; it does not make rows or cancer streams dependent.

Refit M0 and M1 for every generated dataset on the unchanged design. The B0 engine uses fixed-design QR projections and the orthogonalized added column, algebraically equivalent to these two fits in regular designs. Thirty explicit SVD/lstsq checks passed in regular designs. The additional near-rank audit found discrepancies exceeding1e-8 in3 extremely ill-conditioned accepted designs. No fallback was added after seeing these failures. This implementation is therefore **not qualified for real designs near the numerical rank boundary**. Preserve unavailable results and stop affected inference on any design or outcome failure; do not remove genes.

## Statistics and uncertainty

For each cancer/representation/draw, average partialR² over exactly3,116 genes. Save the empirical null mean, median,95th and99th percentiles, central reference limits, failure count and Monte Carlo error. Use the upper-tail Monte Carlo P value `(1+#(Tstar>=Tobs))/(B+1)`; never report zero P values. The plus-one correction does not turn an approximate wild-bootstrap null into an exact finite-sample test. The empirical reference95% interval describes null statistics and is **not** a95% CI for the observed effect. Raw minus empirical-null mean, if ever authorized, is a model-conditional reference contrast, not an unbiased biological effect.

Produce the equal-weight ten-cancer average. For a separate conditional REML statistic, hold the observed Phase1A_R cancer Jackknife SE fixed, reestimate tau² for each null draw, and apply the same full ten-cancer estimator to every draw. Do not recompute or replace an unavailable observed SE, silently drop a cancer, or call this an unconditional sampling distribution. Both A/B use their original SE vectors and original supports. A common random stream does not justify calling different original case supports paired.

## Frozen qualification and actual outcome

Development:120 independent outcome draws per13 scenarios, all4 methods, B199,12 genes, N90 except real-mask OV panel. Eligible only if all26 scenario×A/B cells pass. Selection score is mean absolute TypeI deviation from.05 plus0.25 times mean absolute central95-reference coverage deviation from.95; ties use the frozen method order. With no eligible method, the lowest-score candidate is diagnostic only.

Independent candidate screen:240 new outcome draws per scenario, a different RNG domain, same B199. Gates use per-cell95% Wilson intervals: upper TypeI limit≤.12, lower≤.075, upper≥.025; coverage Wilson lower≤.95 and upper≥.90; zero numerical failures. These are bounded small-scale screens, not an exact5% size guarantee or simultaneous familywise intervals. All candidate qualification cells passed, but no method passed all development cells; the development gate remains failed. No runner-up was subsequently qualified, no seed was replaced and no cutoff was relaxed.

Theory:12,000 normal draws; analytic Beta(1/2,df_M1/2) reference checked with4-MCSE mean and99.9% order-statistic intervals. Dependence:4,000 shared-weight draws; adjusted preprojection Gram identity/expectation checked, independent-gene weights used solely as negative controls. Boundary designs below SD/rank criteria are rejected. Stage3 pressure: all3,116 genes, exact masks,10 cancers×A/B,4 methods,99 draws, one synthetic outcome per cancer. Conditional REML was numerically tested but pooled-statistic TypeI calibration was not qualified by this one-outcome pressure test.

An additional near-rank coverage audit was specified and run after the main calibration because rho=.995 did not cover the SVD cutoff neighborhood. Its separate config explicitly marks it diagnostic and forbids qualification rescue. It changed no bootstrap algorithm, gate or membership. It revealed an additional unresolved numerical-equivalence issue. The frozen12-gene missingness panel also lacks heterogeneous masks; no panel was substituted after observing this gap.

## Decision and stop

LIMITED_REDESIGN. A later methodological revision would need a separately authorized protocol addressing development-screen precision, nontrivial missing-mask TypeI coverage, and numerical equivalence at poor conditioning. The present failure records remain part of the project history. Do not add random repeats until a threshold is crossed. No real-data pilot, full bootstrap, CV, enrichment, manuscript rewrite or archive update is authorized by B0 completion.

The construction follows restricted-residual wild-bootstrap principles; weighting moments and computational projection ideas are described in [Roodman et al.,2019](https://journals.sagepub.com/doi/full/10.1177/1536867X19830877). Literature motivation does not establish calibration of this study's statistic.
