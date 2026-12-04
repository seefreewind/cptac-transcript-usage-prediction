# Phase 2A frozen predictive protocol

The candidate frame is the original annotation-defined 10,795 genes. No global successful-fit filter is used for branch P. Branch S reuses predictions for the exact 3,116 historical members and always carries POST_HOC_HISTORICAL_SET_PREDICTIVE_SENSITIVITY. The historical 3,126-gene S2 definition is unchanged.

## Historical protocol conflict resolution

Phase0 OUT_OF_SAMPLE_VALIDATION_PROTOCOL.md froze deltaR2_pred as the primary predictive metric. The new directive suggests a training-variance standardized loss difference. We retain the historical primary and report the suggested metric as secondary. This choice precedes prediction results. Positive values indicate improvement for both metrics.

Within each gene and repeat, sum SSE0, SSE1 and baseline SSE over all legal paired predictions across five folds. Baseline SSE is the sum of squared test deviations from each fold's training outcome mean. Primary deltaR2_pred=(SSE0-SSE1)/baseline_SSE. Do not average fold R2. A zero baseline denominator gives NA for R2 metrics while retaining raw losses. Training-variance standardized loss increment averages (squared_error0-squared_error1)/training_variance over the same predictions. Secondary metrics include deltaMSE, deltaRMSE, deltaMAE, relative M0 error reduction, model-specific R2, and positive/negative gene fractions.

## Splits and eligibility

For each cancer use the sorted gene-RNA, isoform-RNA and protein header case intersection. SeedSequence([20261128,cancer_index,repeat_index]) generates ten permutations, split into five nearly equal folds. All genes, models and representations share case folds. Test outcomes never enter training fits or eligibility. Missing protein is not imputed. A/B native masks may differ. Common-support sensitivity retrains on the A/B complete-case intersection, and only jointly eligible A/B fold predictions are scored.

Training complete cases must number at least 50; this is a feasibility guard, not a power calculation. Training outcome variance must be positive. Training-only means/SD (ddof0), raw SD threshold 1e-8*max(1,maxabs), original rank tolerance max(n,p)*eps*smax, raw P-residual RSS threshold 1e-18*max(1,P'P), frozen version2 Geometry RSS/orthogonality/leverage guards apply. Double precision pivoted QR and reorthogonalized FWL use common projections; high-condition cases use the historical MP100 geometry and 100-digit coefficients. Training predictions must agree with projections within 1e-8 relative outcome scale and RSS ratio tolerance 1e-8. No clipping, regularization or parameter search. M1 failure yields no paired prediction. There is no fallback deployment analysis.

## Aggregation and coverage

Within P each cancer-repeat averages all defined gene metrics equally; report changing eligible denominators, full candidate failures, and test coverage. Cancer estimates average ten repeats equally; pooled estimates average all ten cancers equally. Separate case-weighted summaries use explicit loss sums. No cancer is silently dropped. For S a fixed-denominator estimate requires all 3116 gene-repeat metrics defined; otherwise the fixed target is NA and an available-member summary is explicitly separate. Partial-fold coverage is reported even when a gene has a defined complete-repeat metric. No recursive removal occurs.

Ten repeats and 50 folds do not supply independent sampling units. Repeat min/max is split sensitivity, not a population CI. No fold-level tests, gene independence inference or random-effects pooling of split SEs. This is internal case-held-out evaluation of already normalized source matrices. Source normalization and aliquot harmonization cannot be reconstructed as prospective training-only transformations; no external or clinical validation claim is made.

## Storage and integrity

All new files stay in Phase2A. Frozen JSON, code fingerprint, matrix source and split hashes bind checkpoints. Predictions are compressed binary shards with full axes, exact double predictions, shared overrides, training means/variances, input outcome matrices and missingness masks. Packed bit strings in eligibility records decode against the cancer case axis using little-endian bits. Detailed schema accompanies the prediction index. All failures and unavailable units are retained. Preflight uses synthetic data and a bounded real workflow only to validate implementation and resource feasibility, never to choose models or seeds. Full execution has a four-hour planning budget and resumable cancer-repeat checkpoints. No empirical bootstrap, manuscript changes or public updates are authorized.
