# Prediction and eligibility storage schema

CV_PAIRED_PREDICTIONS.tsv.gz is the complete index to 100 cancer-repeat compressed NPZ shards. Each row binds a prediction shard and its SHA256 to the cancer input matrix and SHA256. NumPy load with allow_pickle=False reads numeric and Unicode arrays. All predictions are float64; NaN denotes no legal paired prediction. This is an explicitly indexed alternative to one very large text table.

Input matrices/{cancer}.npz contain gene_ids (10795), case_ids (sorted unique case axis), Y (gene × case observed protein), A/B (gene × case × four raw predictors: log2G, P, WES purity, CNV), A_mask/B_mask (all predictors and Y finite), and AB_mask (their intersection). Missing protein remains NaN. The masks describe scoring observability; training eligibility uses only the training slice of a mask. Y is not passed to prediction code.

Prediction shard fields:

| Field | Axes / meaning |
|---|---|
| native_predictions | representation(A,B) × model(M0,M1) × gene × case |
| native_training_mean | representation × gene × case: corresponding fold-training protein mean |
| native_training_variance | same axes: fold-training population variance |
| common_override_gene_indices | zero-based indices of genes whose common-support arrays differ from native |
| common_override_predictions | representation × model × override-gene × case |
| common_override_training_mean / variance | representation × override-gene × case |
| eligible_folds | support(native,common) × representation × gene; number of qualified training folds (0–5) |

To reconstruct common support, copy the native arrays, then assign each override row to its indexed gene. Unchanged genes use native arrays exactly. Common-support arrays score only folds eligible for both models in both representations and shared test cases. Native A/B arrays may have different support and are not labelled paired. M0/M1 always share legal scoring cases within each array. Every case appears in one test fold per repeat; ten repeats are not independent cohorts.

The true outcome for any prediction is Y[gene,case] from its input matrix. Its held-out fold is config/{cancer}_FOLDS.npy[repeat,case], also recorded by case ID in CV_SPLIT_MEMBERSHIP.tsv.gz. A finite prediction, Y and fold identifier reconstruct the complete individual record without duplicating true outcomes in every shard.

TRAINING_ELIGIBILITY.tsv.gz records all 10,795 genes × 20 cancer/representation combinations × 10 repeats × five folds × two supports, including failed units. A gene in branch S is identified by historical_S=1. train_case_bits and test_observed_case_bits are packed little-endian masks encoded as hexadecimal. Decode np.unpackbits(np.frombuffer(bytes.fromhex(value),dtype=np.uint8),bitorder='little')[:n_cases] against the cancer case_ids axis. Train and test bits are disjoint. A true observed-test bit with a NaN prediction records training or prediction unavailability rather than an imputed zero. M0_eligible/M1_eligible describe training; COMMON_AB_PARTNER_INELIGIBLE marks an otherwise eligible representation withheld for paired A/B scoring. No M1-to-M0 deployment fallback is used.

CV_GENE_LEVEL_RESULTS.tsv.gz records every candidate gene-repeat-representation-support, including status/NA outcomes, sums of raw losses and baseline SSE, test counts and valid training-fold counts. Historical S estimates reuse these records without refitting or modifying membership. An S_fixed3116 mean is unavailable if any historical member has no defined complete-repeat primary metric. S_available_descriptive is a separate, variable-denominator summary.

TRAINING_ELIGIBILITY and CV_FAILURE_RECORDS also exist as cancer-repeat shards in results/. All fields and numerical branches are retained; failures are never selected by error sign or effect size. Files in qc/ are bounded implementation checks or derived audits, not additional model searches.
