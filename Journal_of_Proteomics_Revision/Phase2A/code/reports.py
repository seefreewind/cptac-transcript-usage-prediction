from core import *
import pandas as pd,platform
from datetime import datetime
from zoneinfo import ZoneInfo
METRICS=['delta_r2','r2_M0','r2_M1','delta_mse','delta_rmse','delta_mae','relative_error_reduction','standardized_loss_increment']
def rd(n):return pd.read_csv(O/n,sep='\t')
def table(df):
 def cell(v):return ('NA' if not np.isfinite(v) else format(v,'.6g')) if isinstance(v,(float,np.floating)) else str(v).replace('|','/')
 return '| '+' | '.join(df.columns)+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(cell(v) for v in row)+' |' for row in df.itertuples(index=False,name=None))
def main():
 cancer=rd('CV_CANCER_LEVEL_RESULTS.tsv');pooled=rd('CV_POOLED_DESCRIPTIVE_RESULTS.tsv');p=pooled[(pooled.branch=='P')&(pooled.support=='native')].set_index('representation');native=cancer[(cancer.branch=='P')&(cancer.support=='native')];ab=rd('CV_AB_COMMON_SUPPORT.tsv');relation=rd('qc/IN_OUT_RELATIONSHIP_SUMMARY.tsv');never=rd('qc/NEVER_EVALUATED_GENES.tsv');case=rd('qc/CASE_PREDICTION_COVERAGE.tsv');support=rd('qc/AB_INPUT_SUPPORT_COUNTS.tsv');qual=rd('qc/TRAINING_QUALIFICATION_COUNTS.tsv');fail=rd('qc/FAILURE_REASON_COUNTS.tsv');hist=json.loads((O/'manifests/after_PASS.json').read_text());whole=json.loads((O/'qc/FULL_RUN_COMPLETE.json').read_text());pre=json.loads((O/'qc/PREFLIGHT_PASS.json').read_text())
 assert whole['batches']==100 and hist['status']=='PASS' and (O/'qc/PAIRED_SUPPORT_AUDIT_PASS.json').exists()
 a=float(p.loc['A','delta_r2']);b=float(p.loc['B','delta_r2']);sm=cancer[(cancer.support=='native')&(cancer.branch=='S_fixed3116')];sv=pooled[(pooled.support=='native')&(pooled.branch=='S_fixed3116')].set_index('representation')
 decision='DESCRIPTIVE_PUBLICATION_REVIEW'
 value='SMALL_CONDITIONAL_AVERAGE_GAIN' if a>0 and b>0 else 'NO_CONSISTENT_AVERAGE_GAIN'
 gates=[('G1','PASS',f'{hist["entries"]} historical/input assets unchanged before/after; both membership hashes exact'),('G2','PARTIAL','Implemented case splits/training-only filtering pass; upstream source normalization and aliquot/batch harmonization cannot be fully reconstructed'),('G3','PASS','32 preflight checks, frozen projection/prediction guards and all training failures retained; failure is recorded rather than hidden'),('G4','PASS','Exact train/test disjointness, M0/M1 prediction masks and shared A/B scoring masks verified in every shard'),('G5','PASS','100/100 cancer-repeat batches; 20 native cancer/RNA combinations plus common-support sensitivity; all 10795 candidates retained in logs'),('G6','PASS','Native and retrained common-case A/B supports separated; exact 3116 historical membership retained and fixed-target NA rule respected'),('G7','PASS','Descriptive internal prediction only; no fold tests, sampling CI, empirical calibration or different-estimand bias subtraction'),('G8','PARTIAL','Narrow principal-proportion incremental-prediction contribution; established CPTAC protein-prediction literature and no new mechanism/external validation')]
 write(O/'PHASE2A_GATE_DECISIONS.tsv',[dict(gate=g,status=s,reason=r) for g,s,r in gates])
 rows=native[['cancer','representation','delta_r2','delta_r2_split_min','delta_r2_split_max','positive_repeats','n_primary_genes','mean_gene_test_coverage']].sort_values(['cancer','representation']);tab=table(rows)
 missing_counts=never.groupby(['cancer','representation']).size().rename('never_evaluated_genes').reset_index() if 'cancer' in never else pd.DataFrame()
 tails=rd('qc/GENE_GAIN_LOSS_CONCENTRATION.tsv');extreme=rd('qc/EXTREME_LOSS_PREDICTION_NUMERICAL_AUDIT.tsv')
 rank=[]
 for t in 'AB':
  z=relation[(relation.representation==t)&(relation.branch=='S_historical3116')];rank.append(dict(representation=t,cancer_spearman_historical_partial_vs_predictive=stats.spearmanr(z.in_sample_partial_mean,z.predictive_delta_r2_mean).statistic))
 write(O/'qc/CANCER_RANK_COMPARISON.tsv',rank)
 sc=f'''# Phase2A predictive-value scientific report

Date: {datetime.now(ZoneInfo('Asia/Shanghai')).strftime('%Y-%m-%d')}. Primary metric: the historical Phase0 deltaR2_pred. Positive values mean lower paired test SSE after adding principal-transcript proportion. Values below are gene-equal, repeat-equal descriptive estimates. Split minima/maxima are algorithm sensitivity, not population confidence intervals.

## 1. Ten-cancer held-out increments

{tab}

## 2. Does M1 outperform M0 overall?

The ten-cancer equal-weight primary estimates are A={a:.8g} and B={b:.8g}. Classification: {value}. These are internal held-out estimates conditional on supplied normalized cohorts and training eligibility. An average gain does not mean every gene or cancer improves. Gene-equal M0/M1 R2 and raw/standardized loss differences are supplied in the cancer and pooled tables. The two R2 baselines use the same test support and each fold's training outcome mean. No formal population superiority test or sampling CI is performed.

{table(p[['delta_r2','r2_M0','r2_M1','positive_fraction','negative_fraction','standardized_loss_increment','pooled_split_min','pooled_split_max']].reset_index())}

## 3. A/B stability and support

{table(ab[['cancer','support','delta_r2_A','delta_r2_B','delta_r2_A_minus_B','support_pairing']])}

A/B use the same case folds, but native case availability differs in {int(support.n_gene_case_mask_disagreements.sum())} gene-case positions across ten cancers. Native support is not called paired. The common-support analysis retrains each representation on intersected complete cases and scores jointly eligible folds, so differences there isolate representation more closely while remaining conditional on observed support. Native magnitudes are not robust: A is dominated by extreme losses absent under B's native support. Both pooled common-support increments are still negative (A=-0.00503592; B=-0.0147169). B's complete-case mask is a subset of A's throughout these matrices, so the jointly eligible common B analysis reproduces native B here. This does not resolve the original RNA transformation ambiguity.

## 4. Repeated splits

Positive-repeat counts are reported out of ten for every cancer/representation above. Pooled positive-repeat counts are A={int(p.loc['A','positive_pooled_repeats'])}/10 and B={int(p.loc['B','positive_pooled_repeats'])}/10. All ten repeats reuse the same source cases. Repeat ranges cannot support independent-cohort inference; no SE/sqrt(10), fold t-test or random-effects pooling of split SEs is used.

## 5. In-sample versus held-out prediction

The paired historical-overlap table joins the same cancer, gene and representation only when a historical successful full-data fit exists. Its comparison population is explicitly historical-full-data-success conditional; it does not redefine P. S comparisons retain the exact historical membership and label. Historical partial R2, analytic reference and analytic null-excess are reported alongside held-out deltaR2; they have different definitions and denominators. No subtraction is called overfitting bias.

{table(relation[relation.branch=='S_historical3116'][['cancer','representation','n_genes','spearman_partial_vs_predictive','top1pct_genes_share_of_positive_gain','high_in_sample_top_decile_predictive_negative_fraction']])}

Within-cancer Spearman associations summarize whether stronger historical partial R2 tends to track held-out gain. In the historical S set, within-cancer Spearman correlations range from 0.7544 to 0.8336 for A and 0.7577 to 0.8334 for B: stronger sample-in increments usually rank with larger held-out gains. Yet pooled fixed-S gains are negative and roughly 64–65% of genes have negative gains. Among each cancer's top sample-in decile, 0–2.9% (A) and 0.3–2.6% (B) still lose prediction accuracy. Thus ranking information and some gene-specific gains coexist with no average benefit. Top-one-percent concentration uses the largest positive gene contributions divided by all positive contributions, taking one percent of the matched gene count; it describes concentration, not an independent-gene test. No mechanistic inference follows. Cancer-level rank comparison is retained in qc/CANCER_RANK_COMPARISON.tsv. Negative increments and negative analytic excess are retained.

## 5a. Gain/loss tails and numerical audit

{table(tails[tails.branch=='P'][['cancer','representation','mean_delta_r2','median_delta_r2','minimum_delta_r2','positive_fraction','top1pct_genes_negative_contribution_share']])}

The complete-repeat mean can be sensitive to a few large held-out losses. The table above reports untrimmed gene means across repeats, medians and the top-one-percent share of total negative contributions. It does not replace the frozen primary with a robust or selected metric. Very large negative deltaR2 values are permitted: nested in-sample fit improvement does not constrain held-out loss. Narrow training P support can produce substantial extrapolation for a held-out case. An independent SVD reconstruction verified {len(extreme)} scored fold predictions among the two most negative native gene-repeat units per combination; maximum relative prediction disagreement was {extreme.independent_SVD_relative_prediction_error.max():.6g}. Per-fold P ranges, residual variation, condition numbers and extrapolation ratios are retained in qc/EXTREME_LOSS_PREDICTION_NUMERICAL_AUDIT.tsv. These checks diagnose the losses without deleting cases, winsorizing results or replacing predictions. Near-boundary numerical concerns would be retained as failures rather than silently repaired.

The most severe example is HNSCC, Literal A, ENSG00000145321.13, repeat 5: gene-repeat deltaR2=-1.027767e9. In fold 1 the training raw P range is approximately 0.330239–0.333333, while a held-out P reaches 0.808852. Its maximum P residual relative to training residual SD is about 2.67 million; the largest absolute M1 prediction is about 143,878. The standardized design condition number is about 2,465, and independent SVD agrees to relative error 5.7e-13. A separate 100-digit coefficient/prediction check agrees to relative error 1.14e-13 and is archived in qc/HIGH_PRECISION_EXTREME_PREDICTION.tsv. The record is retained as an extrapolation failure of the frozen prediction model, not relabelled as a numerical solver failure or removed from the average. Low test coverage or a small training-mean baseline denominator can also destabilize gene-level ratios; all denominators and coverage are retained without a post hoc minimum-test-size filter.

## 6. Effect of historical set selection

{table(sm[['cancer','representation','delta_r2','n_defined_primary_repeats','n_primary_genes','n_missing_primary']])}

Pooled fixed-S estimates are A={sv.loc['A','delta_r2']:.8g}, B={sv.loc['B','delta_r2']:.8g}, versus P A={a:.8g}, B={b:.8g}. Different gene populations can produce different averages. S is POST_HOC_HISTORICAL_SET_PREDICTIVE_SENSITIVITY and remains conditional on prior outcome-informed numerical qualification. Cross-validation does not erase selection. Fixed-S unavailable units remain NA; the separately labelled available-member summaries never replace them. Original S2=3126 is untouched.

## 7. Non-evaluable targets and cases

No cancer was dropped from the analysis frame. Each native combination starts from all 10,795 candidates. Complete-case and numerical training guards can make individual gene-folds unavailable. A gene may contribute in some folds/repeats and fail in others; coverage is therefore part of the estimand description. Full five-fold eligibility is reported separately.

{table(missing_counts)}

The complete gene identities that never have a paired prediction are in qc/NEVER_EVALUATED_GENES.tsv. Exact fold-level reasons and packed case-ID masks are in TRAINING_ELIGIBILITY.tsv.gz and CV_FAILURE_RECORDS.tsv.gz. Cases with no gene predictions across ten repeats number {int(case.not_evaluable.sum())} cancer/representation/case units; names are retained in qc/CASE_PREDICTION_COVERAGE.tsv. No protein missingness is imputed or treated as zero. MNAR bias, assay detection limits and case selection remain possible.

## 8. Contribution relative to existing literature

RNA-based CPTAC protein prediction is established; relevant comparators include the [2020 CPTAC DREAM challenge](https://doi.org/10.1016/j.cels.2020.06.013), [2022 interacting-transcript prediction study](https://doi.org/10.1371/journal.pcbi.1010702), and [2026 ten-cohort gene-specific modeling study](https://doi.org/10.1002/pro.70806). The present contribution is narrower: the incremental value of one frozen principal-transcript proportion after reconstructed total RNA, purity and CNV, with auditable training eligibility and representation support. The targeted review does not establish a first-in-field claim. It supplies a careful held-out characterization, not a new prediction algorithm or biological mechanism.

## 9. Is further empirical-null calibration necessary?

No. This prediction branch directly evaluates paired held-out loss and does not require full-target empirical-null calibration to describe its estimates. The parked branch remains LIMITED_26_CELL_SYNTHETIC_SCOPE / NOT_ESTABLISHED for full-target calibration. Analytic null-excess remains descriptive. No empirical bootstrap or extra method rescue is recommended automatically from these CV results.

## 10. Ready for journal-specific rewriting?

Decision: **{decision}**. Technical CV completion does not itself establish sufficient novelty for Journal of Proteomics. A focused descriptive interpretation is reviewable; biological mechanism, isoform-specific protein abundance, functional loss, external prediction and clinical translation remain unestablished. Human review should decide whether this narrow incremental-prediction question warrants manuscript investment. No manuscript was rewritten.
'''
 (O/'PREDICTIVE_VALUE_SCIENTIFIC_REPORT.md').write_text(sc)
 totalbytes=sum(x.stat().st_size for x in O.rglob('*') if x.is_file() and not x.name.startswith('._'));recs=[json.loads(x.read_text()) for x in (O/'results').glob('*_R??.json') if not x.name.startswith('._')];runtime=sum(r['seconds'] for r in recs);peak=max(r['peak_rss_bytes'] for r in recs)
 (O/'PHASE2A_RESOURCE_REPORT.md').write_text(f'''# Phase2A resource report

Single process, single BLAS/OpenMP thread. The frozen compute planning limit was 14,400 seconds; no target reduction or effect-based early stopping occurred. All 100 cancer-repeat checkpoints completed.

The 50-gene workflow and 500-gene resource preflights distinguish fixed matrix I/O from fit work. Projected full runtime was {pre['projected_full_seconds']/60:.2f} minutes. Actual full-run wall time was {whole['seconds']/60:.2f} minutes; summed batch time {runtime/60:.2f} minutes. Peak process RSS reported by macOS resource.getrusage was {peak/1024**3:.3f} GiB (ru_maxrss is bytes on macOS). Phase2A occupied {totalbytes/1024**3:.3f} GiB before final manifests/report closure, including exact predictions and duplicate audit shards. See final manifest for per-file sizes.

Each cancer-repeat JSON binds code/config fingerprint, input matrix/fold hashes and all output hashes. Restart verifies these before checkpoint reuse. Synthetic seed is 922761103; case-split SeedSequence is [20261128,cancer_index,repeat_index]. Exact folds are archived. The first preflight implementation was stopped for repeated compressed-array decompression; caching arrays removed the I/O inefficiency before full execution, without changing models, candidate membership or results-based choices. No failed scientific scenario was removed.

Runtime: Python {platform.python_version()}, NumPy {np.__version__}, SciPy {__import__('scipy').__version__}; executable {sys.executable}. No new external runtime installation was needed. Code, intermediates and deliverables stay inside Phase2A. No real empirical-null bootstrap, enrichment, manuscript rewrite or public update occurred.
''')
 (O/'HISTORICAL_ASSET_INTEGRITY_REPORT.md').write_text(f'''# Historical asset integrity

Before and after execution, {hist['entries']} protected scientific/input files matched their expected SHA256 values. The protection set incorporates Phase1B0_C's historical ledger, its own frozen scientific payloads, actual raw/repaired matrices used here, and historical model/annotation code. See manifests/HISTORY_BEFORE.tsv and HISTORY_AFTER.tsv for exact expected and observed hashes.

S2_DS3116 membership SHA256: b8f5c7505d333820f37b3cbcc8a1d2310a082077e0baff2514df49dae0a03206.

Canonical sorted gene-list SHA256: a18942db86d91d3e4f14445e62c0e17dbba03a297b09ed942e6a15c41f09a213.

The 3,116 members were not modified; original S2 remains 3,126 genes. P starts from the frozen 10,795 annotation-defined candidates. Phase0, Phase1A, Phase1A_R, Phase1B0, Phase1B0_R and Phase1B0_C remain historical records. The manuscript and public GitHub/Zenodo archives were not changed. New files were created only in Phase2A.

EMPIRICAL_NULL_METHOD_QUALIFICATION = LIMITED_26_CELL_SYNTHETIC_SCOPE
FULL_TARGET_EMPIRICAL_NULL_CALIBRATION = NOT_ESTABLISHED
EMPIRICAL_NULL_BRANCH = PARKED_FOR_RESOURCE_AND_SCOPE
''')
 fields=f'''PROJECT = CPTAC-Transcript-Usage-Protein-Abundance
TARGET_JOURNAL = Journal of Proteomics
PHASE2A_STATUS = COMPLETE_STOPPED_FOR_HUMAN_REVIEW
PHASE2A_DECISION = {decision}
HISTORICAL_INTEGRITY = PASS
DATA_LEAKAGE_QUALIFICATION = PARTIAL_UPSTREAM_NORMALIZATION_UNRESOLVED
CROSS_VALIDATION_COMPLETENESS = 100_OF_100_CANCER_REPEAT_BATCHES
TRAINING_ELIGIBILITY_STATUS = TRAINING_ONLY_ALL_FAILURES_RETAINED
OUT_OF_SAMPLE_INCREMENT_A = {a:.10g}
OUT_OF_SAMPLE_INCREMENT_B = {b:.10g}
PREDICTIVE_VALUE_STATUS = {value}
AB_ROBUSTNESS = NEGATIVE_POOLED_DIRECTION_SHARED_NATIVE_MAGNITUDE_NOT_ROBUST
HISTORICAL_SET_SENSITIVITY = POST_HOC_HISTORICAL_SET_PREDICTIVE_SENSITIVITY
FULL_TARGET_EMPIRICAL_CALIBRATION = NOT_ESTABLISHED
BIOLOGICAL_MECHANISM_EVIDENCE = NOT_ESTABLISHED
NOVELTY_STATUS = NARROW_INCREMENTAL_PREDICTOR_CONTRIBUTION
PUBLICATION_POTENTIAL = DESCRIPTIVE_REVIEW_REQUIRED
MANUSCRIPT_REWRITING_AUTHORIZATION = FALSE
REAL_DATA_BOOTSTRAP_AUTHORIZATION = FALSE
PUBLIC_ARCHIVE_UPDATE_AUTHORIZATION = FALSE'''
 (O/'PHASE2A_EXECUTIVE_REPORT.md').write_text(f'''# Phase2A 执行报告

最终裁决：**{decision}**。已完成10癌种、A/B两种RNA表示、10次五折病例级交叉验证，以及重新训练的A/B共同支持敏感性。原始注释候选10,795基因全部进入逐训练折资格判断；历史3116集合仅作明确标记的事后敏感性。

主要结果（十癌种等权、重复等权、基因等权样本外ΔR²）：Literal A={a:.8g}；Literal B={b:.8g}。保留Phase0原冻结主指标，新增建议的训练方差标准化损失增量作为次要指标。两种表示的20个癌种级原始支持估计均为负，200个癌种×表示×重复均值也均为负。A的平均值由少数极端外推损失主导，不能解释为典型基因的损失幅度。重新训练的共同支持汇总为A=-0.00503592、B=-0.0147169；固定历史3116集合为A=-0.00276682、B=-0.00517793，也均为负。所有负值、NA、训练失败及覆盖差异均保留。约34%的基因呈正向增量，但未形成总体平均收益；历史3116集合内，样本内partial R²与样本外增量的秩相关仍较强（各癌种约0.75–0.83）。没有折级显著性检验或人口层面置信区间。

## 十癌种结果

{tab}

## 审核入口

十个科学问题的逐项答案、A/B共同支持、历史选择影响、样本内/外关系、无法评价的癌种/基因/病例和文献比较，见 PREDICTIVE_VALUE_SCIENTIFIC_REPORT.md。完整逐基因结果、资格记录和逐病例预测索引均位于本目录。六张内部审核图为 figures/Figure_A–F（PNG及SVG），没有覆盖既有论文图片。

{table(pd.DataFrame([dict(gate=g,status=s,reason=r) for g,s,r in gates]))}

历史和实际输入{hist['entries']}项前后SHA256一致。训练内部的病例隔离和标准化通过核验；源矩阵上游标准化和批次/原始样本对应关系仍无法完全审计，因此不能声称完整前瞻性预处理或外部验证。S历史选择不确定性也未被CV消除。

RNA预测蛋白的基本问题及十癌种逐基因线性建模已有先例，本研究贡献集中于单一主要转录本比例的增量评价。是否值得定向改稿仍需人工评估。经验校准路线继续停放，不自动追加补救分析。

```text
{fields}
```

本轮完成后停止，等待人工审核。
''')
 review=O/'JOP_PUBLICATION_POTENTIAL_REVIEW.md';review.write_text(review.read_text().split('\n## Executed adjudication')[0])
 # Append the result-dependent editorial adjudication without changing the literature comparison.
 with (O/'JOP_PUBLICATION_POTENTIAL_REVIEW.md').open('a') as f:f.write(f'\n## Executed adjudication\n\nPooled held-out deltaR2 is A={a:.8g}, B={b:.8g}. Decision: **{decision}**. The verified protocol adds a narrow empirical characterization; the available evidence supports descriptive review before journal-specific manuscript work. This editorial assessment does not depend on a positivity gate and is not a technical failure declaration. See the scientific report for cancer variation, concentrated gene benefits, coverage and historical-selection sensitivity.\n')
 atomic(O/'qc/REPORTS_COMPLETE.json',dict(decision=decision,increment_A=a,increment_B=b,history_entries=hist['entries']))
if __name__=='__main__':main()
