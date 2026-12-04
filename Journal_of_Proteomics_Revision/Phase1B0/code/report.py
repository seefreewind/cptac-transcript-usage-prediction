from engine import *
def num(x):
 try:return float(x)
 except (TypeError,ValueError):return np.nan
def fmt(x):return f'{num(x):.6g}' if np.isfinite(num(x)) else 'NA'
def table(headers,rows):return '| '+' | '.join(headers)+' |\n| '+' | '.join(['---']*len(headers))+' |\n'+'\n'.join('| '+' | '.join(map(str,row))+' |' for row in rows)+'\n'
def main():
 assert (O/'manifests/after_PASS.json').exists()
 dev=read(O/'results/DEVELOPMENT_CALIBRATION.tsv');cal=read(O/'SYNTHETIC_NULL_CALIBRATION.tsv');qual=[x for x in cal if x['stage']=='QUALIFICATION'];power=read(O/'SYNTHETIC_ALTERNATIVE_POWER.tsv');choice=json.loads((O/'config/METHOD_SELECTION.json').read_text());candidate=choice['candidate'];dep=read(O/'CROSS_GENE_DEPENDENCE_VALIDATION.tsv');rank=read(O/'qc/NEAR_RANK_THRESHOLD_AUDIT.tsv');stress=read(O/'results/TEN_CANCER_SYNTHETIC_NULL_REPLICATES.tsv');timings=read(O/'results/STRESS_RESOURCE_TIMINGS.tsv');maskchecks=read(O/'qc/REAL_MASK_TRANSPORT.tsv');cr=json.loads((O/'logs/calibration_runtime.json').read_text());sr=json.loads((O/'logs/stress_runtime.json').read_text());primitive=read(O/'qc/ANALYTICAL_REFERENCE_VALIDATION.tsv')+read(O/'qc/BOUNDARY_REJECTION.tsv')
 devpass=choice['development_has_eligible'];qualpass=all(x['status']=='PASS' for x in qual);rankpass=not any(x['status']=='NUMERICAL_EQUIVALENCE_NOT_ESTABLISHED' for x in rank)
 decision='READY_FOR_PHASE1B1_PILOT_REVIEW' if devpass and qualpass and rankpass and all(x['status']=='PASS' for x in dep+primitive) else 'LIMITED_REDESIGN'
 comparison=read(O/'WILD_BOOTSTRAP_METHOD_COMPARISON.tsv')
 for x in comparison:
  x['diagnostic_candidate']=x.pop('selected',x.get('diagnostic_candidate','0'));x['qualified_primary']=int(decision=='READY_FOR_PHASE1B1_PILOT_REVIEW' and x['method']==candidate);x['independent_cell_screen_status']=x.pop('qualification_status',x.get('independent_cell_screen_status','NOT_RUN'));x['overall_method_status']='NOT_QUALIFIED' if decision!='READY_FOR_PHASE1B1_PILOT_REVIEW' else 'QUALIFIED_FOR_PILOT_REVIEW_ONLY';rr=[r for r in dev if r['method']==x['method']];x['development_mean_TypeI']=float(np.mean([num(r['TypeI_error']) for r in rr]));x['development_mean_central95_coverage']=float(np.mean([num(r['central95_null_reference_coverage']) for r in rr]))
 write(O/'WILD_BOOTSTRAP_METHOD_COMPARISON.tsv',comparison)
 # Common random numbers support matched method comparisons. A/B are averaged
 # within each outer trial, rather than counted as independent replicates.
 paired=[]
 for name in PLAN['scenarios']:
  rr=read(O/'results'/f'DEVELOPMENT_{name}.tsv');lookup={(x['method'],x['representation'],int(x['outer'])):float(x['p_empirical'])<=.05 for x in rr if x['status']=='OK'}
  for a,b in [('HC2_Rademacher','HC3_Rademacher'),('HC2_Mammen','HC3_Mammen'),('HC2_Rademacher','HC2_Mammen'),('HC3_Rademacher','HC3_Mammen')]:
   dd=np.array([np.mean([float(lookup[a,t,i])-float(lookup[b,t,i]) for t in 'AB']) for i in range(PLAN['development_outer'])]);se=dd.std(ddof=1)/np.sqrt(len(dd));paired.append(dict(scenario=name,contrast=a+'_minus_'+b,TypeI_difference=float(dd.mean()),paired_outer_MCSE=float(se),MC_low=float(dd.mean()-1.96*se),MC_high=float(dd.mean()+1.96*se),n_independent_outer_units=len(dd)))
 write(O/'qc/PAIRED_METHOD_DIFFERENCES.tsv',paired)
 gates=[dict(gate='FROZEN_MEMBERSHIP',status='PASS',evidence=PLAN['membership_sha256']),dict(gate='PARENT_PHASE1A_R_PROTECTION',status='PASS',evidence='149 parent payload/manifest files SHA256 matched before and after'),dict(gate='FROZEN_RULES_UNCHANGED',status='PASS',evidence='FROZEN_PLAN.json SHA unchanged; no algorithm or cutoff modified to rescue results'),dict(gate='NORMAL_THEORY_REFERENCE',status='PASS' if all(x['status']=='PASS' for x in read(O/'qc/ANALYTICAL_REFERENCE_VALIDATION.tsv')) else 'FAIL',evidence='12000 Gaussian draws; mean within4 MCSE; median/95th/99th inside99.9% order-statistic MC intervals'),dict(gate='SHARED_CASE_WEIGHTS',status='PASS' if all(x['status']=='PASS' for x in dep) else 'FAIL',evidence='Shared case weights across genes/A/B;12 Gram checks; independent-gene negative controls'),dict(gate='DEVELOPMENT_ALL_PRIMARY_SCENARIOS',status='PASS' if devpass else 'FAIL',evidence='No eligible method: failed cell counts3,6,4,6; do not override with qualification result'),dict(gate='INDEPENDENT_CANDIDATE_CELL_SCREEN',status='PASS' if qualpass else 'FAIL',evidence=f'{candidate}:26 cells,240 outer draws per scenario; candidate only, does not rescue development failure'),dict(gate='NEAR_RANK_NUMERICAL_EQUIVALENCE',status='PASS' if rankpass else 'FAIL',evidence='Additional diagnostic audit:3 accepted very ill-conditioned designs exceed1e-8 QR/SVD partialR2 agreement;4 lower-noise designs rejected'),dict(gate='REAL_MISSINGNESS_COVERAGE',status='LIMITATION',evidence='All3116 masks transported in pressure test; frozen12-gene OV calibration panel happens to have78 complete cases each; no nontrivial missing-mask TypeI qualification'),dict(gate='CONDITIONAL_REML_COMPUTATION',status='PASS',evidence=f'{len(stress)} synthetic ten-cancer replicates; fixed observed SE; tau2 reestimated; no formal calibration qualification of pooled statistic'),dict(gate='RESOURCE_PRESSURE',status='PASS',evidence=f'synthetic3116 x20 x4methods x99 draws; peakRSS{sr["peak_rss_bytes"]}bytes; no real protein outcomes'),dict(gate='SCOPE_AND_STOP',status='PASS',evidence='No real outcome null bootstrap, CV, enrichment, manuscript/archive edits or Phase1B1 execution'),dict(gate='FINAL_DECISION',status=decision,evidence='Development gate and near-rank numerical equivalence remain blocked; no qualified primary method')]
 write(O/'PHASE1B0_GATE_DECISIONS.tsv',gates)
 method_table=table(['Method','Failed development cells/26','Development score','Independent candidate cells','Qualified primary'],[[x['method'],x['development_failed_cells'],fmt(x['development_score']),x['independent_cell_screen_status'],x['qualified_primary']] for x in comparison])
 failed=[x for x in dev if x['status']!='PASS' and x['method']==candidate]
 failtable=table(['Scenario','RNA','Type I','95% MC interval','Gate outcome'],[[x['scenario'],x['representation'],fmt(x['TypeI_error']),f"{fmt(x['TypeI_MC_low'])}–{fmt(x['TypeI_MC_high'])}",'Wilson upper >0.12'] for x in failed])
 qt=table(['Scenario','RNA','Type I','95% MC interval','Central95 null-reference coverage'],[[x['scenario'],x['representation'],fmt(x['TypeI_error']),f"{fmt(x['TypeI_MC_low'])}–{fmt(x['TypeI_MC_high'])}",fmt(x['central95_null_reference_coverage'])] for x in qual])
 powert=table(['Alternative','RNA','Power','95% MC interval','Oracle coefficient','Estimated coefficient','HC3 coefficient CI coverage'],[[x['scenario'],x['representation'],fmt(x['power']),f"{fmt(x['power_MC_low'])}–{fmt(x['power_MC_high'])}",fmt(x['beta_oracle_mean']),fmt(x['beta_hat_mean']),fmt(x['beta_HC3_coverage_fraction'])] for x in power if x['method']==candidate])
 masks,caseids,gs=historical_masks('OV',12);nA=masks['A'].sum(1);nB=masks['B'].sum(1)
 cost=sum(num(x['seconds_per_replicate']) for x in timings if x['method']==candidate);meta_summary=read(O/'results/TEN_CANCER_SYNTHETIC_NULL_SUMMARY.tsv');metacost=sum(num(x['REML_seconds_for_B'])/99 for x in meta_summary if x['method']==candidate and x['statistic']=='conditional_REML_mu');memory=max(cr['peak_rss_bytes'],sr['peak_rss_bytes'])/2**30
 estimates=[]
 for B in [199,999,4999,9999]:
  seconds=B*(cost+metacost);estimates.append(dict(B=B,all20_synthetic_compute_seconds=seconds,planning_seconds_low=seconds*2+512.44,planning_seconds_high=seconds*5+512.44,conditional_p_MCSE_at_005=float(np.sqrt(.05*.95/(B+1))),weights_if_stored_MB=996*B*8/1e6,all20_gene_stat_matrix_GB=20*3116*B*8/1e9,all20_generated_outcomes_GB=1992*3116*B*8/1e9))
 write(O/'results/RESOURCE_EXTRAPOLATION.tsv',estimates)
 (O/'REAL_DATA_PILOT_RESOURCE_ESTIMATE.md').write_text(f'''# Real-data pilot resource estimate — planning only

No real-data bootstrap was launched. No primary method is qualified. These estimates describe the diagnostic {candidate} implementation, not authorization to run it.

The pressure test used all3,116 frozen genes, exact historical case masks in all20 combinations, synthetic covariates and synthetic protein outcomes, four methods and99 draws. Total wall time including mask loading was {sr['seconds']:.2f}s; peakRSS was {sr['peak_rss_bytes']:,} bytes ({memory:.3f}GiB). All13-scenario calibration and alternative tests took {cr['seconds']:.2f}s. Threads were fixed at1.

Measured bootstrap cost for one draw across all20 combinations was {cost:.6f}s. Conditional ten-cancer REML for both A/B added approximately {metacost:.6f}s per draw. The following linear extrapolations use those measured times. Planning ranges apply an explicit2–5× engineering allowance plus512.44s from the earlier Phase1A_R full analysis as a conservative loading/preprocessing allowance; this is not a statistical interval or a measured real-bootstrap runtime.

{table(['B','Synthetic compute minutes','Planning minutes','MCSE(p≈.05)','Stored weights MB','Stored per-gene statistics GB','All Y* if materialized GB'],[[x['B'],fmt(x['all20_synthetic_compute_seconds']/60),f"{fmt(x['planning_seconds_low']/60)}–{fmt(x['planning_seconds_high']/60)}",fmt(x['conditional_p_MCSE_at_005']),fmt(x['weights_if_stored_MB']),fmt(x['all20_gene_stat_matrix_GB']),fmt(x['all20_generated_outcomes_GB'])] for x in estimates])}
Stream one cancer and at most9 bootstrap draws at a time. Store cancer-level draws, online gene-level moments, seed keys, case-ID ordering and input hashes; do not materialize the complete generated-outcome array. Replaying weights from pinned seeds avoids storing all weights. The benchmark peak supports a planning budget of1.5GiB with a hard3GiB stop, but real design loading, poor conditioning or a future SVD implementation may increase time and memory.

B=199 is a small methodological screen; its one-sided P resolution is0.005 and MCSE nearP=.05 is0.0154. B=99 stress quantiles, especially99th percentiles, are timing diagnostics. No real pilot duration is guaranteed. The near-rank numerical discrepancy must be addressed in a separately authorized, frozen implementation review before extrapolating these QR timings to a qualified method. No automatic retries, gene pruning or resource expansion were started.
''')
 (O/'MISSINGNESS_VALIDATION.md').write_text(f'''# Missingness validation

The membership file and canonical gene-list hashes match the authorized S2_DS3116 hashes. The original S2 remains3,126 genes. No gene was screened on effect size, P value or simulated outcome.

Historical complete-case membership was read from Phase1A_R/results/AB_CASE_SUPPORT.tsv. For each cancer, case IDs were aligned once, and masks retained exactly the observed A/B gene-specific support. No missing outcome was filled or imputed. The3,116-gene pressure test preserved all20 masks;88 of31,160 gene×cancer pairs have different original A/B support. The same random weight at a shared case ID is used in both representations, even where a gene uses different masks. This is a paired **simulation random stream**, not a claim that the original A/B estimates use paired case support.

{table(['Cancer','Minimum A n','Minimum B n','Genes with differing A/B masks'],[[x['cancer'],x['case_support_A_min'],x['case_support_B_min'],x['AB_mask_different_genes']] for x in maskchecks])}
The frozen ScenarioE calibration panel selected12 evenly spaced indices in the sorted membership list, solely for small-scale algorithm validation. These are not a redefined study estimand. It happens that every selected OV gene has {int(nA.min())}–{int(nA.max())} A cases and {int(nB.min())}–{int(nB.max())} B cases, from{len(caseids)} active case IDs. Thus this Type I panel does not exercise heterogeneous within-panel missingness. We retain this limitation and do not choose a replacement panel after seeing results. The all3,116 pressure test exercises nontrivial missing masks, but one synthetic dataset per cancer and99 draws does not qualify Type I error for all observed missingness patterns.

Conditioning on the observed mask does not identify its missingness mechanism. Protein detection, covariates and RNA representation can affect inclusion; MNAR remains possible. Synthetic outcomes were generated independently of the historical missingness process and cannot show that the mask is ignorable. Nor do these tests validate the real CPTAC covariate distribution, residual distribution or batch/plex structure. Cases excluded from every target gene remain outside the active-case simulation domain.

No real CPTAC protein values were read by the B0 simulation engine. Reused real information consists of case membership and the explicitly authorized fixed observed cancer Jackknife SE for conditional REML computation. Actual real covariates and original protein residuals have not been bootstrapped. These limits are part of the blocked methodological qualification.
''')
 protocol=f'''# Empirical null final protocol — Phase1B0 frozen specification

Status: **{decision}; NOT AUTHORIZED FOR REAL-OUTCOME EXECUTION**. Qualified primary method: **NONE**. Diagnostic candidate: **{candidate}**. This document records the final B0 specification and its failed qualification; it does not authorize Phase1B1.

## Frozen target and provenance

Target S2_DS3116; label POST_HOC_NUMERICAL_STABILITY_SENSITIVITY. Membership SHA256 `{PLAN['membership_sha256']}`; canonical sorted-ID SHA256 `{PLAN['canonical_gene_list_sha256']}`. Original S2=3,126 and its unavailable inferences remain unchanged. Conditioning on the selected stability membership does not account for selection uncertainty; an empirical null would not remove it. No result-based gene removal or substituted population is allowed. Config hash: `{(O/'config/FROZEN_PLAN.sha256').read_text().strip()}`. FROZEN_PLAN.json was saved before outcome simulation. Its development/qualification counts, random seeds, selection rule and gates remain unchanged.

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

{decision}. A later methodological revision would need a separately authorized protocol addressing development-screen precision, nontrivial missing-mask TypeI coverage, and numerical equivalence at poor conditioning. The present failure records remain part of the project history. Do not add random repeats until a threshold is crossed. No real-data pilot, full bootstrap, CV, enrichment, manuscript rewrite or archive update is authorized by B0 completion.

The construction follows restricted-residual wild-bootstrap principles; weighting moments and computational projection ideas are described in [Roodman et al.,2019](https://journals.sagepub.com/doi/full/10.1177/1536867X19830877). Literature motivation does not establish calibration of this study's statistic.
'''
 (O/'EMPIRICAL_NULL_FINAL_PROTOCOL.md').write_text(protocol)
 report=f'''# Phase1B0 Executive Report

项目：CPTAC-Transcript-Usage-Protein-Abundance  
目标期刊：Journal of Proteomics  
日期：2026-11-28  
最终裁决：**{decision}**

本轮完成方法学资格审查和限定规模合成测试。**没有合格的主要bootstrap方法，也没有启动真实CPTAC蛋白结局的经验校准。** 四种方法均未通过冻结的开发阶段全情景门；诊断候选HC2＋Rademacher在独立种子的26个单元全部通过，仍不能覆盖开发门失败。接近秩阈值的附加数值审计还发现QR与SVD统计量的一致性未建立。原算法、资格阈值和3,116基因成员均未为通过而修改。

## 历史与对象核验

Phase1A_R的149个载荷/清单文件前后SHA256一致；本轮没有重算其原始生物学结果或改动稿件。S2_DS3116两个授权哈希均匹配，原S2仍为3,126。方法学验证和未来经验参考均条件于事后选定的稳定集合，不计成员选择不确定性，也不恢复原S2不可估计的推断。新文件只位于Phase1B0。该阶段的全部自身文件另由SHA256_MANIFEST.tsv核验。没有对更早阶段的所有原始数据重新进行全盘哈希；此处历史保护结论限定于核验的父阶段文件和实际读取的冻结输入。

## 冻结设计与实际测试规模

在模拟前冻结了13个主要零假设情景、4个方法、开发120/独立验证240次外层模拟、B199、固定种子和资格门。13情景包括正态同方差；方差依赖拟合值、purity或RNA；共享残差因子ρ=.25/.70；偏态、t3及混合方差；历史病例掩码；高杠杆、RNA/CNV相关与近常数P。非零替代另有每档120次，比较A/B表现。所有小面板均为算法验证，不重新定义3,116基因科学目标。

第一层有12,000次理论零假设模拟和30次独立显式M0/M1拟合核验；第二层有开发/资格/非零情景及4,000次依赖结构测试；第三层用全部3,116基因、真实掩码、合成协变量/结局，10癌种×A/B×4方法×99次有界压力测试。单线程，开发及资格/功效计算共{cr['seconds']:.2f}s，压力测试共{sr['seconds']:.2f}s，最大RSS {memory:.3f}GiB。每个情景/癌种保留指纹和摘要检查点，可续算；无任何模型失败后动态改分母的路径。

## 理论参考与共享病例权重

经典正态条件下partialR²服从Beta(1/2,df_M1/2)，均值1/(df_M1+1)。N90理论均值0.0116279，模拟均值0.0115048，MCSE0.00014645；均值、median、95th与99th均通过预设理论门。

共享权重保留的是条件二阶结构：同一病例的残差乘积使用同一个W²。Rademacher下调整残差的未中心化交叉乘积在每次重复中保持，数值误差约1e-14；Mammen在期望中保持，本轮相对Gram误差约0.0041–0.0056并在4-MCSE界内。ρ=.70情景中，目标平均相关约0.702，共享权重投影前约0.703，重新拟合后约0.685；逐基因独立权重负对照约0。**这不意味着重新中心化或重新拟合后的相关矩阵精确保留，也不保证真实误差分布或病例间依赖得到重现。** [Roodman et al.,2019](https://journals.sagepub.com/doi/full/10.1177/1536867X19830877)讨论了共享权重的wild-bootstrap构造及线性计算形式；本轮相关结构结论来自上述自身数值检查。

## HC2/HC3和权重的选择

{method_table}
HC2/Rademacher开发分数0.0140224，略优于HC3/Rademacher的0.0147436。Mammen两法在本面板的分数较高，但不能据此宣称Rademacher在所有误差结构下占优。A/B和HC2/HC3使用共同随机数进行方法比较；配对拒绝率差及其外层MCSE另存qc/PAIRED_METHOD_DIFFERENCES.tsv。两个权重分布的均值/方差均为0/1，Rademacher第三/四阶矩为0/1，Mammen为1/2。Mammen保留条件三阶矩的特点不能代替实际校准门。

诊断候选未通过的开发单元如下，原因均为95% Monte Carlo区间上限超过冻结的0.12：

{failtable}
最高点估计为0.09167，区间0.05196–0.15671。它提示局部名义5%拒绝率偏高或小样本Monte Carlo不确定性，不能排除明显膨胀；这些是逐单元区间，没有作家族同时覆盖。没有单元的区间下限超过冻结的严重膨胀界0.075。**门未过既不等于证明算法必然失效，也不能被写作“已验证无TypeI膨胀”。**

独立资格面板候选TypeI为0.02917–0.075，中央95%零参考覆盖率为0.92917–0.96667；26单元均通过冻结的小规模门。此结果不能豁免开发失败，也不验证真实CPTAC误差结构。

主校准表同时给出解析参考、经验null均值/中位数/95th/99th、真实合成null统计量的分位数及其阶统计量MC区间、内层均值MCSE、经验P值MCSE、外层拒绝率及覆盖率MC区间。经验参考均值相对真实合成null均值的差按同一外层模拟配对计算MCSE。例如B_fitted/A的差为−0.0003482，配对MCSE0.0002563，95%MC区间−0.0008506至0.0001541；这不能证明参考无偏。120/240次外层样本对99th分位数的上界仍可能无界，表中保留UNBOUNDED_UPPER，未用样本最大值伪造精确上界。B199下单次null的高尾估计也较粗；外层平均条件分位数的MCSE与单次内层分位数精度是不同量。

{qt}
## 非零替代、衰减与覆盖

{powert}
已知A标准化残余P效应设置为0.15和0.35。B是合成的有噪声表示，oracle投影系数约0.1413和0.3301，衰减约5.7%–5.8%；这不是实际Literal A/B的生物学衰减。功效按癌种平均raw统计量的上尾检验计算。系数CI覆盖率另以逐基因HC3区间对已知oracle系数评估，并以独立外层模拟作为MC误差单位，没有把相关基因计作独立重复。强替代下120/120拒绝的Wilson下限仍为0.96898，不能写作功效已确定为100%。

## 缺失掩码与数值边界

全部3,116基因压力测试保留真实gene-specific掩码及88个A/B支持不同单元。冻结的OV12基因校准面板恰好均有78个完整病例，因而没有检验非平凡的面板内缺失差异；不能事后替换面板来补成通过。压力测试覆盖这些掩码的计算可行性，但没有为所有缺失模式建立TypeI校准。MNAR、测量缺失与实际covariate分布仍未验证，详见MISSINGNESS_VALIDATION.md。

低于SD阈值及秩不足的设计均正确拒绝。另一个补充审计发现，条件数约1.9e10–1.9e13且被秩规则接受的3个设计，QR与直接SVD/lstsq partialR²相差2.14e-8至4.31e-6，超过1e-8比较界。更靠近/低于秩阈值的4个设计被拒绝。该审计在主校准后单独冻结，属于覆盖缺口诊断，不改变原始开发/资格门，不用于挽救结论。本轮没有添加回退算法或删基因。

## 合并统计量与资源

完成{len(stress)}个合成十癌种条件REML重复：固定历史观察到的癌种Jackknife SE，每次重新估计tau²；同时保存等权十癌种平均统计量。全部数值成功。这里资格仅限**计算可行性**，没有做合并统计量的多外层TypeI资格试验；压力测试的零参考区间不属于观察效应的CI。

诊断实现测得每次全20组合bootstrap约{cost:.5f}s；未来B9999的合成计算线性外推约{estimates[-1]['all20_synthetic_compute_seconds']/60:.2f}分钟，计入明确工程余量及历史预处理预算后的规划约{estimates[-1]['planning_seconds_low']/60:.1f}–{estimates[-1]['planning_seconds_high']/60:.1f}分钟。数值边界所需的未来实现可能改变这个估计；详情见REAL_DATA_PILOT_RESOURCE_ESTIMATE.md。资源可行不解除统计及数值门。

## 八项资格问题的回答

1. **共享权重能否保留跨基因依赖？** 能保留调整残差的同病例二阶交叉乘积（Rademacher逐次、Mammen期望），重新拟合后相关矩阵会改变。不能扩展为真实联合误差分布已验证。
2. **HC2或HC3哪种更可靠？** 本面板HC2/Rademacher得分最低；差异较小，四方法都未通过全部开发门，没有合格主要方案。
3. **Rademacher或Mammen有何差异？** 权重三、四阶矩不同；本面板Rademacher开发分数较低，共享Gram性质也有逐次/期望之别。不能用矩条件直接宣告校准优劣。
4. **是否有TypeI膨胀？** 开发阶段有最高9.17%的局部点估计和宽MC区间，未达到资格要求；独立候选面板较接近名义水平。不能据此证明无膨胀。
5. **真实缺失掩码有什么局限？** 条件化掩码不能识别MNAR；小面板覆盖不足、全规模测试仅验证计算，不能推广为真实缺失机制下的校准保证。
6. **条件REML是否可算？** 是，全部792个合成重复成功；统计TypeI可靠性尚未资格验证，固定观察SE也不构成无条件抽样分布。
7. **经验null是否超越解析参考？** 能在合成异方差下给出设计相关参考。例如候选独立面板B_fitted/A的null均值约0.010619，解析均值0.011628，体现有限样本参考可能变化。尚不能称为真实CPTAC的校准、无偏效应或生物学证据。
8. **真实模拟需要多少资源？** 有界压力测试峰值约{memory:.3f}GiB，单方法B9999计算外推几分钟、保守规划十几至几十分钟；这些只是未经真实设计及未来数值实现验证的估计，未执行真实模拟。

## 最终停止

**{decision}**。EMPIRICAL_NULL_FINAL_PROTOCOL.md明确记录了“无合格主要方法”和未解决门。下一步只能由人工审阅是否授权新的方法学修订；本轮没有追加重复直到通过，也没有放宽阈值。没有正式经验null-excess推断、真实蛋白结局bootstrap、CV、富集、主稿重写、公开归档更新或Phase1B1执行。
'''
 (O/'PHASE1B0_EXECUTIVE_REPORT.md').write_text(report)
 (O/'config/runtime.json').write_text(json.dumps(dict(python=sys.version,numpy=np.__version__,scipy=__import__('scipy').__version__,threads=1,seed=PLAN['seed'],executable=sys.executable),indent=2))
 print('REPORTS_COMPLETE',decision,flush=True)
if __name__=='__main__':main()
