from util import *
assert (O/'results/REPRODUCTION_PASS.json').exists() and (O/'results/MECHANISM_PASS.json').exists()
def md(name,s):(O/name).write_text(s)
r=pd.read_csv(O/'results/INDEPENDENT_REPEAT_METRICS.tsv',sep='\t');s=pd.read_csv(O/'FINAL_PREDICTIVE_SUMMARY.tsv',sep='\t');po=s[s.level=='POOLED'];nat=r[(r.support=='native')&(r.branch=='P')];tail=pd.read_csv(O/'results/TAIL_TOPK_DECOMPOSITION.tsv',sep='\t');t=pd.read_csv(O/'EXTREME_LOSS_CONTRIBUTION.tsv',sep='\t');m=pd.read_csv(O/'EXTREME_LOSS_MECHANISM_AUDIT.tsv',sep='\t');p=pd.read_csv(O/'INDEPENDENT_PREDICTION_REPRODUCTION.tsv',sep='\t');cases=pd.read_csv(O/'EXTREME_PREDICTION_CASES.tsv',sep='\t');ab=pd.read_csv(O/'AB_SUPPORT_DECOMPOSITION.tsv',sep='\t');raw=pd.read_csv(O/'results/BOUNDED_RNA_TRANSFORM_CHECK.tsv',sep='\t');rep=json.loads((O/'results/REPRODUCTION_PASS.json').read_text());mech=json.loads((O/'results/MECHANISM_PASS.json').read_text())
# Independently reconstruct historical-set rank comparisons from the newly reconstructed metrics.
parts=[]
for a in pd.read_csv(O/'results/REPRODUCED_GENE_METRICS.tsv.gz',sep='\t',usecols=['cancer','repeat','support','representation','gene_id','delta_r2'],chunksize=150000):
 parts.append(a[(a.support=='native')&a.gene_id.isin(S)])
a=pd.concat(parts).groupby(['cancer','representation','gene_id']).delta_r2.mean().rename('recomputed_predictive').reset_index();hist=pd.read_csv(P/'IN_SAMPLE_OUT_OF_SAMPLE_COMPARISON.tsv',sep='\t');hist=hist[(hist.support=='native')&hist.gene_id.isin(S)];j=a.merge(hist,on=['cancer','representation','gene_id'],validate='one_to_one');assert len(j)==62320 and np.allclose(j.recomputed_predictive,j.delta_r2,rtol=1e-10,atol=1e-10)
ranks=[]
for (c,tr),v in j.groupby(['cancer','representation']):
 rho=stats.spearmanr(v.partial_r2,v.recomputed_predictive).statistic;ref=pd.read_csv(P/'qc/IN_OUT_RELATIONSHIP_SUMMARY.tsv',sep='\t');ref=ref[(ref.cancer==c)&(ref.representation==tr)&(ref.branch=='S_historical')]
 if not len(ref):ref=pd.read_csv(P/'qc/IN_OUT_RELATIONSHIP_SUMMARY.tsv',sep='\t');ref=ref[(ref.cancer==c)&(ref.representation==tr)&(ref.n_genes==3116)]
 assert len(ref)==1 and np.isclose(rho,ref.iloc[0].spearman_partial_vs_predictive,rtol=1e-10,atol=1e-10)
 ranks.append(dict(cancer=c,representation=tr,n_genes=3116,spearman_partial_vs_predictive=rho,status='PASS',interpretation='DESCRIPTIVE_HISTORICAL_SELECTION_NO_GENE_INDEPENDENCE_TEST'))
write(O/'results/HISTORICAL_S_RANK_REPRODUCTION.tsv',ranks);rank=pd.DataFrame(ranks)
main=po[po.branch.isin(['P','S_fixed3116'])][['support','representation','branch','arithmetic_mean_delta_r2','q50','positive_fraction','mean_gene_test_coverage_full_frame']]
md('METRIC_DEFINITION_AUDIT.md',f'''# 冻结主要指标独立复算

**PASS**。使用保存逐病例M0/M1预测和原始分析矩阵独立累积误差，未调用历史生产拟合或指标函数。逐训练折重新由训练Y计算均值与总体方差，逐项核验保存值。复算{rep['gene_rows']:,}条基因×重复×支持×表示记录、1,200条分支重复均值，核验癌种与十癌种汇总。所有主指标保持原定义。

对基因g、重复r，先合并五折中的共同合法测试病例：

`ΔR²_gr = (Σ_i (Y_i−M0_i)² − Σ_i (Y_i−M1_i)²) / Σ_i (Y_i−mean(Y_training_fold(i)))²`。

M0含截距、log2G、WES纯度、CNV；M1添加P。分子和分母使用完全相同的M0/M1测试支持。分母是逐折训练均值构成的共同基线误差，不是测试均值SST；不平均五个折R²。训练标准化/方差均为ddof=0。只有n_test>0且基线分母>0才定义比值，其他保留NA。缺失和训练资格失败不以0补齐。

P分支在每个癌种×重复内对定义指标的基因等权，然后重复等权、十癌种等权；基因资格及其权重可随重复变化。S_fixed3116每次必须恰有3,116个可评价基因，否则固定目标不可得并保留NA。共同支持重新训练交集病例且要求A/B同时有资格；native A/B并非配对估计。负值全部保留。

数值核验容差为绝对1e−10加相对1e−10；大数量级SSE允许相应相对误差，不能把其绝对差当作指标失败。详细批次差异见PRIMARY_PREDICTIVE_METRIC_REPRODUCTION.tsv。生产结果没有被新结果覆盖。

{table(main)}

训练方差标准化损失增量为逐测试病例`(e0²−e1²)/var(Y_train_fold)`的基因内平均；ΔMSE、ΔRMSE、ΔMAE均按M0误差减M1误差，正值表示改善。这些支持性指标不替代ΔR²。
''')
md('TAIL_CONCENTRATION_REPORT.md',f'''# 极端损失贡献分解

固定审计单元为癌种×基因×重复；按其对原始十癌种等权平均的**负向加权贡献**排序，native/common分别排序。单元权重为`1/(10 cancers ×10 repeats ×该癌种该重复可评价基因数)`。同一基因不同重复可多次入列；这里的top100不是100个不同基因。规则在AUDIT_CONTRACT.json中于结果复算前冻结。

{table(tail[['support','top_k','weighted_contribution','share_of_total_negative_contribution','share_of_net_negative_mean','remaining_original_weight_contribution']])}

remaining_original_weight_contribution仅为原均值减指定贡献的代数余项，既未重新归一化，也不是去极值后的替代结果。全部基因和病例保持在原始指标内。主均值对负尾的敏感性是真实的模型性能特征，不能只报中位数掩盖它。

原生支持的最负十个单元：

{table(t[t.support=='native'].sort_values('weighted_contribution').head(10)[['cancer','gene_id','repeat','n_test','delta_r2','baseline_sse','sse0','sse1','weighted_contribution']])}

完整top100及每癌种最差单元见EXTREME_LOSS_CONTRIBUTION.tsv。所有有界审计测试病例的实际Y、预测、原尺度/训练标准化预测变量、方差和分母见EXTREME_PREDICTION_CASES.tsv。未删除极端单元。
''')
worst=cases.loc[cases.weighted_contribution_to_pooled_mean.idxmin()];wm=m[(m.cancer==worst.cancer)&(m.gene_id==worst.gene_id)&(m['repeat']==worst['repeat'])&(m.support==worst.support)&(m.fold==worst.fold)];w=wm.iloc[0]
# Aggregate only folds with scored observations and attribute only supported diagnostics, never every fold.
scored=m[m.n_scored>0];cause=scored.groupby(['support','cause']).size().rename('n_scored_folds').reset_index()
md('EXTREME_LOSS_CAUSE_REPORT.md',f'''# 极端预测来源

**最主要Literal A极端损失可独立复现，并有直接外推证据；没有发现需要停止发表资格审查的预测实现错误。** 审计范围是冻结top100 native与top100 common的并集，加每癌种最差native单元；共{mech['selected_cancer_gene_repeat_units']}个不同癌种×基因×重复单元，{mech['independent_scalar_fits']:,}组有界独立M0/M1拟合（每组分别拟合两个嵌套模型）。不是重新运行全量CV。

独立实现对训练病例自行标准化，并以SciPy SVD最小二乘分别拟合M0/M1，按相同病例对比保存预测。最大相对预测差异为{p.relative_prediction_difference.max():.6g}，容差1e−7。未替换历史预测。生产前述最极端单元的历史100位高精度核验也原样保留于Phase2A/qc/HIGH_PRECISION_EXTREME_PREDICTION.tsv；本轮不冒称重新执行了所有高精度拟合。

## 最极端病例的证据链

癌种{worst.cancer}，基因{worst.gene_id}，重复{int(worst['repeat'])}，折{int(worst.fold)}，病例{worst.case_id}。训练n={int(w.n_train)}，该折测试n={int(w.n_scored)}；实际蛋白{worst.actual_protein:.7g}，M0预测{worst.M0_prediction:.7g}，M1预测{worst.M1_prediction:.7g}。M0平方误差{worst.squared_error_M0:.7g}，M1平方误差{worst.squared_error_M1:.7g}。

训练P范围[{w.train_P_min:.10g}, {w.train_P_max:.10g}]；测试P={worst.raw_P:.10g}。训练P SD={w.train_P_SD:.7g}，经M0残余化后方差={w.P_residual_variance:.7g}。测试P残差相对训练残差SD为{worst.P_residual_z:.7g}；测试设计杠杆为{worst.test_design_leverage:.7g}，训练最大杠杆{w.max_train_leverage:.7g}。设计秩{int(w['rank'])}、条件数{w.condition:.7g}。这直接支持训练支持之外的预测外推，不能从全数据条件数推断训练折没有问题。

该基因重复的共同评价分母={w.gene_repeat_test_baseline:.7g}，每测试病例基线误差/病例加权训练方差={w.baseline_per_test_over_training_variance:.7g}。是否达到预冻近零标准：{int(w.near_zero_denominator)}。冻结近零门为比值<1e−6；不得单凭ΔR²极大就归因分母接近零。

## RNA表示与证据边界

有界扫描直接读入原存储的转录本表达行，重建A=`2^stored`、B=`2^stored−1`，逐病例P与历史矩阵一致。存储0在A中成为1，在B中成为0；同一基因全部转录本为0时，A仍有人工地板组成，B总量为0且P未定义。这是两种字面逆转换对同一存储值的数学后果，不能据此认定哪一种恢复了真实生物表达。极小正值门为0<stored≤1e−6，同时记录B逆变换小正值。分布见results/BOUNDED_RNA_TRANSFORM_CHECK.tsv。

最极端训练折全部转录本存储0的病例数为{int(w.n_allzero_RNA_training_cases)}，测试中为{int(w.n_allzero_RNA_test_cases)}；训练存储0比例{w.train_stored_zero_fraction:.6g}。近乎恒定P的训练支持与少数非地板测试组成并存，放大了M1外推。大系数可以描述这一拟合，但本轮没有独立的扰动敏感性证据，不额外宣称VERIFIED_COEFFICIENT_INSTABILITY。没有证据将其归于蛋白功能丢失。

## 全部有界单元的诊断

{table(cause)}

UNRESOLVED表示该折不满足预冻外推/近零分母直接证据门；不是实现错误，也不强行统一为同一种原因。包含0个评分病例的拟合不计入本表。异常集的机制标签并不覆盖全部原始基因。总体负向结论还由共同支持和历史3116集合、均值方向及分布支持，不能只靠最差一个单元论证。
''')
md('AB_EXTREME_LOSS_COMPARISON.md',f'''# A/B支持变化

{table(main)}

native A与B的原始病例支持不同，不能称为配对估计。共同支持按gene-specific交集训练与测试，重新标准化并重新拟合，且两表示必须同时具有训练资格。基因资格、训练均值基线分母和每次可评价基因等权权重均可能变化；十癌种等权规则保持不变。

在有界审计的{len(ab)}个基因×重复×折记录中，A训练成员变化{int(ab.training_case_membership_changed.sum())}条，评分测试成员变化{int(ab.scored_test_membership_changed.sum())}条；训练系数也重新估计。B训练支持一致{int(ab.B_native_common_training_equal.sum())}/{len(ab)}，B评分支持一致{int(ab.B_native_common_scoring_equal.sum())}/{len(ab)}。这些是审计单元计数，不外推成所有基因的比例。

B总RNA为0的病例退出共同支持，使A原生支持中的地板P结构与训练资格改变。最极端native损失单元在common中可能失去资格而变为NA，不能把这种消失写为同一基因效应变小；仍可评价的单元也因重新训练而改变系数、评分病例与分母。各单元完整数值见AB_SUPPORT_DECOMPOSITION.tsv。

本轮没有构造固定系数/交换支持的混合反事实模型，故无法把总差异唯一拆成病例、资格、系数、分母及权重的因果贡献。以上为记录支持的联合变化解释，不是单因素归因。共同支持是另外的描述性目标，不替换原始主要平均值。B pooled恰与native相同不等于A/B原始支持相同。
''')
md('PREDICTIVE_DISTRIBUTION_REPORT.md',f'''# 预测分布与方向

下表均来自独立复算。FINAL_PREDICTIVE_SUMMARY.tsv同时提供每癌种、每支持和表示的q01/q05/q25/q50/q75/q95/q99、正负比例、既有标准化损失及ΔMSE/ΔRMSE/ΔMAE。

{table(po[po.branch=='P'][['support','representation','arithmetic_mean_delta_r2','q01','q05','q25','q50','q75','q95','q99','positive_fraction','negative_fraction','standardized_loss_increment','delta_mse','delta_rmse','delta_mae']])}

这些分位数先在各癌种×重复的可评价基因分布内计算，再按重复与癌种等权平均；不是把所有基因/病例堆叠后的分位数。正向比例也采用相同顺序，分母是每个癌种×重复中主要ΔR²已定义的P基因，不是10,795全部候选、3,116历史集合或1,027病例。

native A/B的20个癌种×表示平均中，负向{int((nat.groupby(['cancer','representation']).delta_r2.mean()<0).sum())}/20；200个癌种×表示×重复平均中，负向{int((nat.delta_r2<0).sum())}/200。十癌种汇总在各重复也均为负。约34%基因有正向增量与总体均值为负并不矛盾，负尾和正负幅度不对称。共同支持的LSCC/A有小的正癌种均值，不能把20/20结论移到共同支持总体。

S历史集合的样本内partial R²与样本外重复平均ΔR²秩相关已从新复算逐基因指标独立复核，20个组合均与历史表一致；A范围{rank[rank.representation=='A'].spearman_partial_vs_predictive.min():.6g}–{rank[rank.representation=='A'].spearman_partial_vs_predictive.max():.6g}，B范围{rank[rank.representation=='B'].spearman_partial_vs_predictive.min():.6g}–{rank[rank.representation=='B'].spearman_partial_vs_predictive.max():.6g}。见results/HISTORICAL_S_RANK_REPRODUCTION.tsv。较高秩相关描述基因间相对排序，不保证平均收益，不消除历史全数据选择。未把基因或重复视为独立样本作显著性检验。

重复CV仅表示同一批病例的划分敏感性；没有总体置信区间、独立复制或外部验证解释。支持性稳健摘要不替代原算术均值。
''')
coverage=[]
for c in C:
 d=matrix(c)
 for tr in 'AB':coverage.append(dict(cancer=c,representation=tr,n_framework_cases=len(d['case_ids']),n_candidate_genes=len(d['gene_ids']),candidate_case_denominator=len(d['case_ids'])*len(d['gene_ids']),observed_complete_pairs=int(d[tr+'_mask'].sum()),zero_complete_case_count=int((d[tr+'_mask'].sum(0)==0).sum()),B_subset_A=int(np.all(~d['B_mask']|d['A_mask']))))
write(O/'results/COVERAGE_DENOMINATOR_CHECK.tsv',coverage);cov=pd.DataFrame(coverage);cc=pd.read_csv(P/'qc/CASE_PREDICTION_COVERAGE.tsv',sep='\t');zero=cc[cc.not_evaluable==1]
md('PREDICTIVE_COVERAGE_FINAL_AUDIT.md',f'''# 预测覆盖率与适用总体

P主分析从10,795个注释候选基因开始，各癌种病例数固定于完整病例框架，不先按全数据蛋白拟合成功筛选。每基因测试覆盖率=`该重复实际M0/M1共同评分病例数 / 该癌种完整病例框架病例数`，随后所有候选基因等权（未预测者为0），重复等权、癌种等权。因此它是全候选×病例框架的平均覆盖率，不是只对有预测基因或已观测病例的条件覆盖率。

{table(po[po.branch.isin(['P','S_fixed3116'])][['support','representation','branch','mean_gene_test_coverage_full_frame','mean_gene_test_coverage_among_observed','n_primary_genes']])}

among_observed列另以gene-specific完整可观测病例为分母；无观测基因的条件比值不可定义并不纳入该条件均值。两种分母不能混写。~49%的P全框架覆盖同时反映蛋白/预测变量缺失、训练n≥50、变异/数值资格以及共同支持伙伴规则，不表示约一半患者被完全排除。

{table(cov[['cancer','representation','n_framework_cases','candidate_case_denominator','observed_complete_pairs','zero_complete_case_count']])}

历史病例覆盖表中{len(zero)}个表示×病例单元、{zero[['cancer','case_id']].drop_duplicates().shape[0]}个不同病例从未得到任何基因预测，完整身份保留在Phase2A/qc/CASE_PREDICTION_COVERAGE.tsv。各癌种均保留在分析框架。基因不可评价记录保留在Phase2A/qc/NEVER_EVALUATED_GENES.tsv；不能将NA解释为零增量。

本轮直接核验每癌种B完整掩码均为A子集。全量逐病例指标复算仅在保存预测的共同有限支持上计分，并以实际训练掩码重新计算基线，保持原覆盖定义。历史S约97%的高覆盖来自事后已稳定可估计集合，不能称为P的普遍覆盖或独立验证。观察缺失可能MNAR，本轮没有修正这种选择。

结论适用于源矩阵中训练资格通过并可观测的内部留出病例；不能外推所有候选基因、所有患者或独立队列。训练内处理有记录，源矩阵上游归一化、批次与原始aliquot协调仍不能完全追溯；保留Phase2A的PARTIAL泄漏资格，不升级为完整前瞻性流程。
''')
claims=[
 ('A','CONDITIONAL','主要转录本比例提供有限样本内额外解释量','Phase1A_R/S2_DS3116_META_ANALYSIS.tsv','A raw=.0255992; B=.0250784；事后稳定集合条件推断，非外部收益'),
 ('B','CONDITIONAL','统一基因组成后仍存在癌种异质性','Phase1A_R/S2_DS3116_META_ANALYSIS.tsv','A I2=.90723; B=.90475；PI跨越.02；共同基因不等于共同病例'),
 ('C','DESCRIPTIVE_ONLY','观察增量高于指定解析参考','Phase1A_R/S2_DS3116_META_ANALYSIS.tsv','analytic excess A=.0149616, B=.0144348；不是已验证真实经验零校准或无偏效应'),
 ('D','SUPPORTED','冻结模型和可评价总体下两表示未产生一致平均样本外收益','FINAL_PREDICTIVE_SUMMARY.tsv','native20/20癌种表示及200/200重复均负；共同支持及S pooled均负；不证明等于零'),
 ('E','SUPPORTED','原始增量幅度依赖RNA表示与分析支持','AB_SUPPORT_DECOMPOSITION.tsv','native/common A幅度差巨大；训练/资格/测试/分母/权重联合变化不可唯一拆因'),
 ('F','SUPPORTED','样本内解释增量不保证本研究的平均样本外收益','results/HISTORICAL_S_RANK_REPRODUCTION.tsv','高秩相关与负平均增量并存；不声称所有高样本内基因失败'),
 ('G','CONDITIONAL','最主要极端预测损失有可核验来源','EXTREME_LOSS_MECHANISM_AUDIT.tsv; INDEPENDENT_PREDICTION_REPRODUCTION.tsv','有界独立复算支持外推与表示地板；部分折UNRESOLVED，不泛化全部异常'),
 ('X1','NOT_ESTABLISHED','所有转录本组成信息均无预测价值','NA','只测试一个主要比例及冻结线性模型'),
 ('X2','NOT_ESTABLISHED','主要转录本比例不存在任何生物学作用','NA','预测阴性不能排除生物作用'),
 ('X3','NOT_ESTABLISHED','预测增量已被证明等于零','NA','未作等效性推断；观察均值负且有限支持'),
 ('X4','NOT_ESTABLISHED','已完成外部验证','NA','仅源队列内部病例留出'),
 ('X5','NOT_ESTABLISHED','获得无偏生物学效应','NA','分析性/条件性指标，不是因果效应'),
 ('X6','NOT_ESTABLISHED','已完成真实CPTAC经验零校准','NA','仅12基因合成面板限定资格'),
 ('X7','NOT_ESTABLISHED','已验证蛋白异构体功能损失','NA','基因级蛋白结局，未测异构体功能')]
write(O/'FINAL_CLAIM_EVIDENCE_MATRIX.tsv',[dict(claim_id=i,status=st,claim=cl,evidence_file=ev,boundary=bd) for i,st,cl,ev,bd in claims])
md('FINAL_SCIENTIFIC_CONCLUSIONS.md','''# 最终科学结论冻结

本研究在十癌种CPTAC源队列中，针对一个注释确定的主要转录本比例，区分样本内拟合信息与内部病例留出预测增量。该比例具有小幅平均样本内解释增量；统一事后稳定基因集合后癌种异质性仍明显。指定解析参考之上的差异仅作为条件性描述敏感性结果保留。

冻结线性模型在两种RNA字面表示下均没有一致的平均内部样本外收益。约三分之一可评价基因呈正向增量，说明这一结论不能改写成所有基因无价值。最极端Literal A损失可复现，训练组成支持狭窄与测试外推具有直接证据；其幅度与表示地板、训练/测试支持和资格共同有关。共同支持与历史集合的负向汇总保留，阴性平均结果并不只由一个极端基因成立。

原始S2仍为3,126基因，未被重新定义。S2_DS3116仅为POST_HOC_NUMERICAL_STABILITY_SENSITIVITY；其推断条件于选中稳定集合且未纳入选择不确定性。历史不可估计、数值失败和开发阶段bootstrap失败全部保留。12基因合成面板通过仅属于限定方法资格，不能包装成真实目标校准或新的统计学方法。

最终贡献是对一个明确转录本组成摘要的适用边界作可复现评价：小的样本内增量可与平均预测收益缺失并存，RNA表示和可评价支持决定性能解释。不得声称泛化否定转录本信息、证明零效应、蛋白功能损失、因果机制、无偏效应、外部验证或真实CPTAC经验零校准。所有逐项主张见FINAL_CLAIM_EVIDENCE_MATRIX.tsv。
''')
md('FINAL_MANUSCRIPT_BLUEPRINT.md','''# 定向改稿蓝图（未执行主稿改写）

目标期刊：BMC Genomics。暂定标题：

**In-Sample Explanation and Out-of-Sample Prediction of Protein Abundance Using Principal Transcript Proportions Across Ten Cancer Proteogenomic Cohorts**

## 叙事与贡献

核心问题为：在总RNA、纯度与CNV之外，一个参考主要转录本比例是否同时提供样本内信息和病例留出预测增量。正文围绕解释与预测的区别组织，报告两表示全部原始结果。原始S2与S2_DS3116、P预测框架的目标关系用一张表说明，避免混成一个总体。期刊与竞争文献依据见FINAL_JOURNAL_SELECTION.md，不再扩展文献搜索或新增分析。

## Introduction

约500–650词、四段：蛋白丰度与总RNA之间的剩余变异；转录本组成摘要的具体增量问题；既有预测研究与本问题的区别；本研究目标及解释/预测双评价。文献密度控制在必要背景，避免功能丢失或机制发现叙事。与Arnaout 2026的差别按已经核实的总体、预测变量、癌种建模和指标描述，不宣称性能优越。

## Methods

报告1,027病例、10癌种、数据来源及源矩阵既有归一化局限；GENCODE/MANE/APPRIS规则；两种未解决的字面逆转换；原始S2、稳定集合和P候选框架；模型、partial R²、解析参考、固定分母Jackknife及历史条件性meta-analysis；病例级10×5 CV、训练内标准化/资格、共同支持重训、共同基线ΔR²与各级等权。明确不按结果调参，没有推断性CV置信区间。保留真实未解决限制，不把限定合成方法资格写成真实校准。

## Results

1. 队列与分析总体、可评价覆盖。
2. 有限样本内解释量及原始/统一集合关系。
3. A/B共同支持敏感性与统一基因后的癌种异质性，保留HK CI/PI各自解释。
4. 主要样本外原算术均值、分布及正向比例，随后共同支持与历史S敏感性；分别说明20/20和200/200的native范围。
5. 最主要极端预测案例：病例、折、训练P残差变化、外推、分母与独立复现；不报替代去极值均值。

## Discussion

约1,100–1,400词，明显长于Introduction：先概括小解释增量、异质性与平均预测阴性；再比较已有蛋白预测任务；解释源RNA转换未定与地板组成、训练支持和外推；说明正基因比例和高秩相关不能保证平均收益；最后集中报告上游归一化/批次、缺失与资格、历史选择、同队列CV和基因级蛋白结局限制。结尾提出针对明确比例摘要的有限结论，不扩展为功能蛋白丢失或所有转录本信息无用。

## 图表与补充

沿用既有Figure_A–F及已有表作为素材，改稿获授权后再按正文主线整合；本轮不新增图、不改文件。正文建议三至四组核心图和一至两张总体/结果表。图中保留native极端幅度，并用明确标注的另一面板展示中心分布；不能用坐标或筛选隐藏原结果。

补充放完整统计审计、P资格/覆盖、事后稳定集合、历史S2失败、数值核验、全量CV指标和有界异常病例表。保留开发失败与限定12基因合成方法资格范围。历史执行日志供审计，不堆入正文。补充索引直接指向现有结果；公开归档本轮不变。

## 改稿前后核对

核对所有正文数字对应冻结结果，区分partial R²、ΔR²、解析超额和区间类型；逐句审查功能/因果/外部验证表述；Introduction与Discussion先做结构/引用密度诊断。使用可编辑格式并遵守用户既有作者/声明事实，不自动生成PDF或提交文件。本蓝图不构成主稿修改授权。下一步须人工审核，停止追加统计补救。
''')
# Qualification is a bounded scientific judgment, not an acceptance guarantee.
gates=[('G1_HISTORICAL_INTEGRITY','PENDING_AFTER_HASH','Before 2918 PASS; after-run verification required'),('G2_PRIMARY_METRIC','PASS',f"{rep['gene_rows']} gene-support-representation-repeat rows reproduced; all hierarchical means agree"),('G3_BOUNDED_PREDICTIONS','PASS',f"{len(p)} independently fitted M0/M1 pairs; max relative difference {p.relative_prediction_difference.max():.6g}"),('G4_EXTREME_LOSS_SOURCE','PASS_WITH_BOUNDED_UNRESOLVED', 'Dominant native A tail verified extrapolation; not every selected fold uniquely attributed'),('G5_AB_COMPARABILITY','PASS_CONDITIONAL','Native unpaired; common jointly retrained; component causal attribution not identified'),('G6_NEGATIVE_CONCLUSION','PASS_RESTRICTED_SCOPE','20/20 native cancer means and 200/200 repeat means negative; no zero-equivalence/general-information-null claim'),('G7_COVERAGE_LEAKAGE','PARTIAL_KNOWN_LIMITATION','Candidate-case denominators verified; upstream source preprocessing unresolved; internal-only'),('G8_HISTORICAL_SELECTION','CONDITIONAL','S3116 not independent primary/predictive validation; original S2 unchanged'),('G9_JOURNAL_READINESS','READY_FOR_BMC_GENOMICS_REWRITE','Scientific audit supports a directional rewrite; no acceptance claim'),('G10_SCOPE_STOP','PASS','No new full CV/bootstrap/model/enrichment/manuscript/archive update')]
write(O/'FINAL_PREDICTIVE_QUALIFICATION.tsv',[dict(gate=g,status=st,evidence=e) for g,st,e in gates])
md('PHASE2A_R_EXECUTIVE_REPORT.md',f'''# Phase2A-R：最终预测审计与发表裁决

执行日期：2026-11-28。裁决：**READY_FOR_BMC_GENOMICS_REWRITE**，仅表示具备定向改稿的科学依据，主稿改写仍待人工授权。首选BMC Genomics，备选PLOS ONE、Journal of Proteomics，依据与分区来源见FINAL_JOURNAL_SELECTION.md。

独立复算保存预测的{rep['gene_rows']:,}条基因级记录以及1,200条分支重复均值，与历史指标一致。最主要Literal A异常预测经有界独立标量回归复现，直接证据支持狭窄训练组成支持之外的外推；未发现预测实现错误。

{table(main)}

native全部20个癌种×表示与200个癌种×表示×重复均值均负。共同支持和历史S汇总仍负，约34%的可评价基因正向；不能声称所有转录本信息无价值或证明效应等于零。极端负尾必须与分布一起报告，不能删去后替换主均值。

最负病例：{worst.cancer}/{worst.gene_id}/repeat{int(worst['repeat'])}/fold{int(worst.fold)}/{worst.case_id}。P测试值{worst.raw_P:.7g}超出训练范围[{w.train_P_min:.7g},{w.train_P_max:.7g}]，残差尺度外推{worst.P_residual_z:.7g}，M1预测{worst.M1_prediction:.7g}。评价分母没有达到预冻近零门。RNA存储0的两种逆转换产生不同地板/缺失支持；共同支持同步改变训练、资格、系数、测试及分母，不能唯一拆分其贡献。

## 保留边界

P覆盖率的分母是完整候选×病例框架；缺失和资格选择限制适用总体。S3116仍为事后历史选择敏感性，原始S2不变。上游源归一化/批次与原始aliquot处理未完全可追溯。内部重复CV不等于外部复制；解析超额不等于真实经验零校准；基因级蛋白丰度不等于异构体功能损失。部分有界审计折未满足预冻机制门，保留UNRESOLVED。

## 交付与停止

全部审计、逐例证据、主张矩阵、期刊比较和改稿蓝图保存在本目录。历史资产运行前2,918项PASS；运行后完整性以HISTORICAL_ASSET_INTEGRITY_REPORT.md和manifests/HISTORY_AFTER.tsv最终状态为准。未重跑正式全量CV、未新增bootstrap或模型、未改稿、未更新公开归档。

```text
PHASE2A_R_STATUS = COMPLETE_STOPPED_FOR_HUMAN_REVIEW
PHASE2A_R_DECISION = READY_FOR_BMC_GENOMICS_REWRITE
PRIMARY_METRIC_REPRODUCTION = PASS
EXTREME_LITERAL_A_LOSS_CAUSE = VERIFIED_EXTRAPOLATION_WITH_RNA_REPRESENTATION_AND_SUPPORT_DEPENDENCE
PREDICTIVE_IMPLEMENTATION_QUALIFICATION = PASS_FOR_REPRODUCED_METRICS_AND_BOUNDED_REFITS
NEGATIVE_PREDICTIVE_CONCLUSION_STATUS = SUPPORTED_WITH_FROZEN_MODEL_AND_EVALUABLE_POPULATION_SCOPE
FINAL_SCIENTIFIC_CONTRIBUTION = LIMITED_IN_SAMPLE_INFORMATION_DOES_NOT_GUARANTEE_AVERAGE_INTERNAL_HELD_OUT_GAIN
RECOMMENDED_JOURNAL = BMC_GENOMICS
PUBLICATION_READINESS = READY_FOR_DIRECTIONAL_REWRITE_REVIEW_NOT_SUBMISSION
ADDITIONAL_ANALYSIS_AUTHORIZATION = FALSE
REAL_DATA_BOOTSTRAP_AUTHORIZATION = FALSE
MANUSCRIPT_REWRITING_AUTHORIZATION = FALSE
PUBLIC_ARCHIVE_UPDATE_AUTHORIZATION = FALSE
```

本轮完成后停止，等待人工审核。
''')
print('REPORTS_COMPLETE',flush=True)
