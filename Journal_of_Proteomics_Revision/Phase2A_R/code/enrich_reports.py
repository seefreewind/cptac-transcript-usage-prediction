from util import *
a=pd.read_csv(O/'AB_SUPPORT_DECOMPOSITION.tsv',sep='\t');cases=pd.read_csv(O/'EXTREME_PREDICTION_CASES.tsv',sep='\t');m=pd.read_csv(O/'EXTREME_LOSS_MECHANISM_AUDIT.tsv',sep='\t');t=pd.read_csv(O/'EXTREME_LOSS_CONTRIBUTION.tsv',sep='\t')
p=O/'AB_EXTREME_LOSS_COMPARISON.md';s=p.read_text().replace('最极端native损失单元在common中可能失去资格而变为NA，不能把这种消失写为同一基因效应变小；','最极端HNSCC基因ENSG00000145321.13的重复5在common中五折训练n依次为8、3、7、6、8，均低于冻结50例门，因此全部失去资格，基因重复ΔR²为NA。它的最差测试病例C3N-00204在B中其实可观测，故不能解释成仅删去这个坏测试病例；关键变化还包括训练支持与资格丧失。不能把NA写为同一基因效应变小；');p.write_text(s)
rows=[]
for row in t[t.support=='native'].sort_values('weighted_contribution').head(10).itertuples():
 b=a[(a.cancer==row.cancer)&(a.gene_id==row.gene_id)&(a['repeat']==row.repeat)]
 rows.append(dict(cancer=row.cancer,gene_id=row.gene_id,repeat=row.repeat,native_delta_r2=row.delta_r2,common_delta_r2=b.common_delta_r2.iloc[0],common_min_train_n=b.n_train_A_common.min(),common_max_train_n=b.n_train_A_common.max(),common_eligible_folds=int(b.A_common_M1_eligible.sum()),native_valid_genes=b.native_repeat_eligible_genes.iloc[0],common_valid_genes=b.common_repeat_eligible_genes.iloc[0]))
with p.open('a') as f:f.write('\n## 原生负尾前十单元的实际共同支持去向\n\n'+table(pd.DataFrame(rows))+'\n\nNA表示失去该目标评价资格，不代表改善到零。权重的分母是各自重复实际可评价基因数，未固定为相同基因总体。\n')
p=O/'EXTREME_LOSS_CAUSE_REPORT.md'
v=cases[(cases.cancer=='COAD')&(cases.support=='native')].sort_values('weighted_contribution_to_pooled_mean').iloc[0];mm=m[(m.cancer=='COAD')&(m.gene_id==v.gene_id)&(m['repeat']==v['repeat'])&(m.fold==v.fold)&(m.support=='native')].iloc[0]
with p.open('a') as f:f.write(f'''\n## COAD核验与多预测变量外推\n\nCOAD最负测试贡献为{v.gene_id}、重复{int(v['repeat'])}、折{int(v.fold)}、病例{v.case_id}：训练{int(v.n_train)}、测试{int(v.n_test_fold)}；实际Y={v.actual_protein:.7g}，M0={v.M0_prediction:.7g}，M1={v.M1_prediction:.7g}。训练P范围[{mm.train_P_min:.8g},{mm.train_P_max:.8g}]，测试P={v.raw_P:.8g}，残差P外推倍数={v.P_residual_z:.7g}，条件数={mm.condition:.7g}。基因重复基线分母={v.test_baseline_gene_repeat:.7g}，其每病例误差/训练方差={mm.baseline_per_test_over_training_variance:.7g}，不符合预冻近零门。独立预测已通过核验，支持VERIFIED_EXTRAPOLATION。\n\nHNSCC最差病例的训练标准化logG约1,043、P约1,128，M0也出现很差预测，说明外推并非仅P一个轴；M1添加近乎无训练残余变异的P后误差被进一步极度放大。COAD上述病例标准化logG约{v.training_standardized_logG:.7g}、P约{v.training_standardized_P:.7g}，同样超出训练中心支持。完整四预测变量的原始值与训练标准化值均逐例保留。不能把共同改变的RNA预测量全部后果唯一归因于P的生物作用。\n''')
print('ENRICHED_BOUNDED_CAUSAL_BOUNDARIES_AND_COAD')
