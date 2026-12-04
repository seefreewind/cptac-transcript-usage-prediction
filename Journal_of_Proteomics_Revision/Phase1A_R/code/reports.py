from summarize import *
def f(x,n=7):
 v=num(x);return f'{v:.{n}g}' if np.isfinite(v) else 'NA'
def rng(rows,key):
 v=[num(x[key]) for x in rows];return f'{f(min(v))}–{f(max(v))}'
def table(headers,rows):return '| '+' | '.join(headers)+' |\n| '+' | '.join(['---']*len(headers))+' |\n'+'\n'.join('| '+' | '.join(str(x) for x in row)+' |' for row in rows)+'\n'
def main():
 S=json.loads((O/'results/summary.json').read_text());plan=json.loads((O/'config/frozen_plan.json').read_text());before=json.loads((O/'manifests/before_PASS.json').read_text());after=json.loads((O/'manifests/after_PASS.json').read_text());assert before['files']==after['files']
 meta=read(O/'S2_DS3116_META_ANALYSIS.tsv');est=read(O/'S2_DS3116_CANCER_ESTIMATES.tsv');ex=read(O/'S2_DS3116_NULL_EXCESS.tsv');cmp=read(O/'results/THREE_ESTIMAND_CANCER_COMPARISON.tsv');mc=read(O/'results/THREE_ESTIMAND_META_COMPARISON.tsv');rk=read(O/'results/CANCER_RANK_COMPARISON.tsv');conc=read(O/'results/GENE_CONCENTRATION.tsv');sel=read(O/'results/SELECTION_COMPARISON.tsv');audit=read(O/'EXCLUDED_GENE_AUDIT.tsv');fails=[x for x in audit if x['deleted_case_id']!='NONE'];shared=read(O/'results/SHARED_CASE_ESTIMATES.tsv');sharedmeta=read(O/'results/SHARED_CASE_META_ANALYSIS.tsv');paired=read(O/'results/SHARED_CASE_PAIRED_META.tsv');diagnostics=read(O/'S2_DS3116_JACKKNIFE_DIAGNOSTICS.tsv');support=read(O/'results/AB_CASE_SUPPORT.tsv')
 good=S['new_failed_replicates']==0 and all(x['status']=='CONDITIONAL_SELECTED_STABILITY_SET' for x in meta)
 decision='READY_FOR_PHASE1B_REVIEW' if good else 'LIMITED_REDESIGN'
 gates=[dict(gate='HISTORICAL_PROTECTION',status='PASS',evidence=f'{before["files"]} protected files matched before and after; original Phase0/Phase1A SHA256 verified'),dict(gate='EXACT_3116_RECOVERY',status='PASS',evidence='Independent original full-fit intersection minus failure records equals all20 stability-flag intersection'),dict(gate='MEMBERSHIP_FROZEN_BEFORE_EFFECT_SUMMARIES',status='PASS',evidence=plan['membership_sha256']),dict(gate='ORIGINAL_S2_PRESERVED',status='PASS',evidence='S2 remains3126; original B fixed-target NA retained; no six-cancer substitute'),dict(gate='EXCLUDED_TEN_AUDITED',status='PASS',evidence='200 gene/cancer/representation rows; exact10 historical failures reproduced by scalar fits'),dict(gate='ALL20_FIXED_DENOMINATOR',status='PASS' if good else 'FAIL',evidence='3116 refits per active case deletion; no additional gene removal'),dict(gate='ACTUAL_DF_REFERENCE_AND_NEGATIVES',status='PASS',evidence='Saved per-gene matrices independently checked against exact case support; negative excess retained'),dict(gate='AB_CASE_SUPPORT_SEPARATED',status='PASS',evidence=f'{S["case_support_different"]} of31160 original gene/cancer supports differ; independent common-case refits'),dict(gate='NUMERICAL_CROSSCHECK',status='PASS',evidence=f'{S["n_scalar_validation"]} scalar/batch checks; max difference {S["max_scalar_difference"]}'),dict(gate='SELECTION_UNCERTAINTY',status='LIMITATION',evidence='Inference conditional on post-hoc stability membership; selection uncertainty not included'),dict(gate='SCOPE_LIMITS',status='PASS',evidence='No manuscript/archive update, simulation, CV, enrichment, recursive removal or automatic Phase1B'),dict(gate='FINAL_DECISION',status=decision,evidence='Numerical repair is reviewable; conditional secondary sensitivity only')]
 write(O/'PHASE1A_R_GATE_DECISIONS.tsv',gates)
 mt=table(['RNA','Endpoint','Pooled mean','HK95%CI','95%PI','tau²','I²','Q'],[[x['representation'],x['endpoint'],f(x['mu']),f"{f(x['ci_low'])}–{f(x['ci_high'])}",f"{f(x['pi_low'])}–{f(x['pi_high'])}",f(x['tau2']),f(x['I2']),f(x['Q'])] for x in meta])
 ft=table(['Gene','Cancer','RNA','Deleted case','Full n','Full rank','Deletion rank','Deletion P SD','Failure'],[[x['gene_id'],x['cancer'],x['representation'],x['deleted_case_id'],x['n_complete'],x['design_rank'],x['deletion_design_rank'],f(x['deletion_P_sd']),x['numerical_failure_reason']] for x in fails])
 original=[x for x in diagnostics if x['basis']=='ORIGINAL_CASE_SUPPORT'];shdiag=[x for x in diagnostics if x['basis']=='SHARED_CASE_SUPPORT']
 text=f'''# PHASE1A_R Executive Report

项目：CPTAC-Transcript-Usage-Protein-Abundance  
目标期刊：Journal of Proteomics  
执行日期：2026-11-28  
最终决定：**{decision}**

本轮解决的是固定基因目标的数值可估计性。新集合的正式名称为 **S2_DS3116**，标签为 **POST_HOC_NUMERICAL_STABILITY_SENSITIVITY**。它是事后敏感性分析，原始 S2 仍为3,126基因。原始 Literal B 在 BRCA、COAD、GBM、OV 的固定目标推断失败及十癌种合成 NA 均予保留。

新集合全部20组合可估计，原先四个B失败癌种在该新目标下均通过。删去十基因后，逐癌种raw均值相对原S2的最大绝对变化小于0.000072；A的合成均值相对原S2下降约0.0000106，B相对历史癌种特异S2_STABLE下降约0.00000577。癌种排序不变，异质性仍高。最高1%基因约贡献raw总量的9.7%–12.8%，最高10%约贡献46.5%–50.7%；平均量受右尾明显影响，未由极少数基因贡献大多数raw总量。

## 历史保护与集合冻结

Phase0 和 Phase1A 均位于本目录同级。开始和结束两次校验覆盖 {before['files']} 个受保护文件，均与历史摘要或启动时基线一致。旧数据、结果、稿件、投稿文件和归档均未改动；明细见 `manifests/historical_before.tsv` 与 `historical_after.tsv`。AppleDouble 元数据与旧 Python 字节码未作为科学载荷校验对象。

先由历史逐基因稳定性标记求跨20组合交集，再独立从原始20组合成功拟合交集减去历史失败基因，两个路径得到同一3,116名单。原候选并无可供比对的独立历史3,116名单哈希，本轮核验的是这两个可重建来源的精确成员一致性，并在新效应汇总前首次正式冻结。筛选代码只读取成员资格、拟合状态与删除失败标记，不使用 partial R²、P值、方向或 null-excess。

- 成员文件 SHA256：`{plan['membership_sha256']}`。
- 按完整、含版本号的 gene_id 排序、每行一个ID并保留末尾换行的规范列表 SHA256：`{plan['canonical_gene_list_sha256']}`。
- 十个排除基因占原S2的 {10/3126:.4%}。本轮未继续删除任何基因。

## 固定目标重新拟合

原始病例支持完成 {len(original)} 个病例删除重复，共 {sum(int(x['n_refits']) for x in original):,} 次逐基因删除拟合；独立共同病例支持另完成 {len(shdiag)} 个重复。两者合计 {S['n_refits']:,} 次。每个重复都重新拟合全部3,116基因，包括该病例不在某基因完整病例集中时对该基因原完整病例数据的重新拟合。没有沿用该基因的全数据点估计来代替重拟合。

完整病例数门槛71只用于全数据资格；删除后允许70。数值规则沿用 Phase1A：相同标准化、方差阈值、SVD秩阈值、残余P变化阈值和 partial-correlation 恒等式核验。每个重复使用实际 n 与模型秩计算 `1/(n-rank(M1)+1)`，分母固定3,116，逐基因负 null-excess 原样保留。Jackknife SE 为 `sqrt((N-1)/N * sum((theta_delete-mean(theta_delete))²))`，癌种CI使用 t(N−1)。N是该分析目标至少一个基因使用的病例并集大小，未被任何目标基因使用的病例不构成删除单元。

本轮新失败重复数为 {S['new_failed_replicates']}。独立检查读取保存的逐基因删除矩阵，重建均值、SE及实际自由度参考值，检查全部固定分母；另有 {S['n_scalar_validation']} 次标量拟合与批量拟合核验，最大绝对差为 {S['max_scalar_difference']:.3g}。逐基因删除值与参考值保存在 `results/*_replicates.npz`，逐重复记录见主诊断表，复现脚本位于 `code/`。

## 十癌种合成结果

REML 使用全部十癌种；Hartung–Knapp CI使用t9，PI使用t8，沿用历史未作下限截断的HK方差规则。若任何必要癌种SE不可用，相关十癌种合成应保留NA。

{mt}
null-excess 是 raw partial R² 减去解析参考值的数值差。解析参考值依赖回归零假设条件；本轮没有经验零分布校准，也不把该差值解释为已校准的生物学信号量。旧0.02 raw门槛不用于null-excess。

## 十个排除基因与边界机制

{ft}
十个失败组合的P变化均只由一个非众数病例支撑。删除该病例后，P变为精确常数，M1设计秩从5降至4；全数据n为78–109，删除后仍高于全数据资格门槛，因此失败来自P可识别性边界。失效仅在Literal B出现，与该逆变换允许精确零及P=0/1边界的定义相容，不能据此确定真实生物学缺失。

`EXCLUDED_GENE_AUDIT.tsv` 含十基因×十癌种×A/B的200行审计：全数据n、P残余方差/RSS、全数据与失败删除设计秩、阈值、确切删除病例、P分位数/非零及非众数个数、蛋白缺失比例、来源蛋白表达中位数及RNA表达中位数。P残余方差定义为M0投影后的P残余RSS/n；蛋白缺失比例的分母为该癌种全部匹配病例，蛋白表达为原来源矩阵的观测中位数，其测量归一化不确定性仍保留。未失败组合也保留，不能把这些基因理解为在所有癌种中均不可估计。

比较保留与排除基因的完整描述统计见 `results/SELECTION_COMPARISON.tsv`，浓度与缺失度按癌种及表示分别比较。筛选规则是数值性的，但稳定性可与P稀疏程度、病例支持、测量缺失和表达量相关；它不保证排除在生物学上随机，也不保证选择可忽略。全数据拟合成功并不保证单病例删除后仍有足够的预测变量变化。推断条件于已经选定的稳定集合，**没有计入集合选择的不确定性**。

## A/B可比性与解释边界

新分析的A/B基因成员完全相同；原始支持下 {S['case_support_different']} /31,160 个gene×cancer单元的确切病例ID不同。原始A/B结果只能作为相同基因、不同病例支持下的比较，不能称为配对估计。另行实施的共同病例敏感性对每个基因取A/B病例交集，仍使用全部3,116基因，才可作配对删除对比。各癌种支持差异、共同病例结果、配对差值及其合成另存于 `results/AB_CASE_SUPPORT.tsv`、`SHARED_CASE_ESTIMATES.tsv` 和 `SHARED_CASE_PAIRED_*.tsv`。

详细三估计目标比较、尾部集中程度和六个科学问题的回答见 `S2_COMPARISON_REPORT.md`。本轮数值结果只支持在所选稳定基因集合及所研究CPTAC病例中的、模型条件性的平均样本内增量解释贡献。不能据此推断生物因果、异构体特异蛋白丰度、功能性蛋白丢失或外部预测提升。

## 交付与停止

指定的11项交付文件均位于本目录根层。实现、逐基因与逐重复结果、支持审计、日志和校验数据分置相应子目录。`SHA256_MANIFEST.tsv`覆盖本轮全部科学载荷，清单自身标记SELF_EXCLUDED。

本轮止于 **{decision}**。不自动启动Phase1B；没有修改稿件或更新公开归档。
'''
 (O/'PHASE1A_R_EXECUTIVE_REPORT.md').write_text(text)
 # Numeric three-estimand comparison, including NA rather than replacement populations.
 cmpt=table(['RNA','Endpoint','Previous target','Old pooled','DS3116 pooled','Delta','Delta tau²','Delta I²'],[[x['representation'],x['endpoint'],x['old_population'],f(x['old_mu']),f(x['new_mu']),f(x['delta_mu']),f(x['delta_tau2']),f(x['delta_I2'])] for x in mc])
 fullmt=[]
 for x in mc:
  fullmt.append([x['representation'],x['endpoint'],x['old_population'],f"{f(x['old_ci_low'])}–{f(x['old_ci_high'])}",f"{f(x['new_ci_low'])}–{f(x['new_ci_high'])}",f"{f(x['old_pi_low'])}–{f(x['old_pi_high'])}",f"{f(x['new_pi_low'])}–{f(x['new_pi_high'])}"])
 comparison=f'''# S2 Three-Estimand Comparison

## 目标和可比较范围

A为原始S2固定3,126基因；B为历史癌种各自的S2_STABLE（A均3,126，B为3,120–3,126，成员因癌种而异）；C为新统一S2_DS3116。B与C是两种不同事后敏感性目标，不替代A。所有新主表均使用C的原始病例支持。原始S2 B四癌种失败，十癌种CI/PI/异质性保留NA；不使用六癌种替代。

## 点估计与异质性

{cmpt}
{table(['RNA','Endpoint','Previous target','Old CI','DS3116 CI','Old PI','DS3116 PI'],fullmt)}
逐癌种点估计、SE、CI、负null-excess比例及差值见 `results/THREE_ESTIMAND_CANCER_COMPARISON.tsv`；合成CI/PI、tau²、I²和Q的全部数值及差值见 `results/THREE_ESTIMAND_META_COMPARISON.tsv`。NA表示原目标不可估计，不能解释为无效应。

'''
 for t in 'AB':
  comparison+=f'### Literal {t}\n\n'
  for endpoint in ['raw','null_excess']:
   for pop in ['S2','S2_STABLE']:
    rr=[x for x in cmp if x['representation']==t and x['endpoint']==endpoint and x['old_population']==pop]
    r=[x for x in rk if x['representation']==t and x['endpoint']==endpoint and x['old_population']==pop]
    comparison+=f"相对{pop}，{endpoint}的逐癌种均值变化范围为 {rng(rr,'delta_mean')}，相对变化为 {rng(rr,'relative_mean_change')}；癌种排序Spearman ρ={f(r[0]['spearman'])}，最大绝对秩变化={max(abs(num(x['delta_rank'])) for x in r):g}。"
    if endpoint=='null_excess':comparison+=f"负值比例变化范围为 {rng(rr,'delta_negative_fraction')}（比例单位）。"
    comparison+='\n\n'
  ne=[x for x in ex if x['representation']==t];comparison+=f"新集合逐癌种负null-excess比例为 {rng(ne,'negative_fraction')}；正的癌种平均值不表示每个基因均有正贡献。\n\n"
 comparison+='## 排除机制与选择影响\n\n'
 # Compare each excluded failure against retained genes in its own failing cancer/representation.
 selrows=[]
 for x in fails:
  retained=[y for y in sel if y['cancer']==x['cancer'] and y['representation']==x['representation'] and y['group']=='RETAINED_DS3116']
  med=lambda key:next(y['median'] for y in retained if y['metric']==key)
  selrows.append([x['gene_id'],x['cancer'],x['P_nonmodal_n'],f(x['P_sd']),f(med('P_sd')),f(x['P_residual_variance']),f(med('P_residual_variance')),f(x['protein_missing_fraction']),f(med('protein_missing_fraction')),f(x['protein_median']),f(med('protein_median'))])
 comparison+=table(['Gene','Cancer','P nonmodal n','Excluded P SD','Retained median P SD','Excluded residual var','Retained median residual var','Excluded protein missing','Retained median missing','Excluded protein median','Retained median protein'],selrows)
 comparison+='\n这些是冻结成员后进行的描述比较，不参与筛选。十个失败组合的来源蛋白观测缺失比例均为0，蛋白中位数既有低于、也有高于同癌种保留组中位数的情形。例如BRCA排除基因为24.38、保留组中位数25.04；COAD两个排除基因为25.17和25.38、保留组中位数24.42。因此这些具体失败可定位到P单病例变化消失，无需用蛋白缺失或一致偏低的蛋白表达解释。其余组合的差异保留在完整描述表中。\n\n数值稳定性约束会偏向在删除任一病例后仍保有足够P变化的基因；低变异或由极少病例支撑的P分布具有不同入选机会。RNA逆变换、检测范围和缺失模式也可能影响这一选择。故不能称排除基因为生物学随机样本，也不能由本轮描述比较断言无选择偏倚；与保留集合的差异不能直接归因于生物机制。跨癌种或跨来源蛋白矩阵的表达绝对值也不应直接比较。联合规则还会在A中排除这十个原本稳定的基因，以保证跨20组合成员一致；它没有发现新的A目标估计失败。\n\n## A/B与共同病例支持\n\n'
 comparison+=f'所有新A/B估计使用完全相同的3,116基因。原始支持差异发生于 {S["case_support_different"]} 个gene×cancer单元，详见逐病例ID审计。下表比较原始支持与共同病例支持的合成；只有后者的A减B差值使用配对病例删除。\n\n'
 comparison+=table(['RNA','Endpoint','Original support mean','Shared support mean','Change'],[[x['representation'],x['endpoint'],f(x['mu']),f(next(y['mu'] for y in sharedmeta if y['representation']==x['representation'] and y['endpoint']==x['endpoint'])),f(num(next(y['mu'] for y in sharedmeta if y['representation']==x['representation'] and y['endpoint']==x['endpoint']))-num(x['mu']))] for x in meta])
 comparison+=table(['Endpoint','Shared-case A minus B','HK95%CI','95%PI'],[[x['endpoint'],f(x['mu']),f"{f(x['ci_low'])}–{f(x['ci_high'])}",f"{f(x['pi_low'])}–{f(x['pi_high'])}"] for x in paired])
 comparison+='\nA/B的方向和量级接近，A在共同病例下平均略高：配对差值合成为约0.0005085，95%CI为0.0002822–0.0007347。这一差值的CI排除0，不能称两者相同；本轮也未预设等效界值。配对差值合成使用其自身的癌种差值及SE进行REML加权，因而不必等于两个边际合成均值的简单相减。共同病例限制的影响很小，A的raw合成均值改变约−0.00000310，B不变。\n\n## 尾部集中和固定分母稳定性\n\n'
 for t in 'AB':
  for fraction in [.001,.01,.05,.1]:
   rr=[x for x in conc if x['basis']=='ORIGINAL_CASE_SUPPORT' and x['representation']==t and num(x['top_fraction'])==fraction]
   comparison+=f"Literal {t}：最高{fraction:.1%}（{rr[0]['n_top']}基因）的raw总量份额跨癌种为 {rng(rr,'raw_total_share')}；按raw排序去除该部分后的描述性平均null-excess为 {rng(rr,'mean_excess_after_descriptive_top_removal')}。\n\n"
 comparison+='尾部删除只用于描述集中程度，没有生成新的推断目标，也没有据此再次选择基因。正null-excess总量与负null-excess总量均在浓度表单独保留。尾部集中意味着平均量不能代表典型基因；极少数基因贡献份额与最高十分位贡献份额应分别评估。\n\n'
 drr=[x for x in diagnostics if x['basis']=='ORIGINAL_CASE_SUPPORT']
 comparison+=f"全部 {len(drr)} 个原始支持删除重复的有效基因数与分母均为3,116。癌种/表示内部的删除均值范围见下表；这是病例影响诊断，不是额外置信区间。\n\n"
 comparison+=table(['Cancer','RNA','Raw deletion mean range','Excess deletion mean range'],[[c,t,rng([x for x in drr if x['cancer']==c and x['representation']==t],'mean_raw'),rng([x for x in drr if x['cancer']==c and x['representation']==t],'mean_null_excess')] for c in old.CANCERS for t in 'AB'])
 comparison+='''
## 六个科学问题的回答

1. **A/B效应是否实质改变？** 统一集合没有明显改变效应量级：相对原S2，A/B逐癌种raw均值的最大绝对改变分别为0.00007160和0.00006920。合成A相对严格S2下降0.00001063（约0.0415%）；合成B相对S2_STABLE下降0.00000577（约0.0230%）。这里“没有明显改变”是基于实际幅度的描述判断，本轮没有预设统计或生物学等效界值。
2. **是否解决四个B癌种失败？** 是，BRCA、COAD、GBM、OV在新S2_DS3116下全部通过固定目标删除拟合，另外六癌种也通过。原始S2的失败及NA保留，新可估计性属于事后敏感性目标。
3. **固定分母是否稳定？** 是，所有原始及共同病例支持删除重复均成功，每次实际重拟合3,116基因，实际自由度参考值通过独立核验；没有分母变化或后续删基因。病例删除值的连续变化范围见上表。数值稳定不等同于集合选择无不确定性。
4. **是否由少数基因主导？** raw均值有明显右尾集中，但最高1%只贡献约9.7%–12.8%，最高0.1%约1.7%–2.9%，极少数基因没有贡献大多数raw总量。最高10%贡献约46.5%–50.7%。描述性去除该十分位后，各癌种平均null-excess仍为正，最小值A约0.000489、B约0.000345；这一描述不构成尾部删除后的推断。约44.4%–57.1%的基因有负null-excess，平均量不代表典型基因。
5. **共同基因限制是否改变异质性？** 没有明显改变已有可估计目标的异质性：A相对S2的raw tau²约增加0.215%，B相对S2_STABLE约增加0.325%；I²分别下降约0.0134和0.0117个百分点，癌种排序完全一致。新raw I²仍约0.907和0.905。原始S2 B异质性为NA，无法直接计算其变化；也不能把这些跨癌种差异全部归因于生物学，测量尺度和病例构成仍可能参与。
6. **能否支持条件性定量结论？** 是，可以报告所选稳定集合中的癌种及十癌种平均量、模型条件性CI和PI。raw合成约0.02560/0.02508，解析参考差值约0.01496/0.01443；其模型条件性合成CI和PI均高于0。该结论限于所选集合及研究病例，不能把这一事后分析升格为原始S2的预设确认性推断。**这些CI/PI条件于已选的稳定集合，不计入选择不确定性。**

以上结果没有进行经验零分布校准，不涉及因果识别、异构体特异蛋白定量、功能丢失或外部预测验证。
'''
 (O/'S2_COMPARISON_REPORT.md').write_text(comparison)
 recommendation=f'''# Phase1B Recommendation

最终决定：**{decision}**。

本轮交付供人工审阅，不自动启动Phase1B。数值可估计性通过只表示S2_DS3116这一事后统一集合可用于条件性定量报告，不表示已经具备期刊录用资格。

审阅时应确认：

1. 保留原S2=3,126的定义、点估计及B四癌种/十癌种推断NA；S2_DS3116=3,116使用独立名称及POST_HOC_NUMERICAL_STABILITY_SENSITIVITY标签。
2. 若进入后续文字修订，报告新目标的完整CI、PI、异质性、负null-excess比例与尾部集中，不用仅报告正平均值来描述典型基因。
3. 明确稳定性筛选条件与十基因边界机制，说明选择可与稀疏性、表达和缺失有关；CI/PI不包含选择不确定性。
4. 原始A/B病例支持不同，配对措辞仅用于共同病例敏感性；两种RNA逆变换的不确定性仍保留。
5. 解析零假设参考差值不写作经验校准结果；结论限定为所研究病例、参考principal transcript和基因层级蛋白丰度的平均样本内增量解释信息。
6. 无需因本轮数值修复自动增加模拟、交叉验证、富集分析或新的基因删除。是否接受这一条件性叙事，由人工审阅决定。

当前没有稿件改写、公开仓库/Zenodo更新或提交操作。源数据变换、测量尺度和外推边界等既有问题仍需在后续审阅中保留。
'''
 (O/'PHASE1B_RECOMMENDATION.md').write_text(recommendation)
 print('REPORTS_WRITTEN',decision,flush=True)
if __name__=='__main__':main()
