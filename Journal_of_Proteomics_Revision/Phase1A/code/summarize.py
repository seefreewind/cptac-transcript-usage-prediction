import os,sys
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
sys.dont_write_bytecode=True
from pathlib import Path
import csv,gzip,json,hashlib,math
O=Path(__file__).resolve().parents[1];R=O.parents[1];sys.path.insert(0,str(R/'phase1a/code'))
import numpy as np,models
from scipy import stats
os.environ['MPLCONFIGDIR']=str(O/'config/matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
C=['BRCA','CCRCC','COAD','GBM','HNSCC','LSCC','LUAD','OV','PDAC','UCEC']
def read(p):
 with (gzip.open(p,'rt') if str(p).endswith('.gz') else p.open()) as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows):
 if not rows:rows=[{'status':'NO_RECORDS'}]
 with (gzip.open(p,'wt',newline='') if str(p).endswith('.gz') else p.open('w',newline='')) as f:
  w=csv.DictWriter(f,list(dict.fromkeys(k for x in rows for k in x)),delimiter='\t');w.writeheader();w.writerows(rows)
def num(x):
 try:return float(x)
 except (ValueError,TypeError):return np.nan
def report(name,text): (O/'reports'/name).write_text('# '+name.replace('_',' ').replace('.md','')+'\n\n'+text+'\n')
def main():
 assert all((O/'results'/f'{c}_checkpoint.json').exists() for c in C)
 allrows={}
 for name in ['estimates','replicates','failures','validation','matched','genes','selection','contrasts','methods']:
  rows=[]
  for c in C:
   p=O/'results'/f'{c}_{name}.tsv.gz'
   if p.exists():rows.extend(read(p))
  allrows[name]=rows
 e=allrows['estimates']; reps=allrows['replicates']; failures=allrows['failures'];sel=allrows['selection'];methods=allrows['methods'];v=allrows['validation']
 write(O/'results/COMMON_GENE_CANCER_ESTIMATES.tsv',[x for x in e if x['endpoint']=='raw'])
 write(O/'results/NULL_EXCESS_CANCER_ESTIMATES.tsv',[x for x in e if x['endpoint']=='null_excess'])
 write(O/'results/COMMON_GENE_JACKKNIFE_REPLICATES.tsv.gz',[x for x in reps if x['endpoint']=='raw'])
 write(O/'results/NULL_EXCESS_JACKKNIFE_REPLICATES.tsv.gz',[x for x in reps if x['endpoint']=='null_excess'])
 for name,key in [('NULL_EXCESS_GENE_LEVEL.tsv.gz','genes'),('MATCHED_AB_CASE_SUPPORT.tsv','matched'),('PAIRED_GENE_SET_CONTRASTS.tsv','contrasts'),('JACKKNIFE_FAILURE_RECORDS.tsv.gz','failures'),('JACKKNIFE_METHOD_COMPARISON.tsv','methods')]:write(O/'results'/name,allrows[key])
 write(O/'qc/REAL_DATA_NUMERICAL_VALIDATION.tsv',v)
 assert all(x['status']=='PASS' and num(x['abs_difference'])<1e-8 and (not x['legacy_abs_difference'] or num(x['legacy_abs_difference'])<1e-8) for x in v)
 synth=read(O/'qc/JACKKNIFE_NUMERICAL_VALIDATION.tsv');write(O/'qc/JACKKNIFE_NUMERICAL_VALIDATION.tsv',synth+v)
 write(O/'results/SELECTION_DIAGNOSTICS.tsv',sel)
 # Verify historical-compatible S0 intervals against independently archived SEs.
 hist=list(csv.DictReader((R/'phase1a/results/cancer_level_summary.csv').open()));checks=[]
 for x in methods:
  if x['population']=='S0' and x['method']=='historical_dynamic':
   hh=next(h for h in hist if h['cancer']==x['cancer'] and h['transformation']==x['representation'])
   # Historical table field names inspected rather than inferred.
   key='jackknife_se' if 'jackknife_se' in hh else 'se';diff=abs(num(x['se'])-num(hh[key]));checks.append(dict(cancer=x['cancer'],representation=x['representation'],old_SE=hh[key],batch_SE=x['se'],abs_difference=diff,status='PASS' if diff<=1e-10+1e-8*abs(num(hh[key])) else 'FAIL'))
 write(O/'qc/HISTORICAL_COMPATIBILITY.tsv',checks);assert all(x['status']=='PASS' for x in checks)
 meta=[];loco=[]
 for endpoint in ['raw','null_excess']:
  for pop in sorted({x['population'] for x in e}):
   for t in 'AB':
    rr=[x for x in e if x['population']==pop and x['endpoint']==endpoint and x['representation']==t];assert len(rr)==10
    for omitted in [None]+C:
     rs=[x for x in rr if x['cancer']!=omitted];good=all(np.isfinite(num(x['se'])) and num(x['se'])>0 for x in rs)
     row=dict(population=pop,representation=t,endpoint=endpoint,omitted_cancer=omitted or 'NONE',k_required=len(rs),k_valid=int(sum(np.isfinite(num(x['se'])) and num(x['se'])>0 for x in rs)),status='ESTIMATED_MODEL_CONDITIONAL' if good else 'BLOCKED_FIXED_TARGET_CI',mu=None,se_hk=None,ci_low=None,ci_high=None,tau2=None,I2=None,Q=None,Q_p=None,pi_low=None,pi_high=None,modified_HK_ci_low=None,modified_HK_ci_high=None)
     if good:
      mm=models.reml_meta(np.array([num(x['mean']) for x in rs]),np.array([num(x['se']) for x in rs]));mm.pop('k');row.update(mm)
      sw=sum(1/(num(x['se'])**2+mm['tau2']) for x in rs);se_mod=max(mm['se_hk'],1/np.sqrt(sw));q=stats.t.ppf(.975,len(rs)-1);row['modified_HK_ci_low']=mm['mu']-q*se_mod;row['modified_HK_ci_high']=mm['mu']+q*se_mod
     (meta if omitted is None else loco).append(row)
 write(O/'results/COMMON_GENE_META_ANALYSIS.tsv',[x for x in meta if x['endpoint']=='raw'])
 write(O/'results/NULL_EXCESS_META_ANALYSIS.tsv',[x for x in meta if x['endpoint']=='null_excess'])
 write(O/'results/COMMON_GENE_LOCO.tsv',[x for x in loco if x['endpoint']=='raw']);write(O/'results/NULL_EXCESS_LOCO.tsv',[x for x in loco if x['endpoint']=='null_excess'])
 # Heterogeneity: original archived inference remains explicitly separate from unified fixed-target inference.
 heter=[]
 oldmeta=list(csv.DictReader((R/'phase1a/results/random_effects_summary.csv').open()))
 for x in meta:
  rr=[z for z in e if all(z[k]==x[k] for k in ['population','representation','endpoint'])];means=[num(z['mean']) for z in rr]
  heter.append({**x,'max_minus_min_cancer_mean':max(means)-min(means),'cancer_mean_ranking':';'.join(z['cancer'] for z in sorted(rr,key=lambda z:num(z['mean']))),'comparison_basis':'unified_fixed_target'})
 for t in 'AB':
  h=next(x for x in oldmeta if x['analysis']=='all_ten' and x['transformation']==t);heter.append(dict(population='S0_ARCHIVED',representation=t,endpoint='raw',status='HISTORICAL_DYNAMIC',**{k:h[k] for k in ['mu','tau2','I2','Q','pi_low','pi_high','ci_low','ci_high']},comparison_basis='archived_dynamic_not_new_fixed'))
 write(O/'results/HETEROGENEITY_COMPARISON.tsv',heter)
 ranks=[]
 for t in 'AB':
  for endpoint in ['raw','null_excess']:
   a={x['cancer']:num(x['mean']) for x in e if x['representation']==t and x['endpoint']==endpoint and x['population']=='S0'}
   for pop in ['S1','S2','S3','S2_STABLE']:
    b={x['cancer']:num(x['mean']) for x in e if x['representation']==t and x['endpoint']==endpoint and x['population']==pop};ar={c:stats.rankdata([a[k] for k in C])[j] for j,c in enumerate(C)};br={c:stats.rankdata([b[k] for k in C])[j] for j,c in enumerate(C)};rho=stats.spearmanr([a[k] for k in C],[b[k] for k in C]).statistic
    for c in C:ranks.append(dict(representation=t,endpoint=endpoint,population=pop,cancer=c,S0_rank=ar[c],target_rank=br[c],spearman_vs_S0=rho))
 write(O/'results/CANCER_RANK_STABILITY.tsv',ranks)
 # Direct numerical heterogeneity changes, with NA where strict inference is unavailable.
 differences=[]
 for t in 'AB':
  original=next(x for x in oldmeta if x['analysis']=='all_ten' and x['transformation']==t)
  target=next(x for x in meta if x['population']=='S2' and x['endpoint']=='raw' and x['representation']==t)
  original_means=[num(x['mean']) for x in e if x['population']=='S0' and x['endpoint']=='raw' and x['representation']==t]
  common_means=[num(x['mean']) for x in e if x['population']=='S2' and x['endpoint']=='raw' and x['representation']==t]
  differences.append(dict(representation=t,archived_S0_mu=num(original['mu']),S2_mu=target['mu'],tau2_change=target['tau2']-num(original['tau2']) if target['tau2'] is not None else None,I2_change=target['I2']-num(original['I2']) if target['I2'] is not None else None,S0_cancer_range=max(original_means)-min(original_means),S2_cancer_range=max(common_means)-min(common_means),range_change=(max(common_means)-min(common_means))-(max(original_means)-min(original_means)),basis='archived dynamic vs new strict; not isolated biological attribution'))
 write(O/'results/HETEROGENEITY_CHANGES.tsv',differences)

 # Figures are internal, vector SVG plus PNG, never replace manuscript figures.
 plt.rcParams.update({'font.size':9,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
 def save(fig,n):
  fig.tight_layout();fig.savefig(O/'figures'/f'{n}.png',dpi=200);fig.savefig(O/'figures'/f'{n}.svg');plt.close(fig)
 def panel():return plt.subplots(1,2,figsize=(11,4.6))
 def rows(pop,t,endpoint):return [next(x for x in e if x['population']==pop and x['representation']==t and x['endpoint']==endpoint and x['cancer']==c) for c in C]
 fig,axes=panel()
 for ax,t in zip(axes,'AB'):
  for j,c in enumerate(C):ax.plot([0,1],[num(x['mean']) for x in [rows('S0',t,'raw')[j],rows('S2',t,'raw')[j]]],marker='o',label=c)
  ax.set(xticks=[0,1],xticklabels=['S0 original','S2 strict3126'],ylabel='Mean raw partial R²',title=f'Literal {t}')
 axes[-1].legend(fontsize=7,ncol=2);save(fig,'Figure_A')
 fig,axes=panel()
 for ax,t in zip(axes,'AB'):
  rr=[x for x in meta if x['representation']==t and x['endpoint']=='raw'];
  for j,x in enumerate(rr):
   if x['mu'] is None:ax.text(.02,j,'CI/PI unavailable',fontsize=6,transform=ax.get_yaxis_transform())
   else:ax.plot([x['pi_low'],x['pi_high']],[j,j],color='.65',lw=3);ax.plot([x['ci_low'],x['ci_high']],[j,j],color='black',lw=1.5);ax.plot(x['mu'],j,'o',color='black')
  ax.set(yticks=range(len(rr)),yticklabels=[x['population'] for x in rr],xlabel='Pooled raw partial R² (thin CI; thick grey PI)',title=f'Literal {t}')
 save(fig,'Figure_B')
 fig,axes=panel()
 for ax,t in zip(axes,'AB'):
  for endpoint,label,marker in [('raw','Raw','o'),('null_excess','Analytical null-excess','s')]:ax.plot(range(10),[num(x['mean']) for x in rows('S2',t,endpoint)],marker=marker,label=label)
  ax.plot(range(10),[num(x['mean_null_reference']) for x in rows('S2',t,'raw')],marker='^',label='Analytical reference (not simulation)');ax.axhline(0,color='.6',lw=.7);ax.set(xticks=range(10),xticklabels=C,title=f'Literal {t}; S2',ylabel='Partial R² / reference / excess');ax.tick_params(axis='x',rotation=60)
 axes[-1].legend(fontsize=7);save(fig,'Figure_C')
 fig,axes=panel()
 for ax,t in zip(axes,'AB'):
  for pop,offset,col in [('S0',-.14,'#4477aa'),('S2',.14,'#cc6677')]:
   for j,x in enumerate(rows(pop,t,'null_excess')):
    y=j+offset;ax.plot(num(x['mean']),y,'o',color=col,ms=4)
    if np.isfinite(num(x['se'])):ax.plot([num(x['ci_low']),num(x['ci_high'])],[y,y],color=col)
    else:ax.text(num(x['mean']),y,'  CI unavailable',fontsize=5)
  ax.axvline(0,color='.6',lw=.7);ax.set(yticks=range(10),yticklabels=C,title=f'Literal {t}: S0 blue, S2 red',xlabel='Analytical null-excess (case-jackknife CI)')
 save(fig,'Figure_D')
 fig,axes=panel()
 for ax,t in zip(axes,'AB'):
  for pop in ['S0','S2']:
   rr=[x for x in sel if x['population']==pop and x['representation']==t];ax.scatter([num(x['median_RSEM']) for x in rr],[1-num(x['mean_protein_missing']) for x in rr],label=pop)
  ax.set(xlabel='Median gene median published RSEM (log scale)',ylabel='Mean protein observed fraction',title=f'Literal {t}');ax.legend()
 save(fig,'Figure_E')
 fig,axes=plt.subplots(2,2,figsize=(11,8))
 for col,t in enumerate('AB'):
  for label in ['historical_dynamic','unified_dynamic','unified_fixed']:
   rr=[next(x for x in methods if x['population']=='S2' and x['representation']==t and x['method']==label and x['cancer']==c) for c in C]
   axes[0,col].plot(range(10),[num(x['se']) for x in rr],marker='o',label=label)
   axes[1,col].plot(range(10),[num(x['ci_high'])-num(x['ci_low']) for x in rr],marker='o',label=label)
  for row in range(2):
   axes[row,col].set(xticks=range(10),xticklabels=C,title=f'Literal {t}; S2',ylabel='Jackknife SE' if row==0 else '95% CI width');axes[row,col].tick_params(axis='x',rotation=60)
 axes[0,1].legend(fontsize=7);save(fig,'Figure_F')
 # Tables in reports retain explicit NA, never fabricate unavailable inferential estimates.
 def cancer_table():
  out='|Cancer|RNA|S0 raw|S2 raw|S0 excess|S2 excess|S2 raw CI status|\n|---|---|---|---|---|---|---|\n'
  for c in C:
   for t in 'AB':
    values=[next(x for x in e if x['cancer']==c and x['representation']==t and x['population']==pop and x['endpoint']==ep) for pop,ep in [('S0','raw'),('S2','raw'),('S0','null_excess'),('S2','null_excess')]]
    out+='|'+'|'.join([c,t]+[f"{num(x['mean']):.7f}" for x in values]+[values[1]['status']])+'|\n'
  return out

 def metatable(endpoint):
  s='|Population|RNA|Mean|95% CI|95% PI|tau²|I²|Status|\n|---|---|---|---|---|---|---|---|\n'
  fmt=lambda z:'NA' if z is None else f'{z:.7g}'
  for x in meta:
   if x['endpoint']==endpoint:s+='|'+'|'.join([x['population'],x['representation'],fmt(x['mu']),f"{fmt(x['ci_low'])}, {fmt(x['ci_high'])}",f"{fmt(x['pi_low'])}, {fmt(x['pi_high'])}",fmt(x['tau2']),fmt(x['I2']),x['status']])+'|\n'
  return s
 block2=[x for x in e if x['population']=='S2' and x['endpoint']=='raw' and not x['se']];block0=[x for x in e if x['population']=='S0' and x['endpoint']=='null_excess' and not x['se']]
 decision='LIMITED_REDESIGN' if block2 or block0 else 'READY_FOR_PHASE1B_REVIEW'
 selectiontext='共同集为检测性条件选择后的总体。比较的是同一队列不同基因组成；原始RNA转换、蛋白归一化、病例组织块一致性仍未解决。RSEM为发布表达代理，不冒充重构G。\n\n'+json.dumps(sel[:8],ensure_ascii=False,indent=2)
 report('COMMON_SUPPORT_SELECTION_REPORT.md','S1-A=3200，S1-B=3126，S2-A/B=3126。成员关系逐ID核对，不按数量推定；S3实际逐癌种数量见MATCHED_AB_CASE_SUPPORT.tsv和checkpoint。\n\n'+selectiontext+'\n\n完整选择表见results/SELECTION_DIAGNOSTICS.tsv；S0/S1/S2/S3及稳定子集均提供MANE/APPRIS、转录本数、RSEM、蛋白缺失和P变异。')
 report('COMMON_GENE_ANALYSIS_REPORT.md','S2原始全数据成功数量每癌种每表示3126；所有完整拟合资格和病例数复核通过。S1和S3已执行。固定目标中任何删除失败均使该癌种CI不可估计，要求10癌种的汇总不能删除该癌种继续。稳定集只是敏感性。\n\n'+metatable('raw'))
 report('FINITE_SAMPLE_BIAS_RESULTS.md','df=n−5已逐成功基因核验；expected null=1/(df+1)。删除后用实际n和rank更新；未受影响的基因保留原参考。负值保留，0.02不用于excess。原始目标不变。下列区间仅是解析模型条件推断，不是经验零效应或覆盖率认证。\n\n'+metatable('null_excess'))
 report('JACKKNIFE_QUALIFICATION_REPORT.md',f'统一完整数值检查，包含residual-P及相关平方交叉检查。批量SVD与标量完整/历史快速比较通过；高条件数>1e8退回原标量路径。真实数据独立抽查{len(v)}个删除拟合；历史兼容20组合SE比较通过。失败记录{len(failures)}项（可含S3另列），全部登记。\n\nS2存在不可估计CI的癌种表示：'+str([(x['cancer'],x['representation']) for x in block2])+'.\n\n动态分母只作诊断；固定预测器可估计集由协变量删除有效性定义，不按效应选择。如其仍有结局相关失败则仍不给CI。数值资格通过不意味着覆盖率通过。')
 report('HETEROGENEITY_INTERPRETATION.md','见HETEROGENEITY_COMPARISON及PAIRED_GENE_SET_CONTRASTS。S2−S0按共享病例删除序列估计差值；任一目标失败则配对CI同样不可估计，不能按独立SE相加。基因组成引起的点估计变化可描述，不能量化为已解释生物机制百分比。S0_ARCHIVED的变分母推断与统一严格推断分别标记，不混为同一估计程序。\n\n比较τ²、I²、PI、癌种极差及排序；缺失的汇总量保持NA。没有meta回归。固定基因仅解决组成，病例支持、有限样本参考及测量差异仍在；剩余异质性不能归为癌种机制。')
 report('PHASE1A_SCIENTIFIC_INTERPRETATION.md','本轮增加的是共同支持及有限样本参考的可检验边界，尚无产品特异蛋白或功能损失证据。A/B必须同时解释；一致不消除原转换歧义。解析excess高于零仅代表高于指定解析参考，不能称真实生物效应或经验校准通过。\n\n'+metatable('null_excess')+'\n存在目标CI资格阻断时，不能用稳定集的显著结果替代主目标宣告成功。进一步投入应先裁决固定目标的局部可估计性，不直接增加大规模模拟、CV或功能筛选。')
 report('PHASE1B_MINIMAL_ANALYSIS_PROPOSAL.md','待人工审核，不构成授权。若主要固定目标CI受少量删除数值失败阻断，先审阅失败基因与设计稳定集的差异，决定是否接受新版本敏感性目标；原目标保持NA。仅当统计目标资格通过后，再考虑小规模共享病例wild校准与数值计时；完整经验模拟和CV须另行明确授权。不按P值决定继续与否。')
 gates=[('G1','PASS','pre-run integrity and historical-compatible numeric verification; post integrity required'),('G2','PASS','strict3126 and paired S3 case-specific membership verified'),('G3','PARTIAL' if block2 else 'PASS',f'S2 CI blocked combinations={len(block2)}; no silent omissions'),('G4','PARTIAL' if block2 or block0 else 'PASS','paired delete-one-case differences; unavailable intervals retained'),('G5','PARTIAL' if block2 or block0 else 'PASS','analytic reference updated per deletion; no empirical qualification'),('G6','PARTIAL' if block2 or block0 else 'PASS','implementation validated; estimability failures reported'),('G7','PARTIAL','dual representations retained; measurement uncertainty persists'),('G8','PARTIAL','conditional quantitative contribution; no functional or predictive validation')]
 write(O/'reports/PHASE1A_GATE_DECISIONS.tsv',[dict(gate=g,status=s,evidence=z) for g,s,z in gates])
 status=f'''PROJECT = CPTAC-Transcript-Usage-Protein-Abundance
TARGET_JOURNAL = Journal of Proteomics
PHASE1A_STATUS = COMPUTATION_COMPLETE_WITH_QUALIFICATION_LIMITS
PHASE1A_DECISION = {decision}
HISTORICAL_INTEGRITY = PENDING_POST_RUN_CHECK
STRICT_COMMON_GENE_COUNT_A = 3126
STRICT_COMMON_GENE_COUNT_B = 3126
COMMON_GENE_INFERENCE_STATUS = {'PARTIAL_FIXED_TARGET_FAILURES' if block2 else 'PASS_MODEL_CONDITIONAL'}
COMMON_GENE_HETEROGENEITY_STATUS = CONDITIONAL_SEE_TABLES
ANALYTICAL_NULL_EXCESS_STATUS = {'PARTIAL_FIXED_TARGET_FAILURES' if block2 or block0 else 'PASS_MODEL_CONDITIONAL'}
JACKKNIFE_NUMERICAL_QUALIFICATION = IMPLEMENTATION_PASS_ESTIMABILITY_REPORTED
EMPIRICAL_NULL_CALIBRATION_STATUS = NOT_EXECUTED
CROSS_VALIDATION_STATUS = NOT_EXECUTED
NOVELTY_STATUS = CONDITIONAL_QUANTITATIVE_BOUNDARY
PUBLICATION_POTENTIAL = REQUIRES_SCIENTIFIC_REVIEW
PHASE1B_AUTHORIZATION = FALSE
PHASE2_AUTHORIZATION = FALSE
FULL_SCALE_SIMULATION_AUTHORIZATION = FALSE
MANUSCRIPT_REWRITING_AUTHORIZATION = FALSE
PUBLIC_ARCHIVE_UPDATE_AUTHORIZATION = FALSE
'''
 report('PHASE1A_EXECUTIVE_REPORT.md',f'裁决：{decision}。S2每癌种A/B均3126个全数据成功拟合基因，S1-A3200/B3126；S3真实病例交集已逐基因重验并完成敏感性。严格区间阻断不是统计阴性，而是预定义估计量不可估计。\n\nRaw结果：\n\n'+metatable('raw')+'\n解析null-excess：\n\n'+metatable('null_excess')+'\n癌种点估计：\n\n'+cancer_table()+'\n全部癌种均值、中位数、分位数、负值比例、完整病例分布、配对差及排序在results；不将NA替换为稳定集结论。新增结果超越未经校准的普通关联描述，但不证明功能机制或预测增量。先审阅资格问题再决定有限补救；不自动投入经验模拟或CV。\n\n```text\n'+status+'```')
 (O/'results/summary.json').write_text(json.dumps(dict(decision=decision,S2_blocked=[(x['cancer'],x['representation']) for x in block2],S0_null_blocked=[(x['cancer'],x['representation']) for x in block0],meta=meta),indent=2,allow_nan=False))
 print('SUMMARIZATION COMPLETE',decision,flush=True)
if __name__=='__main__':main()
