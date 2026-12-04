from core import *
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
METRICS=['delta_r2','r2_M0','r2_M1','delta_mse','delta_rmse','delta_mae','relative_error_reduction','standardized_loss_increment']
def save(name,df):df.to_csv(O/name,sep='\t',index=False,na_rep='NA',compression={'method':'gzip','compresslevel':1} if name.endswith('.gz') else None)
def mergegz(kind,dest):
 with gzip.open(O/dest,'wt',compresslevel=1) as out:
  first=True
  for c in C:
   for rep in range(10):
    with gzip.open(O/'results'/f'{c}_R{rep:02d}_{kind}.tsv.gz','rt') as f:
     head=next(f)
     if first:out.write(head);first=False
     for line in f:out.write(line)
def main():
 assert (O/'qc/FULL_RUN_COMPLETE.json').exists()
 reps=[];means=[];prediction_index=[];failure_counts=[]
 for c in C:
  sums=None;counts=None;template=None
  for rep in range(10):
   stem=f'{c}_R{rep:02d}';rec=json.loads((O/'results'/f'{stem}.json').read_text());assert rec['fingerprint']==fingerprint()
   for p,h in rec['outputs'].items():assert sha(Path(p))==h
   df=pd.read_csv(O/'results'/f'{stem}_genes.tsv.gz',sep='\t');df=df.sort_values(['support','representation','gene_id']).reset_index(drop=True);v=df[METRICS].to_numpy();
   if sums is None:sums=np.zeros_like(v);counts=np.zeros_like(v);template=df[['cancer','support','representation','gene_id','historical_S']].copy()
   sums+=np.nan_to_num(v,nan=0);counts+=np.isfinite(v)
   for (su,t),a in df.groupby(['support','representation']):
    for branch,b in [('P',a),('S_fixed3116',a[a.historical_S==1]),('S_available_descriptive',a[a.historical_S==1])]:
     valid=b.delta_r2.notna();nv=int(valid.sum());fixed=branch=='S_fixed3116';qualified=not fixed or nv==3116;r=dict(cancer=c,support=su,representation=t,repeat=rep,branch=branch,branch_label='TRAINING_ONLY_ELIGIBILITY' if branch=='P' else 'POST_HOC_HISTORICAL_SET_PREDICTIVE_SENSITIVITY',n_candidate_genes=len(b),n_primary_genes=nv,n_missing_primary=len(b)-nv,n_paired_tests=int(b.n_test.sum()),n_available_tests=int(b.n_available.sum()),n_framework_tests=int(b.n_framework.sum()),status='OK' if qualified else 'FIXED_TARGET_UNAVAILABLE',positive_fraction=float((b.loc[valid,'delta_r2']>0).mean()),negative_fraction=float((b.loc[valid,'delta_r2']<0).mean()),mean_gene_test_coverage=float((b.n_test/b.n_framework).mean()),mean_observed_test_coverage=float((b.n_test/b.n_available.replace(0,np.nan)).mean()),all_five_folds_fraction=float((b.eligible_folds==5).mean()))
     for m in METRICS:r[m]=float(b[m].mean()) if qualified else np.nan
     for m in ['sse0','sse1','baseline_sse','standardized_loss_sum']:r['sum_'+m]=float(b[m].sum())
     for q in [.01,.05,.25,.5,.75,.95,.99]:r[f'delta_r2_q{int(q*100):02}']=float(b.delta_r2.quantile(q)) if qualified else np.nan
     # Separately labelled case-weighted metric; never substitutes for equal-gene primary.
     r['case_weighted_delta_mse']=(b.sse0.sum()-b.sse1.sum())/b.n_test.sum() if b.n_test.sum()>0 else np.nan
     r['case_weighted_standardized_loss_increment']=b.standardized_loss_sum.sum()/b.n_test.sum() if b.n_test.sum()>0 else np.nan
     r['loss_ratio_delta_r2']=(b.sse0.sum()-b.sse1.sum())/b.baseline_sse.sum() if b.baseline_sse.sum()>0 else np.nan
     reps.append(r)
   prediction_index.append(dict(cancer=c,repeat=rep,prediction_shard=str(O/'predictions'/f'{stem}.npz'),sha256=sha(O/'predictions'/f'{stem}.npz'),input_matrix=str(O/'matrices'/f'{c}.npz'),input_matrix_sha256=sha(O/'matrices'/f'{c}.npz'),schema='PREDICTION_STORAGE_SCHEMA.md',n_genes=10795,n_cases=common.EXPECTED[c]))
   ff=pd.read_csv(O/'results'/f'{stem}_failures.tsv.gz',sep='\t')
   if 'reason' in ff:
    for key,n in ff.groupby(['support','representation','reason']).size().items():failure_counts.append(dict(cancer=c,repeat=rep,support=key[0],representation=key[1],reason=key[2],n_gene_folds=int(n)))
  for j,m in enumerate(METRICS):template[m]=np.divide(sums[:,j],counts[:,j],out=np.full(len(sums),np.nan),where=counts[:,j]>0)
  template['n_repeats_primary']=counts[:,0].astype(int);means.append(template)
  print('SUMMARIZED',c,flush=True)
 rr=pd.DataFrame(reps);save('CV_REPEAT_STABILITY.tsv',rr)
 numeric=[k for k in rr.select_dtypes('number').columns if k!='repeat'];cr=[]
 for key,a in rr.groupby(['cancer','support','representation','branch','branch_label']):
  r=dict(zip(['cancer','support','representation','branch','branch_label'],key));r['n_repeats']=len(a);r['n_defined_primary_repeats']=int(a.delta_r2.notna().sum());r['delta_r2_split_min']=a.delta_r2.min();r['delta_r2_split_max']=a.delta_r2.max();r['positive_repeats']=int((a.delta_r2>0).sum());r['negative_repeats']=int((a.delta_r2<0).sum())
  for col in numeric:r[col]=a[col].mean() if a[col].notna().all() else np.nan
  cr.append(r)
 cancer=pd.DataFrame(cr);save('CV_CANCER_LEVEL_RESULTS.tsv',cancer);save('HISTORICAL_SET_SENSITIVITY.tsv',cancer[cancer.branch!='P'])
 pooled=[]
 for key,a in cancer.groupby(['support','representation','branch','branch_label']):
  r=dict(zip(['support','representation','branch','branch_label'],key));r['n_cancers']=len(a);r['n_defined_cancers']=int(a.delta_r2.notna().sum());r['aggregation']='EQUAL_CANCER_THEN_EQUAL_REPEAT_THEN_EQUAL_GENE'
  for m in METRICS+['positive_fraction','negative_fraction','mean_gene_test_coverage']:r[m]=a[m].mean() if len(a)==10 and a[m].notna().all() else np.nan
  total_tests=a.n_paired_tests.sum();r['case_weighted_delta_mse']=(a.sum_sse0.sum()-a.sum_sse1.sum())/total_tests if total_tests>0 else np.nan;r['case_weighted_standardized_loss_increment']=a.sum_standardized_loss_sum.sum()/total_tests if total_tests>0 else np.nan;r['loss_ratio_delta_r2']=(a.sum_sse0.sum()-a.sum_sse1.sum())/a.sum_baseline_sse.sum() if a.sum_baseline_sse.sum()>0 else np.nan;r['case_weighted_scope']='ALL_AVAILABLE_PAIRED_CASE_GENE_REPEAT_PREDICTIONS'
  # Repeat-stability of pooled ten-cancer means, not sampling confidence bounds.
  z=rr[(rr.support==key[0])&(rr.representation==key[1])&(rr.branch==key[2])].groupby('repeat').delta_r2.agg(lambda x:x.mean() if len(x)==10 and x.notna().all() else np.nan);r['pooled_split_min']=z.min();r['pooled_split_max']=z.max();r['positive_pooled_repeats']=int((z>0).sum());pooled.append(r)
 save('CV_POOLED_DESCRIPTIVE_RESULTS.tsv',pd.DataFrame(pooled));save('CV_PAIRED_PREDICTIONS.tsv.gz',pd.DataFrame(prediction_index));save('qc/FAILURE_REASON_COUNTS.tsv',pd.DataFrame(failure_counts))
 gm=pd.concat(means,ignore_index=True);save('results/GENE_MEAN_ACROSS_REPEATS.tsv.gz',gm)
 ab=cancer[cancer.branch=='P'].pivot(index=['cancer','support'],columns='representation',values=['delta_r2','n_primary_genes','n_paired_tests','mean_gene_test_coverage']);ab.columns=['_'.join(v) for v in ab.columns];ab=ab.reset_index();ab['delta_r2_A_minus_B']=ab.delta_r2_A-ab.delta_r2_B;ab['support_pairing']=np.where(ab.support=='common','JOINTLY_ELIGIBLE_RETRAINED_SHARED_CASE_SUPPORT','UNPAIRED_NATIVE_SUPPORT');save('CV_AB_COMMON_SUPPORT.tsv',ab)
 joined=[]
 for t in 'AB':
  h=pd.read_csv(R/'phase1a/results'/f'primary_literal_{t}_gene_fits.tsv.gz',sep='\t');h=h[h.fit_status=='OK'];g=gm[(gm.support=='native')&(gm.representation==t)];m=g.merge(h[['cancer','gene_id','partial_r2','expected_null_partial_r2','null_excess_partial_r2']],on=['cancer','gene_id'],how='left');m['comparison_label']='HISTORICAL_FULL_DATA_SUCCESS_CONDITIONAL_DESCRIPTIVE';joined.append(m)
 comp=pd.concat(joined,ignore_index=True);save('IN_SAMPLE_OUT_OF_SAMPLE_COMPARISON.tsv',comp)
 rel=[]
 for key,a in comp.groupby(['cancer','representation']):
  for branch,b in [('P_historical_overlap',a),('S_historical3116',a[a.historical_S==1])]:
   b=b.dropna(subset=['delta_r2','partial_r2']);pos=np.sort(b.loc[b.delta_r2>0,'delta_r2'].to_numpy())[::-1];k=max(1,int(np.ceil(len(b)*.01)));rel.append(dict(cancer=key[0],representation=key[1],branch=branch,n_genes=len(b),spearman_partial_vs_predictive=stats.spearmanr(b.partial_r2,b.delta_r2).statistic,spearman_analytic_null_excess_vs_predictive=stats.spearmanr(b.null_excess_partial_r2,b.delta_r2).statistic,top1pct_genes_share_of_positive_gain=pos[:k].sum()/pos.sum() if pos.sum()>0 else np.nan,in_sample_partial_mean=b.partial_r2.mean(),analytic_null_mean=b.expected_null_partial_r2.mean(),analytic_excess_mean=b.null_excess_partial_r2.mean(),predictive_delta_r2_mean=b.delta_r2.mean(),high_in_sample_top_decile_predictive_negative_fraction=(b.loc[b.partial_r2>=b.partial_r2.quantile(.9),'delta_r2']<0).mean()))
 save('qc/IN_OUT_RELATIONSHIP_SUMMARY.tsv',pd.DataFrame(rel))
 mergegz('genes','CV_GENE_LEVEL_RESULTS.tsv.gz');mergegz('eligibility','TRAINING_ELIGIBILITY.tsv.gz');mergegz('failures','CV_FAILURE_RECORDS.tsv.gz')
 figures(cancer,rr,comp,gm)
 atomic(O/'qc/SUMMARIZATION_COMPLETE.json',dict(gene_repeat_rows=100*10795*4,cancer_rows=len(cancer),repeat_rows=len(rr)))
def figures(cancer,rr,comp,gm):
 def figsave(fig,name):
  fig.tight_layout();fig.savefig(O/'figures'/f'{name}.png',dpi=180);fig.savefig(O/'figures'/f'{name}.svg');plt.close(fig)
 x=np.arange(10);colors=['#2166ac','#b35806']
 fig,axs=plt.subplots(1,2,figsize=(12,4.7),sharey=True)
 for ax,t in zip(axs,'AB'):
  z=cancer[(cancer.branch=='P')&(cancer.support=='native')&(cancer.representation==t)].set_index('cancer').loc[C];ax.plot(x,z.r2_M0,'o-',label='M0');ax.plot(x,z.r2_M1,'s--',label='M1');ax.axhline(0,color='.6',lw=.8);ax.set_xticks(x,C,rotation=50);ax.set_title('Literal '+t);ax.set_ylabel('Gene-equal mean held-out R2 (symlog axis)');ax.set_yscale('symlog',linthresh=.1);ax.legend()
 fig.suptitle('A  Model performance; same paired test support within each representation');figsave(fig,'Figure_A')
 fig,ax=plt.subplots(figsize=(10,5))
 for ti,t in enumerate('AB'):
  z=cancer[(cancer.branch=='P')&(cancer.support=='native')&(cancer.representation==t)].set_index('cancer').loc[C];xx=x+(-.12 if ti==0 else .12);ax.vlines(xx,z.delta_r2_split_min,z.delta_r2_split_max,color=colors[ti]);ax.scatter(xx,z.delta_r2,c=colors[ti],label=t,zorder=3)
 ax.axhline(0,color='.3',lw=1);ax.set_xticks(x,C,rotation=45);ax.set_ylabel('Primary held-out deltaR2 (symlog axis)');ax.set_yscale('symlog',linthresh=.001);ax.set_ylim(float(cancer[(cancer.branch=='P')&(cancer.support=='native')].delta_r2_split_min.min())*1.15,.001);ax.set_title('B  Points: ten-repeat mean; bars: split min–max (not confidence intervals)');ax.legend(title='Literal');figsave(fig,'Figure_B')
 fig,axs=plt.subplots(1,2,figsize=(11,4.8))
 for ax,t in zip(axs,'AB'):
  a=comp[(comp.representation==t)&(comp.historical_S==1)].dropna(subset=['delta_r2','partial_r2']);ax.scatter(a.partial_r2,a.delta_r2,s=3,alpha=.12,color='#2166ac',rasterized=True);ax.set_yscale('symlog',linthresh=.02);ax.axhline(0,color='r',lw=.8);ax.set_xlabel('Historical in-sample partial R2');ax.set_ylabel('Held-out deltaR2 (symlog axis)');ax.set_title(f'Literal {t}; fixed historical members')
 fig.suptitle('C  Descriptive in/out association; different estimands, no bias subtraction');figsave(fig,'Figure_C')
 fig,axs=plt.subplots(1,2,figsize=(11,4.7))
 for ax,su in zip(axs,['native','common']):
  a=cancer[(cancer.branch=='P')&(cancer.support==su)].pivot(index='cancer',columns='representation',values='delta_r2').loc[C];ax.scatter(a.A,a.B)
  lo=max(a.min());hi=min(a.max())
  if lo<hi:ax.plot([lo,hi],[lo,hi],color='.6',lw=1)
  ax.set_xlim(a.A.min()*1.5,a.A.max()*1.5 if a.A.max()>0 else a.A.max()/1.5);ax.set_ylim(a.B.min()*1.5,.002)
  for c,r in a.iterrows():ax.annotate(c,(r.A,r.B),fontsize=8,xytext=({'CCRCC':(5,-12),'COAD':(5,5),'LUAD':(5,-12),'UCEC':(5,5)} if su=='common' else {'COAD':(3,-12),'CCRCC':(-40,-8),'UCEC':(-34,8)}).get(c,(3,3)),textcoords='offset points')
  
  if su=='native':ax.set_xscale('symlog',linthresh=.001)
  else:ax.xaxis.set_major_locator(MaxNLocator(4))
  ax.set_xlabel('Literal A deltaR2'+(' (symlog axis)' if su=='native' else ''));ax.set_ylabel('Literal B deltaR2');ax.set_title('Native (supports may differ)' if su=='native' else 'Common support (retrained and paired)')
 fig.suptitle('D  A/B comparison');figsave(fig,'Figure_D')
 fig,axs=plt.subplots(1,2,figsize=(12,4.8))
 for ti,t in enumerate('AB'):
  a=cancer[(cancer.branch=='P')&(cancer.support=='native')&(cancer.representation==t)].set_index('cancer').loc[C];axs[0].bar(x+(ti-.5)*.36,a.n_primary_genes/10795,width=.36,label=t);axs[1].bar(x+(ti-.5)*.36,a.mean_gene_test_coverage,width=.36,label=t)
 for ax,title in zip(axs,['Genes with primary metric / 10,795','Paired test coverage / full candidate-case frame']):ax.set_xticks(x,C,rotation=50);ax.set_ylim(0,1);ax.set_title(title);ax.legend(title='Literal')
 fig.suptitle('E  Eligibility and coverage; mean over ten repeats');figsave(fig,'Figure_E')
 fig,axs=plt.subplots(1,2,figsize=(12,4.8),sharey=True)
 for ax,t in zip(axs,'AB'):
  for b,mark in [('P','o'),('S_fixed3116','s'),('S_available_descriptive','x')]:
   a=cancer[(cancer.branch==b)&(cancer.support=='native')&(cancer.representation==t)].set_index('cancer').loc[C];ax.plot(x,a.delta_r2,marker=mark,label=b)
  ax.axhline(0,color='.5',lw=.8);ax.set_xticks(x,C,rotation=50);ax.set_title('Literal '+t);ax.set_ylabel('Held-out deltaR2 (symlog axis)');ax.set_yscale('symlog',linthresh=.001);ax.legend(fontsize=8)
 fig.suptitle('F  POST_HOC_HISTORICAL_SET_PREDICTIVE_SENSITIVITY');figsave(fig,'Figure_F')
if __name__=='__main__':main()
