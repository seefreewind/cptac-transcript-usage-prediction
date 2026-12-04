from run import *
def num(x):
 try:return float(x)
 except (TypeError,ValueError):return np.nan
def main():
 C=old.CANCERS
 assert all((O/'results'/f'{c}_checkpoint.json').exists() for c in C)
 allrows={k:sum([read(O/'results'/f'{c}_{k}.tsv.gz') for c in C],[]) for k in ['genes','estimates','diagnostics','excluded_audit','validation','case_support','failures','concentration']}
 e=allrows['estimates'];gg=allrows['genes'];d=allrows['diagnostics'];a=allrows['excluded_audit'];support=allrows['case_support']
 for x in e:
  ns=[int(y['n_complete']) for y in gg if all(y[k]==x[k] for k in ['cancer','representation','basis'])]
  x.update(n_complete_min=min(ns),n_complete_median=float(np.median(ns)),n_complete_max=max(ns))
 write(O/'S2_DS3116_CANCER_ESTIMATES.tsv',[x for x in e if x['endpoint']=='raw' and x['basis']=='ORIGINAL_CASE_SUPPORT'])
 write(O/'S2_DS3116_NULL_EXCESS.tsv',[x for x in e if x['endpoint']=='null_excess' and x['basis']=='ORIGINAL_CASE_SUPPORT'])
 write(O/'S2_DS3116_JACKKNIFE_DIAGNOSTICS.tsv',d)
 write(O/'EXCLUDED_GENE_AUDIT.tsv',a)
 write(O/'results/SHARED_CASE_ESTIMATES.tsv',[x for x in e if x['basis']=='SHARED_CASE_SUPPORT'])
 write(O/'qc/SCALAR_BATCH_VALIDATION.tsv',allrows['validation'])
 write(O/'results/AB_CASE_SUPPORT.tsv',support)
 write(O/'results/GENE_CONCENTRATION.tsv',allrows['concentration'])
 write(O/'results/NEW_FAILURES.tsv',[x for x in allrows['failures'] if x.get('status')!='NO_RECORDS'])
 # Full ten-cancer synthesis is unavailable if any required CI is unavailable.
 meta=[]
 for basis in ['ORIGINAL_CASE_SUPPORT','SHARED_CASE_SUPPORT']:
  for t in 'AB':
   for endpoint in ['raw','null_excess']:
    rr=[x for x in e if x['basis']==basis and x['representation']==t and x['endpoint']==endpoint]
    assert len(rr)==10
    good=all(np.isfinite(num(x['se'])) and num(x['se'])>0 for x in rr)
    m=dict(population='S2_DS3116',label='POST_HOC_NUMERICAL_STABILITY_SENSITIVITY',basis=basis,representation=t,endpoint=endpoint,k_required=10,k_valid=sum(np.isfinite(num(x['se'])) and num(x['se'])>0 for x in rr),status='CONDITIONAL_SELECTED_STABILITY_SET' if good else 'BLOCKED_FIXED_TARGET_CI',mu=None,se_hk=None,ci_low=None,ci_high=None,pi_low=None,pi_high=None,tau2=None,I2=None,Q=None,Q_p=None)
    if good:
     mm=models.reml_meta(np.array([num(x['mean']) for x in rr]),np.array([num(x['se']) for x in rr]));mm.pop('k');m.update(mm)
    meta.append(m)
 write(O/'S2_DS3116_META_ANALYSIS.tsv',[m for m in meta if m['basis']=='ORIGINAL_CASE_SUPPORT'])
 write(O/'results/SHARED_CASE_META_ANALYSIS.tsv',[m for m in meta if m['basis']=='SHARED_CASE_SUPPORT'])
 # Compare original S2, cancer-specific S2_STABLE and unified S2_DS3116.
 comparisons=[];oldmetas=[];ranks=[];mdeltas=[]
 for endpoint,filename in [('raw','COMMON_GENE'),('null_excess','NULL_EXCESS')]:
  oe=read(P/f'results/{filename}_CANCER_ESTIMATES.tsv');om=read(P/f'results/{filename}_META_ANALYSIS.tsv')
  for t in 'AB':
   new={x['cancer']:x for x in e if x['basis']=='ORIGINAL_CASE_SUPPORT' and x['representation']==t and x['endpoint']==endpoint}
   for pop in ['S2','S2_STABLE']:
    prev={x['cancer']:x for x in oe if x['population']==pop and x['representation']==t};assert len(prev)==10
    hm=next(x for x in om if x['population']==pop and x['representation']==t);oldmetas.append(hm)
    nm=next(x for x in meta if x['basis']=='ORIGINAL_CASE_SUPPORT' and x['representation']==t and x['endpoint']==endpoint)
    for c in C:
     z=new[c];h=prev[c];r=dict(cancer=c,representation=t,endpoint=endpoint,old_population=pop,new_population='S2_DS3116',old_n_genes=int(h['n_genes']),new_n_genes=3116)
     for key in ['mean','median','negative_fraction','se','ci_low','ci_high']:
      r['old_'+key]=h[key] or 'NA';r['new_'+key]=z[key];r['delta_'+key]=num(z[key])-num(h[key])
     r['relative_mean_change']=(num(z['mean'])-num(h['mean']))/num(h['mean']);comparisons.append(r)
    ar=stats.rankdata([num(prev[c]['mean']) for c in C]);br=stats.rankdata([num(new[c]['mean']) for c in C]);rho=float(stats.spearmanr(ar,br).statistic)
    for j,c in enumerate(C):ranks.append(dict(cancer=c,representation=t,endpoint=endpoint,old_population=pop,old_rank=ar[j],new_rank=br[j],delta_rank=br[j]-ar[j],spearman=rho))
    r=dict(representation=t,endpoint=endpoint,old_population=pop,new_population='S2_DS3116',old_status=hm['status'],new_status=nm['status'])
    for key in ['mu','ci_low','ci_high','pi_low','pi_high','tau2','I2','Q']:
     r['old_'+key]=hm[key] or 'NA';r['new_'+key]=nm[key];r['delta_'+key]=num(nm[key])-num(hm[key])
    mdeltas.append(r)
 write(O/'results/THREE_ESTIMAND_CANCER_COMPARISON.tsv',comparisons)
 write(O/'results/THREE_ESTIMAND_META_COMPARISON.tsv',mdeltas)
 write(O/'results/CANCER_RANK_COMPARISON.tsv',ranks)
 # Selection diagnostics are descriptive; no claim of random or ignorable selection.
 selection=[];metrics=['n_complete','P_sd','P_residual_variance','P_nonmodal_n','P_nonzero_n','protein_missing_fraction','protein_median','RSEM_median','transcript_count','partial_r2','null_excess']
 for c in C:
  for t in 'AB':
   for group,rows in [('RETAINED_DS3116',[x for x in gg if x['cancer']==c and x['representation']==t and x['basis']=='ORIGINAL_CASE_SUPPORT']),('EXCLUDED_TEN',[x for x in a if x['cancer']==c and x['representation']==t])]:
    assert len(rows)==(3116 if group=='RETAINED_DS3116' else 10)
    for key in metrics:
     v=np.array([num(x[key]) for x in rows]);v=v[np.isfinite(v)]
     selection.append(dict(cancer=c,representation=t,group=group,metric=key,n=len(v),minimum=float(v.min()),p25=float(np.quantile(v,.25)),median=float(np.median(v)),p75=float(np.quantile(v,.75)),maximum=float(v.max())))
 write(O/'results/SELECTION_COMPARISON.tsv',selection)
 # Paired A-minus-B contrasts only use truly identical per-gene cases.
 contrasts=[];pairedmeta=[]
 for c in C:
  z=np.load(O/'results'/f'{c}_replicates.npz');assert np.array_equal(z['SHARED_CASE_SUPPORT_A_case_ids'],z['SHARED_CASE_SUPPORT_B_case_ids'])
  for endpoint in ['raw','null_excess']:
   values={};reps={}
   for t in 'AB':
    values[t]=next(num(x['mean']) for x in e if x['basis']=='SHARED_CASE_SUPPORT' and x['representation']==t and x['endpoint']==endpoint and x['cancer']==c)
    reps[t]=z[f'SHARED_CASE_SUPPORT_{t}_raw'].mean(0)
    if endpoint=='null_excess':reps[t]=reps[t]-z[f'SHARED_CASE_SUPPORT_{t}_null_reference'].mean(0)
   point=values['A']-values['B'];contrasts.append(dict(cancer=c,endpoint=endpoint,contrast='A_minus_B',basis='SHARED_CASE_SUPPORT',mean=point,**ci(point,reps['A']-reps['B'])))
 for endpoint in ['raw','null_excess']:
  rr=[x for x in contrasts if x['endpoint']==endpoint]
  if all(np.isfinite(num(x['se'])) and num(x['se'])>0 for x in rr):pairedmeta.append(dict(endpoint=endpoint,contrast='A_minus_B',basis='SHARED_CASE_SUPPORT',**models.reml_meta([x['mean'] for x in rr],[x['se'] for x in rr])))
 write(O/'results/SHARED_CASE_PAIRED_CONTRASTS.tsv',contrasts)
 write(O/'results/SHARED_CASE_PAIRED_META.tsv',pairedmeta)
 # Scalar reproduced historical failures must be the exact ten, no additional pruning.
 fails=[x for x in a if x['deleted_case_id']!='NONE'];assert len(fails)==10
 assert len({x['gene_id'] for x in fails})==10
 assert all(x['scalar_failure_reason']!='OK' for x in fails)
 assert all(x['status']=='PASS' for x in allrows['validation'])
 assert all(int(x['n_refits'])==3116 for x in d)
 (O/'results/summary.json').write_text(json.dumps(dict(meta=meta,failures=fails,case_support_different=sum(x['identical_case_support']=='0' for x in support),n_diagnostic_rows=len(d),n_refits=sum(int(x['n_refits']) for x in d),n_scalar_validation=len(allrows['validation']),max_scalar_difference=max(num(x['abs_difference']) for x in allrows['validation']),new_failed_replicates=sum(x['status']!='PASS' for x in d)),indent=2))
 print('SUMMARIZED',len(d),'case deletions',sum(int(x['n_refits']) for x in d),'gene refits',flush=True)
if __name__=='__main__':main()
