import os,sys
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
sys.dont_write_bytecode=True
from pathlib import Path
import csv,gzip,json,hashlib,time,resource
from collections import Counter
O=Path(__file__).resolve().parents[1];R=O.parents[1];P=O.parent/'Phase1A'
sys.path.insert(0,str(R/'phase1a/code'));sys.path.insert(0,str(P/'code'))
import run_phase1a as old,models,numpy as np
from numerics import deletion_batch
from scipy import stats
def read(p):
 with (gzip.open(p,'rt') if p.suffix=='.gz' else p.open()) as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows):
 if not rows:rows=[dict(status='NO_RECORDS')]
 with (gzip.open(p,'wt',newline='') if p.suffix=='.gz' else p.open('w',newline='')) as f:
  w=csv.DictWriter(f,list(dict.fromkeys(k for x in rows for k in x)),delimiter='\t',restval='NA');w.writeheader();w.writerows({k:('NA' if v is None or isinstance(v,(float,np.floating)) and not np.isfinite(v) else v) for k,v in x.items()} for x in rows)
def ci(point,v):
 v=np.asarray(v); n=len(v)
 if n<2 or not np.isfinite(v).all():return dict(se=None,ci_low=None,ci_high=None,status='BLOCKED_FIXED_TARGET_FAILURE')
 se=float(np.sqrt((n-1)/n*np.sum((v-v.mean())**2)));z=stats.t.ppf(.975,n-1)
 return dict(se=se,ci_low=point-z*se,ci_high=point+z*se,status='CONDITIONAL_SELECTED_STABILITY_SET')
def audit_metrics(args):
 lg,p,pu,cn,y=args;raw=np.column_stack([lg,p,pu,cn]);sd=raw.std(0);threshold=1e-8*np.maximum(1,np.max(abs(raw),axis=0))
 x0=models._design([lg,pu,cn]);rp=models._svd_fit(x0,p) if x0 is not None else None
 safe=np.where(sd==0,1,sd);xx=np.column_stack([np.ones(len(p)),(raw-raw.mean(0))/safe])
 singular=np.linalg.svd(xx,compute_uv=False);rank=int(sum(singular>max(xx.shape)*np.finfo(float).eps*singular[0]))
 return dict(n_complete=len(p),P_min=float(p.min()),P_p25=float(np.quantile(p,.25)),P_median=float(np.median(p)),P_p75=float(np.quantile(p,.75)),P_max=float(p.max()),P_sd=float(p.std()),P_n_unique=len(np.unique(p)),P_nonzero_n=int(sum(p!=0)),P_nonmodal_n=int(len(p)-np.unique(p,return_counts=True)[1].max()),P_residual_RSS=float(rp['rss']) if rp and rp['ok'] else np.nan,P_residual_variance=float(rp['rss']/len(p)) if rp and rp['ok'] else np.nan,P_residual_RSS_threshold=1e-18*max(1,float(p@p)),design_rank=rank,P_sd_threshold=float(threshold[1]),logG_sd=float(sd[0]),cnv_sd=float(sd[3]),near_constant_columns=';'.join(np.array(['logG','P','purity','CNV'])[sd<=threshold]))
def main():
 start=time.time();assert (O/'manifests/before_PASS.json').exists()
 plan=json.loads((O/'config/frozen_plan.json').read_text());assert hashlib.sha256((O/'S2_DS3116_MEMBERSHIP.tsv').read_bytes()).hexdigest()==plan['membership_sha256']
 ds=sorted(x['gene_id'] for x in read(O/'S2_DS3116_MEMBERSHIP.tsv'));genes=sorted(ds+plan['excluded']);assert len(ds)==3116 and len(genes)==3126
 txgene,principal,rule=old.load_annotation();txs=old.transcript_ids(old.acquisition_path('BRCA','rna_isoform'));counts=Counter(txgene[t] for t in txs)
 historical={(x['cancer'],x['representation'],x['gene_id']):x for x in read(P/'results/NULL_EXCESS_GENE_LEVEL.tsv.gz') if x['gene_id'] in genes}
 failures=[x for x in read(P/'results/JACKKNIFE_FAILURE_RECORDS.tsv.gz') if x['gene_id'] in plan['excluded'] and x['representation'] in 'AB']
 fingerprint=hashlib.sha256(Path(__file__).read_bytes()+(O/'config/frozen_plan.json').read_bytes()).hexdigest()
 for c in old.CANCERS:
  ck=O/'results'/f'{c}_checkpoint.json'
  if ck.exists():
   cc=json.loads(ck.read_text());assert cc['fingerprint']==fingerprint
   for rel,h in cc['payload_hashes'].items():assert hashlib.sha256((O/rel).read_bytes()).hexdigest()==h
   continue
  cases=old.triple_from_headers(c);nc=len(cases);pack=old.prepare_cancer(c,cases,txs,genes,{g:i for i,g in enumerate(genes)},counts,txgene,principal,rule)
  masks={t:np.isfinite(pack[f'logG_{t}'])&np.isfinite(pack[f'P_{t}'])&np.isfinite(pack['protein'])&np.isfinite(pack['cnv'])&np.isfinite(pack['purity'])[None,:] for t in 'AB'}
  gout=[];est=[];diag=[];aud=[];qcs=[];support=[];newfail=[];tail=[];arrays={}
  for gi,g in enumerate(genes):
   a=set(np.flatnonzero(masks['A'][gi]));b=set(np.flatnonzero(masks['B'][gi]));shared=sorted(a&b)
   if g in ds:support.append(dict(cancer=c,gene_id=g,n_A=len(a),n_B=len(b),n_shared=len(shared),identical_case_support=int(a==b),A_only_cases=';'.join(cases[j] for j in sorted(a-b)),B_only_cases=';'.join(cases[j] for j in sorted(b-a)),shared_case_ids=';'.join(cases[j] for j in shared)))
  # Both original and genuinely shared-case sensitivities are independently refitted.
  for basis in ['ORIGINAL_CASE_SUPPORT','SHARED_CASE_SUPPORT']:
   for t in 'AB':
    chosenmask=masks[t] if basis=='ORIGINAL_CASE_SUPPORT' else masks['A']&masks['B']
    indices=[genes.index(g) for g in ds];active=chosenmask[indices].any(0);ac=np.flatnonzero(active)
    F=np.full((3116,len(ac)),np.nan);NR=F.copy();base=np.full(3116,np.nan);ref=base.copy();refits=np.zeros(len(ac),int)
    for k,gi in enumerate(indices):
     g=genes[gi];ids=np.flatnonzero(chosenmask[gi]);args=tuple(v[ids] for v in (pack[f'logG_{t}'][gi],pack[f'P_{t}'][gi],pack['purity'],pack['cnv'][gi],pack['protein'][gi]));full=models.fit_nested(*args) if len(ids)>=71 else dict(fit_status='BELOW_N')
     if full['fit_status']!='OK':newfail.append(dict(cancer=c,representation=t,basis=basis,gene_id=g,deleted_case_id='FULL_DATA',reason=full['fit_status']));continue
     base[k]=full['partial_r2'];ref[k]=1/(full['df_residual_m1']+1)
     if basis=='ORIGINAL_CASE_SUPPORT':
      h=historical[c,t,g];assert len(ids)==int(h['n_complete']);assert abs(base[k]-float(h['partial_r2']))<1e-10+1e-8*abs(base[k])
     with np.errstate(divide='ignore',invalid='ignore'):bb=deletion_batch(args)
     loc={j:z for z,j in enumerate(ids)}
     for col,j in enumerate(ac):
      # Explicit refit even when the deleted case was outside this gene's mask.
      if j in loc:
       z=loc[j];F[k,col]=bb['full'][z];NR[k,col]=1/(bb['df'][z]+1);status=str(bb['status'][z])
      else:
       unchanged=models.fit_nested(*args);F[k,col]=unchanged.get('partial_r2',np.nan);NR[k,col]=1/(unchanged['df_residual_m1']+1) if unchanged['fit_status']=='OK' else np.nan;status=unchanged['fit_status']
      refits[col]+=1
      if not np.isfinite(F[k,col]):newfail.append(dict(cancer=c,representation=t,basis=basis,gene_id=g,deleted_case_id=cases[j],reason=status))
     # Scalar validation spans the cohort, first and near-boundary genes.
     if k<3 or k%500==0:
      for z in [0,len(ids)//2,len(ids)-1]:
       scalar=models.fit_nested(*(np.delete(v,z) for v in args));col=int(np.flatnonzero(ac==ids[z])[0]);err=abs(scalar['partial_r2']-F[k,col]) if scalar['fit_status']=='OK' else np.nan
       assert scalar['fit_status']=='OK' and err<1e-8
       qcs.append(dict(cancer=c,representation=t,basis=basis,gene_id=g,deleted_case_id=cases[ids[z]],abs_difference=err,status='PASS'))
     met=audit_metrics(args)
     gout.append(dict(cancer=c,representation=t,basis=basis,gene_id=g,group='RETAINED_DS3116',partial_r2=base[k],null_reference=ref[k],null_excess=base[k]-ref[k],protein_missing_fraction=float(np.mean(~np.isfinite(pack['protein'][gi]))),protein_median=float(np.nanmedian(pack['protein'][gi])),RSEM_median=float(np.nanmedian(pack['rsem'][gi])),transcript_count=int(counts[g]),principal_rule=rule[g],**met))
    assert np.all(refits==3116), 'NOT_ALL_TARGET_GENES_REFITTED'
    raw=F.mean(0);excess=(F-NR).mean(0)
    for col,j in enumerate(ac):diag.append(dict(cancer=c,representation=t,basis=basis,deleted_case_id=cases[j],n_target=3116,n_refits=int(refits[col]),n_success=int(np.isfinite(F[:,col]).sum()),mean_raw=raw[col],mean_null_reference=NR[:,col].mean(),mean_null_excess=excess[col],min_actual_df=int(min(chosenmask[gi].sum()-int(chosenmask[gi,j])-5 for gi in indices)),status='PASS' if np.isfinite(F[:,col]).all() else 'FIXED_TARGET_FAILURE'))
    for endpoint,vals,th in [('raw',base,raw),('null_excess',base-ref,excess)]:
     point=float(vals.mean());est.append(dict(cancer=c,representation=t,basis=basis,population='S2_DS3116',label=plan['label'],endpoint=endpoint,n_genes=3116,n_active=len(ac),mean=point,median=float(np.median(vals)),p01=float(np.quantile(vals,.01)),p10=float(np.quantile(vals,.1)),p25=float(np.quantile(vals,.25)),p75=float(np.quantile(vals,.75)),p90=float(np.quantile(vals,.9)),p99=float(np.quantile(vals,.99)),negative_fraction=float(np.mean(vals<0)),mean_null_reference=float(ref.mean()),n_failed_replicates=int(sum(~np.isfinite(th))),**ci(point,th)))
    for fraction in [.001,.01,.05,.1]:
     m=max(1,int(np.ceil(fraction*3116)));order=np.argsort(base);top=order[-m:];positive=np.maximum(base-ref,0);negative=np.minimum(base-ref,0)
     tail.append(dict(cancer=c,representation=t,basis=basis,top_fraction=fraction,n_top=m,raw_total_share=float(base[top].sum()/base.sum()),positive_excess_share=float(np.sort(positive)[-m:].sum()/positive.sum()),mean_raw_after_descriptive_top_removal=float(np.delete(base,top).mean()),mean_excess_after_descriptive_top_removal=float(np.delete(base-ref,top).mean()),positive_excess_sum=float(positive.sum()),negative_excess_sum=float(negative.sum()),purpose='DESCRIPTIVE_CONCENTRATION_ONLY_NO_INFERENCE'))
    arrays.update({f'{basis}_{t}_raw':F,f'{basis}_{t}_null_reference':NR,f'{basis}_{t}_base':base,f'{basis}_{t}_case_ids':np.array([cases[j] for j in ac])})
  # Audit all ten exclusions across all20 combinations, not just their failing cancer.
  for gi,g in enumerate(genes):
   if g not in plan['excluded']:continue
   for t in 'AB':
    ids=np.flatnonzero(masks[t][gi]);aa=tuple(v[ids] for v in (pack[f'logG_{t}'][gi],pack[f'P_{t}'][gi],pack['purity'],pack['cnv'][gi],pack['protein'][gi]));ff=models.fit_nested(*aa);mm=audit_metrics(aa)
    row=dict(cancer=c,representation=t,basis='ORIGINAL_CASE_SUPPORT',gene_id=g,group='EXCLUDED_TEN',full_fit_status=ff['fit_status'],partial_r2=ff.get('partial_r2',np.nan),null_reference=1/(len(ids)-4),null_excess=ff.get('partial_r2',np.nan)-1/(len(ids)-4),protein_missing_fraction=float(np.mean(~np.isfinite(pack['protein'][gi]))),protein_median=float(np.nanmedian(pack['protein'][gi])),RSEM_median=float(np.nanmedian(pack['rsem'][gi])),transcript_count=int(counts[g]),principal_rule=rule[g],**mm)
    related=[x for x in failures if x['cancer']==c and x['representation']==t and x['gene_id']==g]
    if related:
     for h in related:
      j=list(ids).index(cases.index(h['deleted_case_id']));dd=tuple(np.delete(v,j) for v in aa);dm=audit_metrics(dd);sf=models.fit_nested(*dd)
      aud.append({**row,'deleted_case_id':h['deleted_case_id'],'historical_failure_reason':h['full_status'],'scalar_failure_reason':sf['fit_status'],'numerical_failure_reason':dm['near_constant_columns']+' SD at/below numerical threshold' if dm['near_constant_columns'] else sf['fit_status'],**{'deletion_'+k:v for k,v in dm.items()},'deleted_case_P':float(aa[1][j]),'deleted_case_protein':float(aa[4][j])})
    else:aud.append({**row,'deleted_case_id':'NONE','historical_failure_reason':'NO_FAILURE_IN_THIS_COMBINATION','scalar_failure_reason':'NOT_APPLICABLE','numerical_failure_reason':'NOT_APPLICABLE'})
  payloads={}
  for name,rows in [('genes',gout),('estimates',est),('diagnostics',diag),('excluded_audit',aud),('validation',qcs),('case_support',support),('failures',newfail),('concentration',tail)]:
   p=O/'results'/f'{c}_{name}.tsv.gz';write(p,rows);payloads[str(p.relative_to(O))]=hashlib.sha256(p.read_bytes()).hexdigest()
  p=O/'results'/f'{c}_replicates.npz';np.savez_compressed(p,gene_ids=np.array(ds),**arrays);payloads[str(p.relative_to(O))]=hashlib.sha256(p.read_bytes()).hexdigest()
  ck.write_text(json.dumps(dict(fingerprint=fingerprint,payload_hashes=payloads,case_count=nc),indent=2));print('COMPLETE',c,flush=True)
 (O/'logs/runtime.json').write_text(json.dumps(dict(seconds=time.time()-start,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2))
 print('ALL_DONE',flush=True)
if __name__=='__main__':main()
