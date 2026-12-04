from engine import *
sys.path.insert(0,str(R/'phase1a/code'));import models
FINGERPRINT=hashlib.sha256(Path(__file__).read_bytes()+Path(__file__).with_name('engine.py').read_bytes()+(O/'config/FROZEN_PLAN.json').read_bytes()).hexdigest()
def main():
 start=time.time();resource_rows=[];nulls={};checks=[]
 for ci,c in enumerate(C):
  target=O/'results'/f'STRESS_{c}.tsv';prev=cached(target,FINGERPRINT)
  if prev is not None:
   rows=prev
  else:
   masks,cases,genes=historical_masks(c,None);s=scenario('C_rho070',200+ci,3116,masks);Y,_=outcome(s,rng(50,ci));U=rng(51,ci).random((PLAN['stress_B'],len(cases)));rows=[]
   for method in METHODS:
    W=weights(U,method)
    for t in 'AB':
     ts=time.perf_counter();bs=boot(Y,s['ds'][t],W,method.split('_')[0],PLAN['stress_chunk']);elapsed=time.perf_counter()-ts;obs=float(fit(Y,s['ds'][t])[0].mean())
     for b,v in enumerate(bs):rows.append(dict(cancer=c,method=method,representation=t,replicate=b,null_statistic=float(v),synthetic_observed_statistic=obs,n_genes=3116,n_cases=len(cases),bootstrap_B=len(bs),seconds=elapsed,seconds_per_replicate=elapsed/len(bs),status='OK'))
   checkpoint(target,rows,FINGERPRINT);print('STRESS_CHECKPOINT',c,flush=True)
  for method in METHODS:
   for t in 'AB':
    rr=[x for x in rows if x['method']==method and x['representation']==t];assert len(rr)==PLAN['stress_B'];rr=sorted(rr,key=lambda x:int(x['replicate']));nulls[c,method,t]=np.array([float(x['null_statistic']) for x in rr]);resource_rows.append({k:rr[0][k] for k in ['cancer','method','representation','n_genes','n_cases','bootstrap_B','seconds','seconds_per_replicate']})
  # Same seed keys replay exactly; masks are the frozen real membership, not resampled masks.
  checks.append(dict(cancer=c,n_genes=len(genes),case_support_A_min=int(masks['A'].sum(1).min()),case_support_B_min=int(masks['B'].sum(1).min()),AB_mask_different_genes=int(np.sum(np.any(masks['A']!=masks['B'],axis=1))),mask_sha256=hashlib.sha256(masks['A'].tobytes()+masks['B'].tobytes()).hexdigest(),gene_sha256=hashlib.sha256(('\n'.join(genes)+'\n').encode()).hexdigest(),status='PASS'))
 write(O/'results/STRESS_RESOURCE_TIMINGS.tsv',resource_rows);write(O/'qc/REAL_MASK_TRANSPORT.tsv',checks)
 se_rows=read(P/'S2_DS3116_CANCER_ESTIMATES.tsv');meta=[];summaries=[]
 for method in METHODS:
  for t in 'AB':
   se=np.array([float(next(x['se'] for x in se_rows if x['cancer']==c and x['representation']==t)) for c in C]);matrix=np.stack([nulls[c,method,t] for c in C],axis=1);ts=time.perf_counter()
   for b,theta in enumerate(matrix):
    mm=models.reml_meta(theta,se)
    assert mm['k']==10 and all(np.isfinite(mm[k]) for k in ['mu','tau2','ci_low','ci_high'])
    meta.append(dict(method=method,representation=t,replicate=b,equal_weight_mean=float(theta.mean()),conditional_REML_mu=mm['mu'],reestimated_tau2=mm['tau2'],fixed_SE_source='Phase1A_R observed raw case-Jackknife SE; conditional input',status='OK'))
   elapsed=time.perf_counter()-ts
   subset=[x for x in meta if x['method']==method and x['representation']==t]
   for endpoint in ['equal_weight_mean','conditional_REML_mu']:
    vv=np.array([x[endpoint] for x in subset]);summaries.append(dict(method=method,representation=t,statistic=endpoint,B=len(vv),null_mean=float(vv.mean()),null_mean_MCSE=float(vv.std(ddof=1)/np.sqrt(len(vv))),null_median=float(np.median(vv)),null_q95=float(np.quantile(vv,.95)),null_q99=float(np.quantile(vv,.99)),null_reference_025=float(np.quantile(vv,.025)),null_reference_975=float(np.quantile(vv,.975)),REML_seconds_for_B=elapsed,status='SYNTHETIC_CONDITIONAL_REFERENCE_NOT_EFFECT_CI'))
 write(O/'results/TEN_CANCER_SYNTHETIC_NULL_REPLICATES.tsv',meta);write(O/'results/TEN_CANCER_SYNTHETIC_NULL_SUMMARY.tsv',summaries)
 (O/'logs/stress_runtime.json').write_text(json.dumps(dict(seconds=time.time()-start,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2));print('STRESS_COMPLETE',flush=True)
if __name__=='__main__':main()
