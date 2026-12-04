from engine import *
FINGERPRINT=hashlib.sha256(Path(__file__).read_bytes()+Path(__file__).with_name('engine.py').read_bytes()+(O/'config/FROZEN_PLAN.json').read_bytes()).hexdigest()
def summarize_rows(rows,stage):
 out=[]
 for scenario_name in sorted({x['scenario'] for x in rows}):
  for method in sorted({x['method'] for x in rows}):
   for t in 'AB':
    rr=[x for x in rows if x['scenario']==scenario_name and x['method']==method and x['representation']==t];n=len(rr)
    if not n:continue
    failure=sum(x['status']!='OK' for x in rr);valid=[x for x in rr if x['status']=='OK'];nv=len(valid)
    if not nv:out.append(dict(stage=stage,scenario=scenario_name,method=method,representation=t,outer=n,failure_fraction=1,status='FAIL'));continue
    val=lambda key:np.array([float(x[key]) for x in valid]);reject=int(sum(val('p_empirical')<=.05));cover=int(sum(val('central95_covered')));lo,hi=wilson(reject,nv);cl,ch=wilson(cover,nv);size=reject/nv;coverage=cover/nv
    passed=(failure==0 and hi<=.12 and lo<=.075 and hi>=.025 and cl<=.95 and ch>=.90)
    r=dict(stage=stage,scenario=scenario_name,method=method,representation=t,outer=n,valid=nv,TypeI_error=size,TypeI_MCSE=float(np.sqrt(size*(1-size)/nv)),TypeI_MC_low=lo,TypeI_MC_high=hi,central95_null_reference_coverage=coverage,coverage_MC_low=cl,coverage_MC_high=ch,failure_fraction=failure/n,mean_observed_statistic=float(val('observed').mean()),observed_mean_MCSE=float(val('observed').std(ddof=1)/np.sqrt(nv)),mean_analytical_reference=float(val('analytical_reference').mean()),mean_empirical_null=float(val('null_mean').mean()),empirical_null_mean_outer_MCSE=float(val('null_mean').std(ddof=1)/np.sqrt(nv)),mean_null_median=float(val('null_median').mean()),mean_null_q95=float(val('null_q95').mean()),mean_null_q99=float(val('null_q99').mean()),mean_null_mean_inner_MCSE=float(val('null_mean_MCSE').mean()),mean_P_MCSE=float(val('p_MCSE').mean()),status='PASS' if passed else 'FAIL')
    if stage=='ALTERNATIVE':
     r['power']=r.pop('TypeI_error');r['power_MCSE']=r.pop('TypeI_MCSE');r['power_MC_low']=r.pop('TypeI_MC_low');r['power_MC_high']=r.pop('TypeI_MC_high');r['status']='DESCRIPTIVE_POWER_NOT_SIZE_GATE'
     for k in ['beta_hat_mean','beta_oracle_mean','beta_bias_mean','beta_HC3_coverage_fraction']:
      r[k]=float(val(k).mean());r[k+'_MCSE']=float(val(k).std(ddof=1)/np.sqrt(nv))
    out.append(r)
 return out
def block(scenario_name,index,stage,methods,N):
 target=O/'results'/f'{stage}_{scenario_name}.tsv';previous=cached(target,FINGERPRINT)
 if previous is not None:return previous
 s=scenario(scenario_name,index,PLAN['synthetic_genes']);rows=[];B=PLAN['bootstrap_B'];domain={'DEVELOPMENT':20,'QUALIFICATION':30,'ALTERNATIVE':40}[stage];delta=.15 if scenario_name=='G_weak' else .35 if scenario_name=='G_strong' else 0
 for outer in range(N):
  rr=rng(domain,index,outer);Y,mu=outcome(s,rr,delta);u=rr.random((B,s['N']))
  for method in methods:
   W=weights(u,method);hc=method.split('_')[0]
   for t in 'AB':
    d=s['ds'][t]
    try:
     parts,_,resid,extra=fit(Y,d);obs=float(parts.mean());bs=boot(Y,d,W,hc);pv=(1+int(sum(bs>=obs)))/(B+1);q=np.quantile(bs,[.025,.5,.95,.975,.99]);mean=float(bs.mean());r=dict(stage=stage,scenario=scenario_name,method=method,representation=t,outer=outer,observed=obs,analytical_reference=float(np.mean(1/(d['df']+1))),null_mean=mean,null_mean_MCSE=float(bs.std(ddof=1)/np.sqrt(B)),null_median=q[1],null_q95=q[2],null_q99=q[4],null_central95_low=q[0],null_central95_high=q[3],central95_covered=int(q[0]<=obs<=q[3]),p_empirical=pv,p_MCSE=float(np.sqrt(pv*(1-pv)/(B+1))),status='OK')
     if delta:
      beta=extra/np.sqrt(d['n']);oracle=np.einsum('gn,gn->g',d['V'],mu*d['mask'])/np.sqrt(d['n']);e1=resid-extra[:,None]*d['V'];h1=d['h']+d['V']**2;se=np.sqrt(np.sum((d['V']*e1/(1-h1))**2,axis=1)/d['n']);crit=stats.t.ppf(.975,d['df']);r.update(beta_hat_mean=float(beta.mean()),beta_oracle_mean=float(oracle.mean()),beta_bias_mean=float((beta-oracle).mean()),beta_HC3_coverage_fraction=float(np.mean(abs(beta-oracle)<=crit*se)))
     rows.append(r)
    except (ValueError,np.linalg.LinAlgError) as ex:rows.append(dict(stage=stage,scenario=scenario_name,method=method,representation=t,outer=outer,status=str(ex)))
 checkpoint(target,rows,FINGERPRINT);print('CHECKPOINT',stage,scenario_name,flush=True);return rows
def main():
 start=time.time();assert (O/'manifests/before_PASS.json').exists();development=[]
 for i,name in enumerate(PLAN['scenarios']):development.extend(block(name,i,'DEVELOPMENT',METHODS,PLAN['development_outer']))
 dev=summarize_rows(development,'DEVELOPMENT');write(O/'results/DEVELOPMENT_CALIBRATION.tsv',dev)
 scores=[]
 for method in METHODS:
  rr=[x for x in dev if x['method']==method];eligible=all(x['status']=='PASS' for x in rr) and len(rr)==26;score=float(np.mean([abs(x.get('TypeI_error',1)-.05)+.25*abs(x.get('central95_null_reference_coverage',0)-.95) for x in rr]));scores.append(dict(method=method,development_eligible=eligible,score=score,failed_cells=sum(x['status']!='PASS' for x in rr)))
 eligible=[x for x in scores if x['development_eligible']];candidate=min(eligible or scores,key=lambda x:(round(x['score'],12),METHODS.index(x['method'])))['method'];choice=dict(candidate=candidate,development_has_eligible=bool(eligible),scores=scores,selection_used_real_effects=False,diagnostic_only_if_no_development_eligible=not bool(eligible))
 (O/'config/METHOD_SELECTION.json').write_text(json.dumps(choice,indent=2));qualification=[]
 for i,name in enumerate(PLAN['scenarios']):qualification.extend(block(name,i,'QUALIFICATION',[candidate],PLAN['qualification_outer']))
 q=summarize_rows(qualification,'QUALIFICATION');write(O/'SYNTHETIC_NULL_CALIBRATION.tsv',dev+q)
 alternative=[]
 for i,name in enumerate(['G_weak','G_strong']):alternative.extend(block(name,100+i,'ALTERNATIVE',METHODS,PLAN['alternative_outer']))
 power=summarize_rows(alternative,'ALTERNATIVE');write(O/'SYNTHETIC_ALTERNATIVE_POWER.tsv',power)
 write(O/'WILD_BOOTSTRAP_METHOD_COMPARISON.tsv',[dict(method=x['method'],development_eligible=x['development_eligible'],development_failed_cells=x['failed_cells'],development_score=x['score'],selected=int(x['method']==candidate),qualification_status='PASS' if x['method']==candidate and all(z['status']=='PASS' for z in q) else 'FAIL' if x['method']==candidate else 'NOT_RUN_INDEPENDENT_QUALIFICATION',development_TypeI_min=min(z['TypeI_error'] for z in dev if z['method']==x['method']),development_TypeI_max=max(z['TypeI_error'] for z in dev if z['method']==x['method']),weight_third_moment=0 if 'Rademacher' in x['method'] else 1,weight_fourth_moment=1 if 'Rademacher' in x['method'] else 2) for x in scores])
 (O/'logs/calibration_runtime.json').write_text(json.dumps(dict(seconds=time.time()-start,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2));print('CALIBRATION_COMPLETE',candidate,flush=True)
if __name__=='__main__':main()
