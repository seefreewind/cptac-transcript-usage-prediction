from engine import *
rows=read(O/'SYNTHETIC_NULL_CALIBRATION.tsv');cache={}
for x in rows:
 key=x['stage'],x['scenario']
 if key not in cache:cache[key]=read(O/'results'/f'{key[0]}_{key[1]}.tsv')
 rr=[r for r in cache[key] if r['method']==x['method'] and r['representation']==x['representation'] and r['status']=='OK'];n=len(rr);obs=np.array([float(r['observed']) for r in rr]);null=np.array([float(r['null_mean']) for r in rr]);diff=null-obs;se=diff.std(ddof=1)/np.sqrt(n)
 x.update(reference_mean_bias_vs_true_MCmean=float(diff.mean()),paired_bias_MCSE=float(se),bias_MC_low=float(diff.mean()-1.96*se),bias_MC_high=float(diff.mean()+1.96*se))
 for q,keyname in [(.5,'median'),(.95,'q95'),(.99,'q99')]:
  ordered=np.sort(obs);lo=int(stats.binom.ppf(.025,n,q));hi=int(stats.binom.ppf(.975,n,q))+1
  x['true_null_'+keyname]=float(np.quantile(obs,q));x['true_null_'+keyname+'_MC_low']=float(ordered[lo-1]) if lo>=1 else 'UNBOUNDED_LOWER';x['true_null_'+keyname+'_MC_high']=float(ordered[hi-1]) if hi<=n else 'UNBOUNDED_UPPER'
  vals=np.array([float(r['null_'+keyname]) for r in rr]);x['average_conditional_'+keyname+'_outer_MCSE']=float(vals.std(ddof=1)/np.sqrt(n))
write(O/'SYNTHETIC_NULL_CALIBRATION.tsv',rows);print('DISTRIBUTION_METRICS_ADDED',len(rows),flush=True)
