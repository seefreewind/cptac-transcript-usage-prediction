from context import *
def resource_stop(state,start):
 elapsed=time.time()-start;peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
 if elapsed>=4*3600 or peak>3*1024**3:
  state.update(status='PARTIAL_RESOURCE_STOP',wall_seconds=elapsed,peak_rss_bytes=peak);atomic_json(O/'logs/RUN_STATE.json',state);return True
 return False
def main():
 fp=fingerprint();pre=json.loads((O/'qc/PREFLIGHT_PASS.json').read_text());assert pre['status']=='PASS' and pre['fingerprint']==fp
 statefile=O/'logs/RUN_STATE.json'
 if statefile.exists():
  state=json.loads(statefile.read_text());assert state['fingerprint']==fp;start=state['started_epoch']
 else:
  start=time.time();state=dict(status='RUNNING',fingerprint=fp,started_epoch=start,seed_master=CFG['new_master_seed'],N=2000,B=1999,threads=1);atomic_json(statefile,state)
 total=0
 for i,name in enumerate(CFG['scenarios']):
  m,s=scenario(i);frozen=np.load(O/'config'/f'SYNTHETIC_DESIGN_{i:02d}_{name}.npz')
  for t in 'AB':assert np.array_equal(frozen[t+'_X'],s['ds'][t]['X']) and np.array_equal(frozen[t+'_mask'],s['ds'][t]['mask'])
  for first in range(0,2000,50):
   prefix=O/'checkpoints'/f'{i:02d}_{name}_{first:04d}';tab=prefix.with_suffix('.tsv');npz=prefix.with_suffix('.npz');ck=prefix.with_suffix('.json')
   if ck.exists():
    c=json.loads(ck.read_text());assert c['fingerprint']==fp and c['table_sha256']==sha(tab) and c['null_sha256']==sha(npz)
    saved=read(tab);assert len(saved)==100 and {int(r['outer']) for r in saved}==set(range(first,first+50))
    # Verify each resumed scenario's first completed block against same seeds.
    if first==0:
     yy,_=m.outcome(s,rng(1101,i,first));replay=evaluate(yy,s,weights(i,first,s['N']));z=np.load(npz)
     for t in 'AB':assert np.array_equal(replay[t][1],z[t][0])
    total+=50;continue
   if resource_stop(state,start):return
   rows=[];draws={t:[] for t in 'AB'};blockstart=time.time()
   for outer in range(first,first+50):
    if resource_stop(state,start):
     # A partial uncommitted block is not counted or statistically skipped.
     return
    Y,_=m.outcome(s,rng(1101,i,outer));W=weights(i,outer,s['N'])
    try:answers=evaluate(Y,s,W)
    except Exception as ex:
     fail=dict(scenario=name,index=i,outer=outer,reason=str(ex),traceback=traceback.format_exc(),fingerprint=fp,outcome_seed=[CFG['new_master_seed'],1101,i,outer],weight_seed=[CFG['new_master_seed'],1102,i,outer])
     atomic_json(O/'results'/f'NUMERICAL_FAILURE_{i:02d}_{outer:04d}.json',fail);state.update(status='NOT_QUALIFIED_FINAL',numerical_failure=fail,wall_seconds=time.time()-start);atomic_json(statefile,state);return
    paired_null=answers['A'][1]-answers['B'][1];paired_inner=float(paired_null.std(ddof=1)/np.sqrt(1999))
    for t in 'AB':
     obs,bs=answers[t];q=np.quantile(bs,[.025,.5,.95,.975,.99]);exceed=int(np.count_nonzero(bs>=obs));pv=(1+exceed)/2000;analytic=float(np.mean(1/(s['ds'][t]['df']+1)))
     rows.append(dict(scenario=name,scenario_index=i,representation=t,outer=outer,method='HC2_RADEMACHER_V2',observed=obs,analytical_reference=analytic,null_mean=float(bs.mean()),null_median=float(q[1]),null_q95=float(q[2]),null_q99=float(q[4]),null_central95_low=float(q[0]),null_central95_high=float(q[3]),null_mean_MCSE=float(bs.std(ddof=1)/np.sqrt(1999)),null_minus_analytic=float(bs.mean()-analytic),central95_covered=int(q[0]<=obs<=q[3]),p_empirical=pv,p_MCSE=float(np.sqrt(pv*(1-pv)/2000)),exceedances=exceed,inner_completed=1999,rejected=int(pv<=.05),paired_AB_null_mean_inner_MCSE=paired_inner,outcome_seed=f"{CFG['new_master_seed']}:1101:{i}:{outer}",weight_seed=f"{CFG['new_master_seed']}:1102:{i}:{outer}",numerical_failures=0,simulation_failures=0,status='OK'))
     draws[t].append(bs)
   tmp=tab.with_suffix('.tmp');write(tmp,rows);tmp.replace(tab)
   tmp=npz.with_suffix('.tmp')
   with tmp.open('wb') as f:np.savez_compressed(f,**{t:np.array(draws[t]) for t in 'AB'})
   tmp.replace(npz);atomic_json(ck,dict(fingerprint=fp,table_sha256=sha(tab),null_sha256=sha(npz),scenario=name,first=first,last=first+49,outer_completed=50,inner_per_outer=1999,block_seconds=time.time()-blockstart))
   total+=50;state.update(status='RUNNING',last_scenario=name,last_completed_outer=first+49,completed_paired_outer=total,wall_seconds=time.time()-start,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss);atomic_json(statefile,state)
  print('SCENARIO_COMPLETE',name,'paired_outer',total,flush=True)
 state.update(status='COMPLETE',wall_seconds=time.time()-start,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,completed_paired_outer=total);atomic_json(statefile,state);print('CONFIRMATORY_SIMULATION_COMPLETE',flush=True)
if __name__=='__main__':main()
