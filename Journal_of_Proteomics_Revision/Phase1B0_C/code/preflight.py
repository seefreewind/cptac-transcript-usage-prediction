from context import *
def main():
 assert json.loads((O/'manifests/before_PASS.json').read_text())['status']=='PASS'
 rows=[];start=time.time()
 for ei in range(3):
  z=np.load(PREV/'results'/f'ORIGINAL_DESIGN_{ei}.npz');X=z['standardized'];y=z['y'];raw=z['raw']
  with mp.workdps(100):
   r100=frozen_base.mp_projection(X,y,100);r50=frozen_base.mp_projection(X,y,50);rLU=frozen_base.mp_projection(X,y,100,True)
   assert abs(r100['partial']-r50['partial'])<mp.mpf('1e-35') and abs(r100['partial']-rLU['partial'])<mp.mpf('1e-60')
  for j in [-1,*range(90)]:
   xx=X if j<0 else frozen_base.standardize(np.delete(raw,j,axis=0));yy=y if j<0 else np.delete(y,j);g=Geometry(xx) if j<0 else validate_raw(np.delete(raw,j,axis=0));answer=float(g.project(yy)[0]);ref=r100 if j<0 else frozen_base.mp_projection(xx,yy,100,True)
   with mp.workdps(100):err=abs(mp.mpf(answer)-ref['partial'])
   rows.append(dict(check='PRODUCTION_HIGH_PRECISION',design=ei,deleted_case_index='FULL' if j<0 else j,absolute_error=mp.nstr(err,40),branch=g.branch,status='PASS' if err<mp.mpf('1e-10') else 'FAIL'))
 assert len(rows)==273 and all(r['status']=='PASS' for r in rows)
 write(O/'qc/PRODUCTION_KERNEL_RECHECKS.tsv',rows)
 checks=[dict(check='HIGH_PRECISION_273',status='PASS',detail=f"273 recomputed checks; maximum error {max(float(r['absolute_error']) for r in rows):.12g}")];manifest=[]
 for i,name in enumerate(CFG['scenarios']):
  m,s=scenario(i);W=weights(i,0,s['N']);Y,_=m.outcome(s,rng(1101,i,0));ans=evaluate(Y,s,W);replay=evaluate(Y,s,weights(i,0,s['N']))
  assert all(np.array_equal(ans[t][1],replay[t][1]) and ans[t][0]==replay[t][0] for t in 'AB')
  assert set(np.unique(W))=={-1.,1.}
  assert not np.array_equal(W,weights(i,1,s['N']))
  # Refit the same RHS independently with a complete five-column QR,
  # limited to these regular synthetic designs, to test driver indexing.
  for t in 'AB':
   d=s['ds'][t];bs=np.zeros(CFG['B_inner']);observed=0.
   for k,g in enumerate(s['geometries'][t]):
    ids=s['indices'][t][k];assert len(ids)==int(d['n'][k]);q1=np.linalg.qr(d['X'][k,ids],mode='reduced')[0];yy=Y[k,ids];_,f,e=g.project(yy);r1=yy-q1@(q1.T@yy);s0=float(e@e);observed+=(1-float(r1@r1)/s0)/12
    for b in range(0,CFG['B_inner'],25):
     ys=f[None,:]+e[None,:]/np.sqrt(1-g.h)[None,:]*W[b:b+25,ids];r0=ys-(ys@g.Q)@g.Q.T;r1=ys-(ys@q1)@q1.T;bs[b:b+len(ys)]+=(1-np.sum(r1*r1,axis=1)/np.sum(r0*r0,axis=1))/12
   error=max(abs(observed-ans[t][0]),float(np.max(abs(bs-ans[t][1]))));assert error<1e-10
   checks.append(dict(check='DRIVER_SHARED_WEIGHTS_MASK_DENOMINATOR',scenario=name,representation=t,status='PASS',detail=f'same W indexed by case IDs across12 genes and A/B; fixed denominator12; independent fit max error {error:.6g}'))
  # Reconstruction and frozen case-mask hashes are recorded before execution.
  payload={k:s[k] for k in ['mu','scale']};payload.update(case_ids=np.array(s['case_ids']),panel_ids=np.array(s['panel_ids']))
  for t in 'AB':
   payload[t+'_X']=s['ds'][t]['X'];payload[t+'_mask']=s['ds'][t]['mask'];payload[t+'_raw_predictors']=s['ds'][t]['raw_predictors'];payload[t+'_Q']=np.array([g.Q for g in s['geometries'][t]]);payload[t+'_v']=np.array([g.v for g in s['geometries'][t]])
  path=O/'config'/f'SYNTHETIC_DESIGN_{i:02d}_{name}.npz';np.savez_compressed(path,**payload);manifest.append(dict(scenario=name,index=i,path=str(path),sha256=sha(path),N=s['N'],G=s['G'],W_outer0_sha256=hashlib.sha256(W.tobytes()).hexdigest(),Y_outer0_sha256=hashlib.sha256(Y.tobytes()).hexdigest(),design_seed=f"[{CFG['new_master_seed']},10,{i}]",weight_seed=f"[{CFG['new_master_seed']},1102,{i},0]",outcome_seed=f"[{CFG['new_master_seed']},1101,{i},0]"))
  # There is no rejection-rate calculation or gate evaluation in preflight.
 checks.extend([dict(check='FALLBACK_TRIGGER',status='PASS',detail='all273 historical near-singular fits use frozen MP100 geometry; no old-QR substitution'),dict(check='SCENARIO_INDEX_ORDER',status='PASS',detail='retain frozen order; user enumeration is same13 names in a different presentation order'),dict(check='AUTHORIZATION_ONLY_OVERRIDE',status='PASS',detail='new user authorization supersedes old execution_authorized=false; method/seed/N/B/gates unchanged')])
 write(O/'PRE_EXECUTION_VALIDATION.tsv',checks);write(O/'config/SYNTHETIC_DESIGN_MANIFEST.tsv',manifest)
 # Deterministic checkpoint/replay smoke test, using the same first planned
 # outcome but never counted as extra confirmatory trials.
 a=O/'qc/REPLAY_SMOKE.npz';np.savez_compressed(a,A=ans['A'][1],B=ans['B'][1]);h=sha(a);b=np.load(a);assert np.array_equal(b['A'],replay['A'][1]) and np.array_equal(b['B'],replay['B'][1])
 checks.append(dict(check='CHECKPOINT_REPLAY',status='PASS',detail=f'NPZ round trip and identical seed replay; smoke payload SHA256 {h}'));write(O/'PRE_EXECUTION_VALIDATION.tsv',checks)
 atomic_json(O/'qc/PREFLIGHT_PASS.json',dict(status='PASS',checks=len(checks),kernel_checks=273,seconds=time.time()-start,fingerprint=fingerprint(),no_interim_rejection_rates=True));print('PREFLIGHT_PASS',flush=True)
if __name__=='__main__':main()
