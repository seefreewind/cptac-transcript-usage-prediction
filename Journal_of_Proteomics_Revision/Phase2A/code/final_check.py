from core import *
import pandas as pd
checks=[];rng=np.random.default_rng(712849301);nmetric=0;S=membership();assert S<=set(candidates());fps=set()
for c in C:
 d=dict(np.load(O/'matrices'/f'{c}.npz'));ng=len(d['gene_ids']);n=d['Y'].shape[1];sample=rng.choice(ng,size=20,replace=False)
 for rep in range(10):
  stem=f'{c}_R{rep:02d}';r=json.loads((O/'results'/f'{stem}.json').read_text());fps.add(r['fingerprint']);assert r['input_matrix_sha256']==sha(O/'matrices'/f'{c}.npz');assert r['fold_sha256']==sha(O/'config'/f'{c}_FOLDS.npy')
  z=np.load(O/'predictions'/f'{stem}.npz');pp=z['native_predictions'];cc=pp.copy();mm=z['native_training_mean'];cm=mm.copy();vv=z['native_training_variance'];cv=vv.copy();idx=z['common_override_gene_indices'];cc[:,:,idx]=z['common_override_predictions'];cm[:,idx]=z['common_override_training_mean'];cv[:,idx]=z['common_override_training_variance'];a=pd.read_csv(O/'results'/f'{stem}_genes.tsv.gz',sep='\t');assert len(a)==ng*4
  a=a.set_index(['support','representation','gene_id']);assert a.index.is_unique
  for su,p,m,v in [('native',pp,mm,vv),('common',cc,cm,cv)]:
   for ti,t in enumerate('AB'):
    ok=np.isfinite(p[ti,0]);mask=d[t+'_mask'] if su=='native' else d['AB_mask'];assert np.all(~ok|mask);assert np.array_equal(ok,np.isfinite(p[ti,1]))
    for gi in sample:
     obs=ok[gi];row=a.loc[(su,t,d['gene_ids'][gi])];assert int(row.n_test)==obs.sum()
     if obs.any():
      y=d['Y'][gi,obs];e0=y-p[ti,0,gi,obs];e1=y-p[ti,1,gi,obs];s0=e0@e0;s1=e1@e1;den=np.sum((y-m[ti,gi,obs])**2);st=np.mean((e0*e0-e1*e1)/v[ti,gi,obs]);
      for k,x in [('sse0',s0),('sse1',s1),('baseline_sse',den),('standardized_loss_increment',st),('delta_r2',(s0-s1)/den if den>0 else np.nan)]:assert np.isclose(float(row[k]),x,rtol=1e-10,atol=1e-10,equal_nan=True),(stem,su,t,gi,k,row[k],x)
      nmetric+=1
  checks.append(dict(batch=stem,status='PASS',gene_repeat_rows=len(a),input_observability=True,paired_masks=True,storage_reconstruction=True,fingerprint=r['fingerprint']))
assert len(fps)==1 and next(iter(fps))==fingerprint();write(O/'qc/FINAL_BATCH_VALIDATION.tsv',checks);atomic(O/'qc/FINAL_DELIVERABLE_VALIDATION.json',dict(status='PASS',batches=100,gene_repeat_rows=10795*4*100,expected_training_eligibility_rows=10795*4*5*100,sampled_valid_gene_representation_support_metrics=nmetric,random_audit_seed=712849301,unique_production_fingerprints=len(fps),unchanged_production_code_fingerprint=fingerprint(),historical_S_membership_preserved=True));print('FINAL_VALIDATION_PASS',nmetric)
