from core import *
FIELDS=['cancer','repeat','fold','representation','support','gene_id','historical_S','n_train','n_test_observed','M0_eligible','M1_eligible','reason','train_mean_y','train_variance','condition','kernel_branch','train_case_bits','test_observed_case_bits']
METRICS=['delta_r2','r2_M0','r2_M1','delta_mse','delta_rmse','delta_mae','relative_error_reduction','standardized_loss_increment']
def batch(c,rep,limit=None,preflight=False):
 start=time.monotonic();mpath=O/'matrices'/f'{c}.npz';fpath=O/'config'/f'{c}_FOLDS.npy';assert sha(mpath)==json.loads(mpath.with_suffix('.json').read_text())['sha256'];assert sha(fpath)==json.loads((O/'config/SPLIT_FREEZE.json').read_text())['folds'][c];d=np.load(mpath);genes=d['gene_ids'];Y=d['Y'];ng=len(genes) if limit is None else limit;n=Y.shape[1];folds=np.load(O/'config'/f'{c}_FOLDS.npy')[rep];S=membership()
 stem=f'{c}_R{rep:02d}';target=O/('qc' if preflight else 'results');predtarget=O/('qc' if preflight else 'predictions');done=target/f'{stem}.json';fp=fingerprint()
 if done.exists() and not preflight:
  rec=json.loads(done.read_text());assert rec['fingerprint']==fp
  for p,h in rec['outputs'].items():assert sha(Path(p))==h
  print('CHECKPOINT',stem,flush=True);return
 raw=[d['A'],d['B']];masks=[d['A_mask'],d['B_mask']];cm=d['AB_mask'];trains={};elig=[]
 # axis support(native/common), representation(A/B), model(M0/M1), gene, case.
 preds=np.full((2,2,2,ng,n),np.nan);base=np.full((2,2,ng,n),np.nan);variance=base.copy();eligiblefold=np.zeros((2,2,ng),int)
 fit_start=time.monotonic()
 for fold in range(5):
  train=folds!=fold;test=~train
  for gi in range(ng):
   cache={};fits={};indices={};records={}
   for support in range(2):
    for ti,t in enumerate('AB'):
     mask=masks[ti][gi] if support==0 else cm[gi];tr=train&mask;te=test&mask;key=(ti,bits(tr));ix=np.flatnonzero(te)
     if key not in cache:cache[key]=fit(raw[ti][gi,tr],Y[gi,tr])
     f=cache[key];fits[support,ti]=f;indices[support,ti]=ix
     records[support,ti]=dict(cancer=c,repeat=rep,fold=fold,representation=t,support=['native','common'][support],gene_id=genes[gi],historical_S=int(genes[gi] in S),n_train=f['n_train'],n_test_observed=len(ix),M0_eligible=int(f['M0']),M1_eligible=int(f['M1']),reason=f['reason'],train_mean_y=f['mean_y'],train_variance=f['variance'],condition=f['condition'],kernel_branch=f['branch'],train_case_bits=bits(tr),test_observed_case_bits=bits(te))
   # Paired A/B common support requires both models fit in both representations.
   commonok=all(fits[1,ti]['M1'] for ti in range(2))
   for support in range(2):
    for ti in range(2):
     f=fits[support,ti];ix=indices[support,ti];r=records[support,ti]
     if f['M1'] and (support==0 or commonok):
      eligiblefold[support,ti,gi]+=1
      if len(ix):
       try:
        p0,p1=predict(f,raw[ti][gi,ix]);preds[support,ti,0,gi,ix]=p0;preds[support,ti,1,gi,ix]=p1;base[support,ti,gi,ix]=f['mean_y'];variance[support,ti,gi,ix]=f['variance']
       except (ValueError,np.linalg.LinAlgError) as ex:r['reason']='PREDICTION_FAILURE:'+str(ex)
     elif support==1 and f['M1']:r['reason']='COMMON_AB_PARTNER_INELIGIBLE'
     elig.append(r)
 fit_seconds=time.monotonic()-fit_start
 # Store native arrays and only changed shared-support genes. Identical arrays reuse native by exact equality including NaNs.
 changed=np.array([i for i in range(ng) if not np.array_equal(preds[0,:,:,i],preds[1,:,:,i],equal_nan=True)],int)
 pp=predtarget/f'{stem}.npz';np.savez_compressed(pp,native_predictions=preds[0],common_override_gene_indices=changed,common_override_predictions=preds[1,:,:,changed].transpose(1,2,0,3) if len(changed) else np.empty((2,2,0,n)),native_training_mean=base[0],native_training_variance=variance[0],common_override_training_mean=base[1,:,changed].transpose(1,0,2) if len(changed) else np.empty((2,0,n)),common_override_training_variance=variance[1,:,changed].transpose(1,0,2) if len(changed) else np.empty((2,0,n)),eligible_folds=eligiblefold)
 ep=target/f'{stem}_eligibility.tsv.gz';write(ep,elig);write(target/f'{stem}_failures.tsv.gz',[r for r in elig if r['reason']!='OK'])
 rows=[]
 for su,support in enumerate(['native','common']):
  for ti,t in enumerate('AB'):
   for gi in range(ng):
    ok=np.isfinite(preds[su,ti,0,gi])&np.isfinite(preds[su,ti,1,gi]);nv=int(ok.sum());avail=int((masks[ti][gi] if su==0 else cm[gi]).sum());r=dict(cancer=c,representation=t,support=support,repeat=rep,gene_id=genes[gi],historical_S=int(genes[gi] in S),n_test=nv,n_available=avail,n_framework=n,eligible_folds=int(eligiblefold[su,ti,gi]))
    if nv:
     y=Y[gi,ok];e0=y-preds[su,ti,0,gi,ok];e1=y-preds[su,ti,1,gi,ok];s0=float(e0@e0);s1=float(e1@e1);a0=float(abs(e0).sum());a1=float(abs(e1).sum());den=float(np.sum((y-base[su,ti,gi,ok])**2));st=float(np.sum((e0*e0-e1*e1)/variance[su,ti,gi,ok]));r.update(sse0=s0,sse1=s1,sae0=a0,sae1=a1,baseline_sse=den,standardized_loss_sum=st,delta_r2=(s0-s1)/den if den>0 else np.nan,r2_M0=1-s0/den if den>0 else np.nan,r2_M1=1-s1/den if den>0 else np.nan,delta_mse=(s0-s1)/nv,delta_rmse=np.sqrt(s0/nv)-np.sqrt(s1/nv),delta_mae=(a0-a1)/nv,relative_error_reduction=(s0-s1)/s0 if s0>0 else np.nan,standardized_loss_increment=st/nv,status='OK' if den>0 else 'ZERO_TEST_BASELINE_DENOMINATOR')
    else:r.update({k:np.nan for k in METRICS+['sse0','sse1','sae0','sae1','baseline_sse','standardized_loss_sum']});r['status']='NO_PAIRED_TEST_PREDICTIONS'
    rows.append(r)
 gp=target/f'{stem}_genes.tsv.gz';write(gp,rows)
 rec=dict(cancer=c,repeat=rep,candidate_genes=ng,fingerprint=fp,input_matrix_sha256=sha(mpath),fold_sha256=sha(fpath),seconds=time.monotonic()-start,fit_seconds=fit_seconds,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,changed_common_genes=len(changed),outputs={str(p):sha(p) for p in [pp,ep,gp,target/f'{stem}_failures.tsv.gz']});atomic(done,rec);print('DONE',stem,round(rec['seconds'],2),'seconds',flush=True)
 return rec
if __name__=='__main__':
 assert (O/'qc/PREFLIGHT_PASS.json').exists();start=time.monotonic();budget=json.loads((O/'config/FROZEN_CV_CONFIG.json').read_text())['compute_budget_seconds']
 for c in C:
  for rep in range(10):
   if time.monotonic()-start>budget:atomic(O/'qc/RESOURCE_STOP.json',dict(seconds=time.monotonic()-start));sys.exit(2)
   batch(c,rep)
 atomic(O/'qc/FULL_RUN_COMPLETE.json',dict(batches=100,seconds=time.monotonic()-start))
