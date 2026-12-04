from core import *
from run import batch
checks=[]
def check(name,ok,detail):
 checks.append(dict(check=name,status='PASS' if ok else 'FAIL',detail=str(detail)));assert ok,(name,detail)
rng=np.random.default_rng(922761103);raw=rng.normal(size=(100,4));raw[:,1]=.5+.12*raw[:,1];y=1+raw@np.array([.3,.8,-.2,.15])+rng.normal(size=100)
f=fit(raw[:80],y[:80]);check('SYNTHETIC_FIT',f['M1'],f['reason']);p0,p1=predict(f,raw[80:]);X=np.column_stack([np.ones(80),raw[:80]]);XT=np.column_stack([np.ones(20),raw[80:]]);b1=np.linalg.lstsq(X,y[:80],rcond=None)[0];b0=np.linalg.lstsq(X[:,[0,1,3,4]],y[:80],rcond=None)[0]
check('INDEPENDENT_LSTSQ_TEST_PREDICTIONS',np.max(abs(p1-XT@b1))<1e-10 and np.max(abs(p0-XT[:,[0,1,3,4]]@b0))<1e-10,np.max(abs(p1-XT@b1)))
y2=y.copy();y2[80:]=1e12;f2=fit(raw[:80],y2[:80]);check('TEST_OUTCOME_PERTURBATION',np.array_equal(f['b1'],f2['b1']) and np.array_equal(predict(f2,raw[80:])[1],p1),'training fit and predictions unchanged');check('TRAIN_ONLY_MEAN_SD',np.array_equal(f['mean'],raw[:80].mean(0)) and np.array_equal(f['sd'],raw[:80].std(0)),'exact')
check('N_LT50_REJECTED',not fit(raw[:49],y[:49])['M1'],'49');check('ZERO_TRAIN_Y_REJECTED',fit(raw[:80],np.ones(80))['reason']=='ZERO_TRAIN_OUTCOME_VARIANCE','constantY');bad=raw.copy();bad[:,1]=.4;check('CONSTANT_P_REJECTED',not fit(bad[:80],y[:80])['M1'],'constantP')
# Numerically difficult synthetic design must use MP100 and agree with independent 100-digit least squares.
bad=raw.copy();bad[:,1]=.5+.05*bad[:,0]+1e-7*rng.normal(size=100);fm=fit(bad[:80],y[:80]);check('MP100_BRANCH',fm['M1'] and fm['branch']=='MP100_GEOMETRY',fm['reason']);pp=predict(fm,bad[80:])[1]
with mp.workdps(100):
 XX=mp.matrix(np.column_stack([np.ones(80),bad[:80]]).tolist());bb=mp.qr_solve(XX,mp.matrix(y[:80].tolist()))[0];pref=np.array([float(v) for v in mp.matrix(np.column_stack([np.ones(20),bad[80:]]).tolist())*bb])
check('MP100_PREDICTION_AGREEMENT',np.max(abs(pp-pref))<1e-6,np.max(abs(pp-pref)))
for ci,c in enumerate(C):
 d=dict(np.load(O/'matrices'/f'{c}.npz'));folds=np.load(O/'config'/f'{c}_FOLDS.npy');check('SPLITS_'+c,folds.shape==(10,d['Y'].shape[1]) and len(set(d['case_ids']))==len(d['case_ids']),'unique cases, ten repeats')
 for rep in range(10):
  order=np.random.default_rng(np.random.SeedSequence([20261128,ci,rep])).permutation(len(d['case_ids']));expected=np.empty(len(order),int)
  for k,ix in enumerate(np.array_split(order,5)):expected[ix]=k
  assert np.array_equal(folds[rep],expected)
 # Blind-to-test check on a bounded real training design, no model selection by test performance.
 tested=0
 for gi in range(min(100,len(d['gene_ids']))):
  tr=(folds[0]!=0)&d['A_mask'][gi];te=(folds[0]==0)&d['A_mask'][gi];ff=fit(d['A'][gi,tr],d['Y'][gi,tr])
  if ff['M1'] and te.any():
   rr=d['A'][gi,tr];xx=np.column_stack([np.ones(len(rr)),rr]);xt=np.column_stack([np.ones(te.sum()),d['A'][gi,te]]);bb=np.linalg.lstsq(xx,d['Y'][gi,tr],rcond=None)[0];got=predict(ff,d['A'][gi,te])[1];assert np.max(abs(got-xt@bb))<1e-7*max(1,np.max(abs(got)));tested+=1
 check('REAL_TRAIN_TEST_REFERENCE_'+c,tested>0,tested)
r=batch('BRCA',0,limit=50,preflight=True)
# Decode prediction override storage and reconstruct every valid entry independently.
d=np.load(O/'qc/BRCA_R00.npz');check('SHARD_NATIVE_SHAPE',d['native_predictions'].shape==(2,2,50,121),d['native_predictions'].shape)
for i,gi in enumerate(d['common_override_gene_indices']):assert d['common_override_predictions'][:,:,i].shape==(2,2,121)
# The ratio-of-sums baseline is identity matched to model-specific R2.
rows=read(O/'qc/BRCA_R00_genes.tsv.gz');valid=[r for r in rows if r['status']=='OK'];check('R2_IDENTITY',all(abs(float(r['delta_r2'])-(float(r['r2_M1'])-float(r['r2_M0'])))<1e-10 for r in valid),len(valid));check('COMMON_SUPPORT_SCORED_IDENTICALLY',all(a['n_test']==b['n_test'] and a['baseline_sse']==b['baseline_sse'] for a,b in zip([r for r in rows if r['support']=='common' and r['representation']=='A'],[r for r in rows if r['support']=='common' and r['representation']=='B'])),'paired cases and baseline')
write(O/'qc/PREFLIGHT_CHECKS.tsv',checks);small=r;r=batch('BRCA',1,limit=500,preflight=True);estimate=(r['fit_seconds']*10795/500 + max(0,r['seconds']-r['fit_seconds'])*4)*100
atomic(O/'qc/PREFLIGHT_PASS.json',dict(status='PASS',checks=len(checks),limited_workflow_seconds=r['seconds'],projected_full_seconds=estimate,fingerprint=fingerprint(),seed=922761103,full_budget_seconds=14400))
print('PREFLIGHT_PASS',len(checks),'estimated_full_seconds',estimate,flush=True)
