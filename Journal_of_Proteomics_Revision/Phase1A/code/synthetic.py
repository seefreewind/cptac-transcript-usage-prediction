import os,sys
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
sys.dont_write_bytecode=True
from pathlib import Path
O=Path(__file__).resolve().parents[1];R=O.parents[1];sys.path.insert(0,str(R/'phase1a/code'))
import models,numpy as np,csv,json
from numerics import deletion_batch
rng=np.random.default_rng(20261128);z=rng.normal(size=(80,4));noise=rng.normal(size=80);records=[]
for name in ['normal_null','nonzero_coefficient','collinear','zero_residual_P','shared_residuals','different_masks','single_high_influence','refit_failure','near_collinear']:
 a=[z[:,i].copy() for i in range(4)]+[.4*z[:,0]+noise]
 if name=='nonzero_coefficient':a[4]+=2*a[1]
 if name in ['collinear','zero_residual_P']:a[1]=a[0].copy()
 if name=='near_collinear':a[1]=a[0]+1e-10*rng.normal(size=80)
 if name=='shared_residuals':a[4]=.4*z[:,0]+.8*noise+.2*rng.normal(size=80)
 if name=='different_masks':a=[x[np.arange(80)%7!=0] for x in a]
 if name=='single_high_influence':a[4][0]+=100
 if name=='refit_failure':a[1][:]=.5;a[1][0]=.6
 with np.errstate(divide='ignore',invalid='ignore'):b=deletion_batch(a)
 diffs=[];legacydiff=[];match=True
 for i in range(len(a[0])):
  args=[np.delete(x,i) for x in a];f=models.fit_nested(*args);v=models.partial_r2_fast(*args)
  match &= (f['fit_status']=='OK')==np.isfinite(b['full'][i])
  if f['fit_status']=='OK':diffs.append(abs(f['partial_r2']-b['full'][i]))
  if v is not None:legacydiff.append(abs(v-b['legacy'][i]))
 assert match and max(diffs or [0])<1e-8 and max(legacydiff or [0])<1e-8,name
 records.append(dict(test=name,n=len(a[0]),n_full_failures=int(np.sum(~np.isfinite(b['full']))),max_full_difference=max(diffs or [0]),max_legacy_difference=max(legacydiff or [0]),status='PASS'))
with (O/'qc/JACKKNIFE_NUMERICAL_VALIDATION.tsv').open('w') as f:
 w=csv.DictWriter(f,records[0].keys(),delimiter='\t');w.writeheader();w.writerows(records)
(O/'reports/SYNTHETIC_UNIT_TEST_REPORT.md').write_text('# Synthetic numerical tests\n\nNine scenarios pass batched deletion versus historical full and fast implementations within 1e-8. Seed20261128. Normal null, known nonzero coefficient, collinearity, residual-P zero, shared residual factor, differing masks, influential case and deletion failure tested. Near-collinear qualification difference retained. These are implementation checks, not coverage calibration.\n\n'+json.dumps(records,indent=2))
print('Synthetic nine scenarios PASS')
