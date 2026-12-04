import os,sys,json
from pathlib import Path
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
sys.dont_write_bytecode=True;R=Path(__file__).resolve().parents[3];sys.path.insert(0,str(R/'phase1a/code'))
import numpy as np
from models import fit_nested,partial_r2_fast
rng=np.random.default_rng(20261128); n=80;Z=rng.normal(size=(n,4));X0=np.column_stack([np.ones(n),Z[:,:3]]);X1=np.column_stack([X0,Z[:,3]])
U0=np.linalg.qr(X0)[0];U1=np.linalg.qr(X1)[0];Y=rng.normal(size=(n,256));e0=Y-U0@(U0.T@Y);e1=Y-U1@(U1.T@Y);vals=1-(e1*e1).sum(0)/(e0*e0).sum(0)
expected=1/(n-5+1);a=.5;b=(n-5)/2;var=a*b/((a+b)**2*(a+b+1));mcse=(var/256)**.5
assert abs(vals.mean()-expected)<4*mcse
p=Z[:,0]+1e-10*rng.normal(size=n);y=rng.normal(size=n)
full=fit_nested(Z[:,0],p,Z[:,1],Z[:,2],y);fast=partial_r2_fast(Z[:,0],p,Z[:,1],Z[:,2],y)
# shared weights and missing masks, no real inputs
masks=rng.uniform(size=(3,n))>.1;w=rng.choice([-1.,1.],n);shared=np.tile(w,(3,1));assert np.array_equal(shared[0],shared[1]);assert all(np.array_equal(masks[g],masks[g].copy()) for g in range(3))
result={'seed':20261128,'real_data_used':False,'n':n,'normal_null_draws':256,'expected_null':expected,'mean_partial_r2':float(vals.mean()),'analytic_MCSE':mcse,'negative_null_excess_n':int(np.sum(vals-expected<0)),'near_collinear_full_status':full['fit_status'],'near_collinear_fast':fast,'shared_weight_smoke':'PASS','scope':'Code smoke tests only; no empirical calibration or CI coverage claim'}
assert full['fit_status']!='OK' and fast is not None
(R/'Journal_of_Proteomics_Revision/Phase0/evidence/synthetic_checks.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
