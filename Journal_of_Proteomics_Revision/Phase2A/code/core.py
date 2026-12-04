import os,sys
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
sys.dont_write_bytecode=True
from pathlib import Path
import csv,gzip,json,hashlib,time,resource,contextlib
import numpy as np
from scipy import linalg,stats
import mpmath as mp
O=Path(__file__).resolve().parents[1];J=O.parent;R=J.parent;PREV=J/'Phase1B0_C';K=J/'Phase1B0_R'
sys.path.insert(0,str(K/'code'));from kernel import Geometry
from base import mp_projection
sys.path.insert(0,str(R/'phase1a/code'));import common;import run_phase1a as historical
C=common.CANCERS;EPS=np.finfo(float).eps
def read(p):
 with (gzip.open(p,'rt') if str(p).endswith('.gz') else p.open()) as f:return list(csv.DictReader(f,delimiter=',' if p.suffix=='.csv' else '\t'))
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
 return h.hexdigest()
def write(p,rows):
 if not rows:rows=[{'status':'NO_RECORDS'}]
 with (gzip.open(p,'wt',newline='',compresslevel=1) if str(p).endswith('.gz') else p.open('w',newline='')) as f:
  w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)),delimiter='\t');w.writeheader();w.writerows({k:('NA' if v is None or isinstance(v,(float,np.floating)) and not np.isfinite(v) else v) for k,v in r.items()} for r in rows)
def atomic(p,x):
 t=p.with_suffix('.tmp');t.write_text(json.dumps(x,indent=2));t.replace(p)
def candidates():
 rows=read(R/'phase1a/manifests/frozen_principal_transcripts.csv');g=[r['gene_id'] for r in rows if r['in_candidate_universe']=='1'];assert len(g)==len(set(g))==10795;return g
def membership():return {r['gene_id'] for r in read(J/'Phase1A_R/S2_DS3116_MEMBERSHIP.tsv')}
def bits(mask):return np.packbits(mask,bitorder='little').tobytes().hex()
def fit(raw,y):
 n=len(y);z=dict(M0=False,M1=False,n_train=n,reason='TRAIN_N_LT50',variance=np.nan,mean_y=np.nan,condition=np.nan,branch='NONE')
 if n<50:return z
 z['mean_y']=float(y.mean());z['variance']=float(y.var())
 if z['variance']<=0:z['reason']='ZERO_TRAIN_OUTCOME_VARIANCE';return z
 sd=raw.std(0);mean=raw.mean(0);threshold=1e-8*np.maximum(1,np.max(abs(raw),axis=0))
 if np.any(sd[[0,2,3]]<=threshold[[0,2,3]]):z['reason']='M0_SD_THRESHOLD';return z
 X0=np.column_stack([np.ones(n),(raw[:,[0,2,3]]-mean[[0,2,3]])/sd[[0,2,3]]]);s=np.linalg.svd(X0,compute_uv=False)
 if sum(s>max(X0.shape)*EPS*s[0])!=4:z['reason']='M0_RANK';return z
 z['M0']=True
 if sd[1]<=threshold[1]:z['reason']='M1_P_SD_THRESHOLD';return z
 X=np.column_stack([np.ones(n),(raw-mean)/sd])
 try:
  g=Geometry(X);p=raw[:,1];rp=p-g.Q@(g.Q.T@p);rp-=g.Q@(g.Q.T@rp)
  if (float(mp_projection(X,p,100)['rss0']) if g.branch=='MP100_GEOMETRY' else float(rp@rp))<=1e-18*max(1,p@p):raise ValueError('RAW_P_RESIDUAL_THRESHOLD')
  part,f0,e=g.project(y);qTy=g.Q.T@y;cross=float(g.v@e);pstd=X[:,2];pr=pstd-g.Q@(g.Q.T@pstd);pr-=g.Q@(g.Q.T@pr);norm=float(np.linalg.norm(pr));X0=X[:,[0,1,3,4]]
  if g.branch=='MP100_GEOMETRY':
   with mp.workdps(100):
    M=mp.matrix(X.tolist());M0=mp.matrix(X0.tolist());yy=mp.matrix(y.tolist());b0=mp.qr_solve(M0,yy)[0];b1=mp.qr_solve(M,yy)[0]
    train0=np.array([float(v) for v in M0*b0]);train1=np.array([float(v) for v in M*b1])
   z.update(mp_b0=b0,mp_b1=b1)
  else:
   RR=g.Q.T@X0;b0=linalg.solve(RR,qTy,check_finite=False);a=linalg.solve(RR,g.Q.T@pstd,check_finite=False);gamma=cross/norm;b1=np.zeros(5);b1[[0,1,3,4]]=b0-gamma*a;b1[2]=gamma;z.update(b0=b0,b1=b1);train0=X0@b0;train1=X@b1
  if np.max(abs(train0-f0))>1e-8*max(1,np.max(abs(y))) or abs(float(np.sum((y-train1)**2))/float(e@e)-(1-float(part)))>1e-8:raise ValueError('TRAIN_PREDICTION_PROJECTION_DISAGREEMENT')
  z.update(M1=True,reason='OK',mean=mean,sd=sd,condition=g.info['condition'],branch=g.branch,train_partial=float(part))
 except (ValueError,np.linalg.LinAlgError,ZeroDivisionError) as ex:z['reason']=str(ex)
 return z
def predict(f,raw):
 X=np.column_stack([np.ones(len(raw)),(raw-f['mean'])/f['sd']]);X0=X[:,[0,1,3,4]]
 if f['branch']=='MP100_GEOMETRY':
  with mp.workdps(100):p0=np.array([float(v) for v in mp.matrix(X0.tolist())*f['mp_b0']]);p1=np.array([float(v) for v in mp.matrix(X.tolist())*f['mp_b1']])
 else:p0=X0@f['b0'];p1=X@f['b1']
 if not np.isfinite(p0).all() or not np.isfinite(p1).all():raise ValueError('NONFINITE_TEST_PREDICTION')
 return p0,p1
def fingerprint():
 paths=[O/'code/core.py',O/'code/run.py',O/'config/FROZEN_CV_CONFIG.json',O/'config/SPLIT_FREEZE.json',O/'config/MATRIX_MANIFEST.tsv',K/'code/kernel.py',K/'code/base.py',K/'code/adjudicate.py',R/'phase1a/code/common.py',R/'phase1a/code/run_phase1a.py',R/'phase1a/manifests/frozen_principal_transcripts.csv']
 return hashlib.sha256(json.dumps({str(p):sha(p) for p in paths},sort_keys=True).encode()).hexdigest()
