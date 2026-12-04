import os,sys
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
sys.dont_write_bytecode=True
from pathlib import Path
import csv,json,hashlib,time,resource
import numpy as np
from scipy import linalg,stats
import mpmath as mp
O=Path(__file__).resolve().parents[1];R=O.parents[1];P=O.parent/'Phase1B0';A=O.parent/'Phase1A_R'
def read(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,rows):
 if not rows:rows=[dict(status='NO_RECORDS')]
 with p.open('w',newline='') as f:
  w=csv.DictWriter(f,list(dict.fromkeys(k for x in rows for k in x)),delimiter='\t',restval='NA');w.writeheader();w.writerows({k:'NA' if v is None or isinstance(v,(float,np.floating)) and not np.isfinite(v) else v for k,v in x.items()} for x in rows)
def old_engine():
 import importlib.util
 spec=importlib.util.spec_from_file_location('historical_b0_engine',P/'code/engine.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);return mod
EPS=np.finfo(float).eps
def standardize(raw):
 sd=raw.std(0);threshold=1e-8*np.maximum(1,np.max(abs(raw),axis=0))
 if np.any(sd<=threshold):raise ValueError('HISTORICAL_SD_THRESHOLD')
 return np.column_stack([np.ones(len(raw)),(raw-raw.mean(0))/sd])
def region(X):
 s=np.linalg.svd(X,compute_uv=False);n,p=X.shape;tau=max(n,p)*EPS*s[0];condition=s[0]/s[-1];gamma=64*max(n,p)*EPS/(1-64*max(n,p)*EPS);indicator=gamma*condition
 label='NEAR_RANK_THRESHOLD' if s[-1]<=10*tau else 'HIGH_ILL_CONDITIONING' if indicator>1e-8 else 'MODERATE_ILL_CONDITIONING' if indicator>1e-10 else 'REGULAR'
 return dict(singular_values=s,condition=condition,rank=int(sum(s>tau)),rank_tolerance=tau,rank_margin=s[-1]/tau,roundoff_indicator=indicator,region=label)
def double_projection(X,y):
 # Common M0 pivoted Householder basis; twice-reorthogonalized added column.
 Q=linalg.qr(X[:,[0,1,3,4]],mode='economic',pivoting=True)[0];p=X[:,2];rp=p-Q@(Q.T@p);rp-=Q@(Q.T@rp);v=rp/np.linalg.norm(rp);r0=y-Q@(Q.T@y);r0-=Q@(Q.T@r0);cross=float(v@r0);r1=r0-v*cross;rss0=float(r0@r0);rss1=float(r1@r1)
 return dict(rss0=rss0,rss1=rss1,partial=cross*cross/rss0,r0=r0,r1=r1,p_rss=float(rp@rp),Q=Q,v=v,h=np.sum(Q*Q,axis=1))
def mp_projection(X,y,dps=100,normal_equations=False):
 with mp.workdps(dps):
  M=mp.matrix([[mp.mpf(float(x)) for x in row] for row in X]);yy=mp.matrix([mp.mpf(float(x)) for x in y]);M0=M[:,[0,1,3,4]] if False else mp.matrix([[M[i,j] for j in [0,1,3,4]] for i in range(M.rows)])
  def orth(B):
   cols=[]
   for j in range(B.cols):
    v=B[:,j]
    for repeat in range(2):
     for q in cols:v-=q*mp.fdot(q,v)
    cols.append(v/mp.sqrt(mp.fdot(v,v)))
   return cols
  if normal_equations:
   b0=mp.lu_solve(M0.T*M0,M0.T*yy);b1=mp.lu_solve(M.T*M,M.T*yy);e0=yy-M0*b0;e1=yy-M*b1;pr=None
  else:
   Q=orth(M0);e0=yy.copy();pr=M[:,2].copy()
   for repeat in range(2):
    for q in Q:e0-=q*mp.fdot(q,e0);pr-=q*mp.fdot(q,pr)
   v=pr/mp.sqrt(mp.fdot(pr,pr));e1=e0-v*mp.fdot(v,e0)
  s0=mp.fdot(e0,e0);s1=mp.fdot(e1,e1);partial=(s0-s1)/s0
  return dict(rss0=s0,rss1=s1,partial=partial,r0=[mp.nstr(v,dps) for v in e0],r1=[mp.nstr(v,dps) for v in e1],p_rss=mp.fdot(pr,pr) if pr is not None else mp.nan)
