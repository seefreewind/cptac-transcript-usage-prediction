import os,sys
for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[name]='1'
sys.dont_write_bytecode=True
from pathlib import Path
import csv,json,hashlib,time,resource,importlib.util,traceback
import numpy as np
from scipy import stats
O=Path(__file__).resolve().parents[1];J=O.parent;OLD=J/'Phase1B0';PREV=J/'Phase1B0_R';AR=J/'Phase1A_R'
sys.path.insert(0,str(PREV/'code'))
import kernel as frozen_kernel
import base as frozen_base
from kernel import Geometry,validate_raw
import mpmath as mp
CFG=json.loads((PREV/'config/FROZEN_CONFIRMATORY_DESIGN.json').read_text())
def read(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,rows):
 if not rows:rows=[{'status':'NO_RECORDS'}]
 fields=list(dict.fromkeys(k for r in rows for k in r))
 with p.open('w',newline='') as f:
  w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader()
  w.writerows({k:('NA' if v is None or isinstance(v,(float,np.floating)) and not np.isfinite(v) else v) for k,v in r.items()} for r in rows)
def atomic_json(p,data):
 tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(data,indent=2));tmp.replace(p)
def deny_outcomes(event,args):
 if event=='open' and isinstance(args[0],(str,bytes)) and 'proteomics_gene_abundance' in str(args[0]):raise PermissionError('REAL_PROTEIN_OUTCOME_ACCESS_PROHIBITED')
sys.addaudithook(deny_outcomes)
def rng(*key):return np.random.default_rng(np.random.SeedSequence([CFG['new_master_seed'],*key]))
def load_engine():
 spec=importlib.util.spec_from_file_location('frozen_b0_dgp',OLD/'code/engine.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);m.rng=rng
 original=m.design
 def capture(lg,p,pu,cn,mask):
  d=original(lg,p,pu,cn,mask);d['raw_predictors']=np.stack([lg,p,pu,cn],axis=-1);return d
 m.design=capture
 return m
def scenario(index):
 m=load_engine();name=CFG['scenarios'][index];s=m.scenario(name,index,12);s['index']=index
 if name=='E_real_masks':_,cases,gids=m.historical_masks('OV',12)
 else:cases=[f'SYNTHETIC_CASE_{i:03d}' for i in range(s['N'])];gids=[f'SYNTHETIC_GENE_{i:02d}' for i in range(12)]
 s['case_ids']=cases;s['panel_ids']=gids;s['geometries']={};s['indices']={}
 for t in 'AB':
  d=s['ds'][t];gg=[];ii=[]
  for k in range(12):
   ids=np.flatnonzero(d['mask'][k]);g=Geometry(d['X'][k,ids]);p=d['raw_predictors'][k,ids,1];rp=p-g.Q@(g.Q.T@p);rp-=g.Q@(g.Q.T@rp)
   if float(rp@rp)<=1e-18*max(1,float(p@p)):raise ValueError('ORIGINAL_RAW_P_RESIDUAL_THRESHOLD')
   gg.append(g);ii.append(ids)
  s['geometries'][t]=gg;s['indices'][t]=ii
 return m,s
def weights(index,outer,n):return np.where(rng(1102,index,outer).random((CFG['B_inner'],n))<.5,-1.,1.)
def evaluate(Y,s,W):
 out={};B=CFG['B_inner']
 for t in 'AB':
  bs=np.zeros(B);observed=0.;n_inner=0
  for k,g in enumerate(s['geometries'][t]):
   ids=s['indices'][t][k];part,f,e=g.project(Y[k,ids]);observed+=float(part)/12.;adjusted=e/np.sqrt(1-g.h)
   for b in range(0,B,25):
    yy=f[None,:]+adjusted[None,:]*W[b:b+25,ids];v,_,_=g.project(yy);bs[b:b+len(v)]+=v/12.;n_inner+=len(v)
  assert n_inner==12*B
  out[t]=(observed,bs)
 return out
def fingerprint():
 paths=[O/'code/context.py',O/'code/preflight.py',O/'code/run.py',O/'config/EXECUTION_CONTRACT.json',PREV/'code/kernel.py',PREV/'code/base.py',PREV/'code/adjudicate.py',OLD/'code/engine.py',PREV/'config/FROZEN_CONFIRMATORY_DESIGN.json',AR/'S2_DS3116_MEMBERSHIP.tsv',AR/'results/AB_CASE_SUPPORT.tsv']
 return hashlib.sha256(json.dumps({str(p):sha(p) for p in paths},sort_keys=True).encode()).hexdigest()
def wilson(k,n,alpha=.05):
 z=stats.norm.ppf(1-alpha/2);p=k/n;d=1+z*z/n;middle=(p+z*z/(2*n))/d;half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d;return float(middle-half),float(middle+half)
