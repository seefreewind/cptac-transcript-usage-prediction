import os,sys
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:os.environ[k]='1'
sys.dont_write_bytecode=True
from pathlib import Path
import csv,gzip,json,hashlib,time
import numpy as np
import pandas as pd
from scipy import linalg,stats
O=Path(__file__).resolve().parents[1];P=O.parent/'Phase2A';ROOT=O.parent.parent
C=['BRCA','CCRCC','COAD','GBM','HNSCC','LSCC','LUAD','OV','PDAC','UCEC'];EPS=np.finfo(float).eps
S=set(pd.read_csv(O.parent/'Phase1A_R/S2_DS3116_MEMBERSHIP.tsv',sep='\t').gene_id)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
 return h.hexdigest()
def read(p):
 with (gzip.open(p,'rt') if str(p).endswith('.gz') else p.open()) as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,r):
 if isinstance(r,pd.DataFrame):r.to_csv(p,sep='\t',index=False,na_rep='NA',compression={'method':'gzip','compresslevel':1} if str(p).endswith('.gz') else None);return
 if not r:r=[dict(status='NO_RECORDS')]
 with (gzip.open(p,'wt',compresslevel=1,newline='') if str(p).endswith('.gz') else p.open('w',newline='')) as f:
  w=csv.DictWriter(f,list(dict.fromkeys(k for x in r for k in x)),delimiter='\t');w.writeheader();w.writerows({k:('NA' if v is None or isinstance(v,(float,np.floating)) and not np.isfinite(v) else v) for k,v in x.items()} for x in r)
def matrix(c):return dict(np.load(P/'matrices'/f'{c}.npz',allow_pickle=False))
def shard(c,rep):
 z=dict(np.load(P/'predictions'/f'{c}_R{rep:02d}.npz'));p=z['native_predictions'];q=p.copy();m=z['native_training_mean'];mm=m.copy();v=z['native_training_variance'];vv=v.copy();idx=z['common_override_gene_indices'];q[:,:,idx]=z['common_override_predictions'];mm[:,idx]=z['common_override_training_mean'];vv[:,idx]=z['common_override_training_variance'];return [(p,m,v),(q,mm,vv)],z

def table(df):
 def cell(v):return ('NA' if not np.isfinite(v) else format(v,'.7g')) if isinstance(v,(float,np.floating)) else str(v).replace('|','/')
 return '| '+' | '.join(df.columns)+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(cell(v) for v in r)+' |' for r in df.itertuples(index=False,name=None))
