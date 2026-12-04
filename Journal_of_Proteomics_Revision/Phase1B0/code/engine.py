import os,sys
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
sys.dont_write_bytecode=True
from pathlib import Path
import csv,json,hashlib,time,resource
from functools import lru_cache
import numpy as np
from scipy import stats
O=Path(__file__).resolve().parents[1];P=O.parent/'Phase1A_R';R=O.parents[1]
PLAN=json.loads((O/'config/FROZEN_PLAN.json').read_text());assert hashlib.sha256((O/'config/FROZEN_PLAN.json').read_bytes()).hexdigest()==(O/'config/FROZEN_PLAN.sha256').read_text().strip()
C=['BRCA','CCRCC','COAD','GBM','HNSCC','LSCC','LUAD','OV','PDAC','UCEC'];METHODS=PLAN['methods']
def read(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows):
 if not rows:rows=[dict(status='NO_RECORDS')]
 with p.open('w',newline='') as f:
  w=csv.DictWriter(f,list(dict.fromkeys(k for x in rows for k in x)),delimiter='\t',restval='NA');w.writeheader();w.writerows({k:'NA' if v is None or isinstance(v,(float,np.floating)) and not np.isfinite(v) else v for k,v in x.items()} for x in rows)
def rng(*key):return np.random.default_rng(np.random.SeedSequence([PLAN['seed'],*key]))
def wilson(k,n):
 z=stats.norm.ppf(.975);p=k/n;den=1+z*z/n;center=(p+z*z/(2*n))/den;half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
 return float(center-half),float(center+half)
def weights(u,method):
 if 'Rademacher' in method:return np.where(u<.5,-1.,1.)
 root=np.sqrt(5);return np.where(u<(root+1)/(2*root),(1-root)/2,(1+root)/2)
@lru_cache(maxsize=12)
def historical_masks(c,ng=None):
 genes=[x['gene_id'] for x in read(P/'S2_DS3116_MEMBERSHIP.tsv')];sel=np.arange(3116) if ng is None else np.linspace(0,3115,ng,dtype=int)
 rows={x['gene_id']:x for x in read(P/'results/AB_CASE_SUPPORT.tsv') if x['cancer']==c};cases=sorted({i for x in rows.values() for key in ['shared_case_ids','A_only_cases','B_only_cases'] for i in x[key].split(';') if i})
 masks={t:np.array([[case in set(filter(None,(rows[genes[k]]['shared_case_ids']+';'+rows[genes[k]][t+'_only_cases']).split(';'))) for case in cases] for k in sel]) for t in 'AB'}
 return masks,cases,[genes[k] for k in sel]
def design(lg,p,pu,cn,mask):
 G,N=mask.shape;raw=np.stack([lg,p,pu,cn],axis=-1);ns=mask.sum(1);mean=(raw*mask[:,:,None]).sum(1)/ns[:,None];center=(raw-mean[:,None,:])*mask[:,:,None];sd=np.sqrt((center*center).sum(1)/ns[:,None]);scale=np.maximum(1,np.max(np.where(mask[:,:,None],abs(raw),0),axis=1))
 if np.any(sd<=1e-8*scale):raise ValueError('DESIGN_SD_THRESHOLD')
 X=np.concatenate([mask[:,:,None].astype(float),center/sd[:,None,:]],axis=2);sing=np.linalg.svd(X,compute_uv=False);rank=(sing>np.maximum(ns,5)[:,None]*np.finfo(float).eps*sing[:,0,None]).sum(1)
 if np.any(rank<5):raise ValueError('DESIGN_RANK_DEFICIENT')
 X0=X[:,:,[0,1,3,4]];Q=np.linalg.qr(X0,mode='reduced')[0];pr=p*mask;rp=pr-np.einsum('gnk,gk->gn',Q,np.einsum('gnk,gn->gk',Q,pr));rss=(rp*rp).sum(1)
 if np.any(rss<=1e-18*np.maximum(1,(pr*pr).sum(1))):raise ValueError('NO_RESIDUAL_P_VARIATION')
 V=rp/np.sqrt(rss)[:,None]*mask;h=(Q*Q).sum(2)
 if np.any(h[mask]>=1-np.finfo(float).eps):raise ValueError('LEVERAGE_ONE')
 return dict(Q=Q,V=V,h=h,mask=mask,n=ns,df=ns-5,X=X,X0=X0,condition=sing[:,0]/sing[:,-1])
def fit(Y,d):
 # Orthogonal projection refits both nested OLS models, including bootstrap draws.
 yy=np.asarray(Y)*d['mask'];coef=np.einsum('gnk,...gn->...gk',d['Q'],yy,optimize=True);fitted=np.einsum('gnk,...gk->...gn',d['Q'],coef,optimize=True)*d['mask'];resid=yy-fitted;s0=(resid*resid).sum(-1);extra=np.einsum('gn,...gn->...g',d['V'],resid,optimize=True);s1=s0-extra*extra
 if np.any(s0<=0) or np.any(s1 < -1e-8*np.maximum(1,s0)):raise ValueError('OUTCOME_NUMERICAL_FAILURE')
 partial=extra*extra/s0
 return partial,fitted,resid,extra
def boot(Y,d,W,hc,chunk=None,independent_control=False):
 _,fitted,e,_=fit(Y,d);power=.5 if hc=='HC2' else 1.;adj=np.divide(e,(1-d['h'])**power,out=np.zeros_like(e),where=d['mask']);out=[];chunk=chunk or PLAN['bootstrap_chunk']
 for j in range(0,len(W),chunk):
  ww=W[j:j+chunk];ys=fitted[None,:,:]+adj[None,:,:]*(ww if independent_control else ww[:,None,:]);part,_,_,_=fit(ys,d);out.append(part.mean(1))
 return np.concatenate(out)
def scenario(name,index,ng=12,mask_override=None):
 rr=rng(10,index);N=PLAN['synthetic_n'];G=ng
 if name=='E_real_masks':masks,cases,gids=historical_masks('OV',G);N=len(cases)
 elif mask_override is not None:masks=mask_override;N=masks['A'].shape[1]
 else:masks={t:np.ones((G,N),bool) for t in 'AB'}
 lg=rr.normal(size=(G,N));pu=np.tile(rr.uniform(.2,.95,N),(G,1));cn=.35*lg+np.sqrt(1-.35**2)*rr.normal(size=(G,N))
 if name=='F_collinear':cn=.995*lg+np.sqrt(1-.995**2)*rr.normal(size=(G,N))
 if name=='F_high_leverage':lg[:,0]=9;cn[:,0]=7;pu[:,0]=1.5
 z=.3*lg+.25*cn+rr.normal(size=(G,N));pa=1/(1+np.exp(-z));pb=1/(1+np.exp(-(z+.35*rr.normal(size=(G,N)))))
 if name=='F_nearconstant':pa=.4+1e-6*(pa-.5);pb=.4+1e-6*(pb-.5)
 ds={t:design(lg if t=='A' else lg+.02*cn,p,pu,cn,masks[t]) for t,p in [('A',pa),('B',pb)]}
 mu=.4*lg+.3*pu+.2*cn
 scale=np.ones((G,N));standard=lambda x:(x-x.mean(1)[:,None])/x.std(1)[:,None]
 if name=='B_fitted':scale=np.exp(.6*standard(mu))
 if name=='B_purity':scale=np.exp(.9*standard(pu))
 if name=='B_RNA':scale=np.exp(.6*standard(lg))
 if name.startswith('G_'):scale=np.exp(.35*standard(mu))
 rho=.25 if name=='C_rho025' else .70 if name=='C_rho070' else .60 if name.startswith('G_') else 0.
 return dict(ds=ds,mu=mu,scale=scale,rho=rho,name=name,G=G,N=N)
def outcome(s,rr,delta=0):
 G,N=s['G'],s['N'];name=s['name']
 if name=='D_skew':e=(np.exp(.8*rr.normal(size=(G,N)))-np.exp(.8**2/2))/np.sqrt((np.exp(.8**2)-1)*np.exp(.8**2))
 elif name=='D_t3':e=rr.standard_t(3,size=(G,N))/np.sqrt(3)
 elif name=='D_mixture':e=rr.normal(size=(G,N))*np.where(rr.random((G,N))<.1,4.,1.)/np.sqrt(2.5)
 else:e=rr.normal(size=(G,N))
 if s['rho']>0:e=np.sqrt(s['rho'])*rr.normal(size=(1,N))+np.sqrt(1-s['rho'])*e
 mu=s['mu'].copy()
 if delta:mu+=delta*s['ds']['A']['V']*np.sqrt(s['ds']['A']['n'])[:,None]
 return mu+s['scale']*e,mu
def checkpoint(path,rows,fingerprint):
 tmp=path.with_suffix('.tmp');write(tmp,rows);tmp.replace(path);h=hashlib.sha256(path.read_bytes()).hexdigest();ck=path.with_suffix('.json');tmp=ck.with_suffix('.tmp');tmp.write_text(json.dumps(dict(fingerprint=fingerprint,sha256=h)));tmp.replace(ck)
def cached(path,fingerprint):
 if not path.exists() or not path.with_suffix('.json').exists():return None
 ck=json.loads(path.with_suffix('.json').read_text());assert ck['fingerprint']==fingerprint and hashlib.sha256(path.read_bytes()).hexdigest()==ck['sha256'];return read(path)
