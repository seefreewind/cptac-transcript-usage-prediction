import numpy as np
EPS=np.finfo(float).eps

def svd_fit(X,y):
 u,s,v=np.linalg.svd(X,full_matrices=False);rank=(s>np.maximum(X.shape[-2],X.shape[-1])*EPS*s[:,0,None]).sum(1)
 beta=np.einsum('bji,bj->bi',v,np.einsum('bni,bn->bi',u,y)/s)
 resid=y-np.einsum('bni,bi->bn',X,beta)
 return resid,rank

def deletion_batch(args):
 # One batch per gene; rows are every possible deletion of its actual complete cases.
 lg,p,purity,cnv,y=args;n=len(y);keep=np.array([[j for j in range(n) if j!=i] for i in range(n)])
 raw=np.stack([lg,p,purity,cnv],axis=1)[keep];yy=y[keep];pp=p[keep]
 sd=raw.std(1);scale=np.maximum(1,np.max(abs(raw),axis=1));designbad=np.any((sd<=1e-8*scale)|~np.isfinite(sd),axis=1)
 safe=np.where(sd==0,1,sd);X1=np.concatenate([np.ones((n,n-1,1)),(raw-raw.mean(1)[:,None,:])/safe[:,None,:]],axis=2);X0=X1[:,:,[0,1,3,4]]
 r0,k0=svd_fit(X0,yy);r1,k1=svd_fit(X1,yy);rp,kp=svd_fit(X0,pp)
 rss0=(r0*r0).sum(1);rss1=(r1*r1).sum(1);prss=(rp*rp).sum(1);gap=rss0-rss1
 legacy=np.full(n,np.nan);unified=legacy.copy();status=np.full(n,'OK',dtype='<U40')
 status[prss<=1e-18*np.maximum(1,(pp*pp).sum(1))]='NO_RESIDUAL_P_VARIATION'
 status[np.std(yy,axis=1)==0]='ZERO_PROTEIN_VARIANCE'
 status[(k0<4)|(k1<5)]='RANK_DEFICIENT';status[designbad]='ZERO_VARIANCE_OR_NONFINITE_DESIGN'
 legacyok=(~designbad)&(k0==4)&(k1==5)&(rss0>0)
 if np.any(legacyok&(gap< -1e-8*np.maximum(1,rss0))):raise RuntimeError('RSS inversion')
 legacy[legacyok]=np.maximum(0,gap[legacyok])/rss0[legacyok]
 status[(rss0<=0)&(status=='OK')]='M0_RSS_ZERO'
 ok=(status=='OK')&(n-1-k1>0);unified[ok]=legacy[ok]
 # Same partial-correlation identity as original full fit.
 r0c=r0-r0.mean(1)[:,None];rpc=rp-rp.mean(1)[:,None]
 den=np.sqrt((r0c*r0c).sum(1)*(rpc*rpc).sum(1));corr=np.divide((r0c*rpc).sum(1),den,out=np.zeros(n),where=den>0)
 if np.any(ok&(abs(corr*corr-unified)>1e-8)):raise RuntimeError('partial correlation crosscheck')
 result=dict(full=unified,legacy=legacy,status=status,rank=k1,df=n-1-k1,rss0=rss0,rss1=rss1,residual_p_rss=prss,predictor_valid=(~designbad)&(k0==4)&(k1==5)&(prss>1e-18*np.maximum(1,(pp*pp).sum(1))))

 # Ill-conditioned batches use the exact historical scalar implementation.
 import models
 for j in np.flatnonzero(np.linalg.cond(X1)>1e8):
  aa=[v[keep[j]] for v in args];ff=models.fit_nested(*aa);ll=models.partial_r2_fast(*aa)
  result['full'][j]=ff.get('partial_r2',np.nan);result['legacy'][j]=ll if ll is not None else np.nan
  result['status'][j]=ff['fit_status']
  xx0=models._design([aa[0],aa[2],aa[3]]);xx1=models._design([aa[0],aa[1],aa[2],aa[3]])
  good=xx0 is not None and xx1 is not None
  if good:
   f0=models._svd_fit(xx0,aa[4]);f1=models._svd_fit(xx1,aa[4]);pf=models._svd_fit(xx0,aa[1])
   good=f0['ok'] and f1['ok'] and pf['ok'] and pf['rss']>1e-18*max(1,float(aa[1]@aa[1]))
  result['predictor_valid'][j]=good
 return result
