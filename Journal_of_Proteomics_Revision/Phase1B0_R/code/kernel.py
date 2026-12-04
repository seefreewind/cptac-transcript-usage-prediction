from base import *
from adjudicate import mp_basis
class Geometry:
 """Version2, fixed-design geometry. Raw-scale eligibility remains mandatory."""
 def __init__(self,X):
  self.X=np.asarray(X,dtype=float);self.info=region(self.X);n=len(X)
  if not np.isfinite(X).all() or self.info['rank']!=5:raise ValueError('ORIGINAL_RANK_OR_FINITE_RULE')
  if self.info['roundoff_indicator']>1e-8:
   self.Q,self.v=mp_basis(X,100);self.branch='MP100_GEOMETRY'
   with mp.workdps(100):
    spectrum=mp.svd(mp.matrix(X.tolist()),compute_uv=False);rank=sum(s>mp.mpf(n)*mp.mpf(float(EPS))*spectrum[0] for s in spectrum)
   if rank!=self.info['rank']:raise ValueError('CROSS_PRECISION_RANK_DISAGREEMENT')
  else:
   self.Q=linalg.qr(X[:,[0,1,3,4]],mode='economic',pivoting=True)[0];rp=X[:,2]-self.Q@(self.Q.T@X[:,2]);rp-=self.Q@(self.Q.T@rp);self.v=rp/np.linalg.norm(rp);self.branch='PIVOTED_QR'
  if max(np.max(abs(self.Q.T@self.Q-np.eye(4))),np.max(abs(self.Q.T@self.v)),abs(self.v@self.v-1))>1e-12:raise ValueError('BASIS_ORTHOGONALITY')
  self.h=np.sum(self.Q*self.Q,axis=1)
  if np.any(self.h>=1-EPS):raise ValueError('LEVERAGE_ONE')
 def project(self,y):
  y=np.asarray(y,dtype=float)
  if not np.isfinite(y).all():raise ValueError('NONFINITE_RESPONSE')
  fitted=(y@self.Q)@self.Q.T;r0=y-fitted;r0-=(r0@self.Q)@self.Q.T;cross=r0@self.v;r1=r0-cross[...,None]*self.v;s0=np.sum(r0*r0,axis=-1);s1=np.sum(r1*r1,axis=-1);guard=64*len(self.X)*EPS*np.maximum(np.sum(y*y,axis=-1),np.finfo(float).tiny)
  if np.any(s0<=guard):raise ValueError('RESTRICTED_RSS_BELOW_ROUNDOFF_GUARD')
  part=cross*cross/s0
  if np.any(part>1+1e-10) or np.max(abs((s0-s1)/s0-part))>1e-10:raise ValueError('PARTIAL_RSS_IDENTITY')
  return part,fitted,r0
def validate_raw(raw):
 X=standardize(raw);g=Geometry(X);p=raw[:,1];rp=p-g.Q@(g.Q.T@p);rp-=g.Q@(g.Q.T@rp);rss=float(rp@rp)
 if g.branch=='MP100_GEOMETRY':rss=float(mp_projection(X,p,100)['rss0'])
 if rss<=1e-18*max(1,float(p@p)):raise ValueError('ORIGINAL_RAW_P_RESIDUAL_THRESHOLD')
 return g
