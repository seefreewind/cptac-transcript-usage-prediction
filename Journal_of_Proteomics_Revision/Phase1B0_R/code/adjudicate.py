from base import *
def mp_basis(X,dps=100):
 with mp.workdps(dps):
  M=mp.matrix([[mp.mpf(float(v)) for v in row] for row in X]);Q=[]
  for j in [0,1,3,4,2]:
   v=M[:,j].copy()
   for repeat in range(2):
    for q in Q:v-=q*mp.fdot(q,v)
   Q.append(v/mp.sqrt(mp.fdot(v,v)))
  return np.array([[float(Q[j][i]) for j in range(4)] for i in range(len(X))]),np.array([float(v) for v in Q[4]])
def unified(X,y,force_mp=False):
 info=region(X)
 if info['rank']<5:raise ValueError('ORIGINAL_RANK_RULE_FAILURE')
 if force_mp or info['roundoff_indicator']>1e-8:Q,v=mp_basis(X);branch='MP100_GEOMETRY_FLOAT64_PROJECTION'
 else:
  z=double_projection(X,y);Q,v=z['Q'],z['v'];branch='PIVOTED_QR_REORTHOGONALIZED'
 r0=y-Q@(Q.T@y);r0-=Q@(Q.T@r0);cross=v@r0;r1=r0-v*cross;s0=float(r0@r0);s1=float(r1@r1);part=float(cross*cross/s0)
 if np.max(abs(Q.T@Q-np.eye(4)))>1e-12 or abs(np.linalg.norm(v)-1)>1e-12 or np.max(abs(Q.T@v))>1e-12:raise ValueError('BASIS_ORTHOGONALITY')
 if abs((s0-s1)/s0-part)>1e-10 or part>1+1e-10:raise ValueError('PARTIAL_IDENTITY_FAILURE')
 return dict(rss0=s0,rss1=s1,partial=part,r0=r0,r1=r1,branch=branch)
def main():
 start=time.time();old=old_engine();historical=read(P/'qc/NEAR_RANK_THRESHOLD_AUDIT.tsv');rows=[];matrixrows=[];residuals=[];jacks=[];sens=[];notes=[]
 for ei,epsilon in enumerate([1e-10,1e-12,1e-13]):
  rr=old.rng(601);lg=rr.normal(size=(1,90));cn=lg+epsilon*rr.normal(size=lg.shape);pu=rr.normal(size=lg.shape);pr=rr.uniform(.2,.8,size=lg.shape);Y=rr.normal(size=lg.shape);raw=np.column_stack([lg[0],pr[0],pu[0],cn[0]]);d=old.design(lg,pr,pu,cn,np.ones_like(lg,bool));X=d['X'][0];y=Y[0];X0=X[:,[0,1,3,4]];info=region(X)
  np.savez(O/'results'/f'ORIGINAL_DESIGN_{ei}.npz',raw=raw,standardized=X,y=y,epsilon=epsilon)
  for i in range(90):matrixrows.append(dict(design=ei,CNV_noise_scale=epsilon,case_index=i,logG=raw[i,0],P=raw[i,1],purity=raw[i,2],CNV=raw[i,3],synthetic_y=y[i],**{f'X{j}':X[i,j] for j in range(5)}))
  with mp.workdps(100):
   ref=mp_projection(X,y,100);r50=mp_projection(X,y,50);ind=mp_projection(X,y,100,True);delta50=abs(ref['partial']-r50['partial']);delta_ind=abs(ref['partial']-ind['partial']);assert delta50<mp.mpf('1e-35') and delta_ind<mp.mpf('1e-60')
   spectrum=mp.svd(mp.matrix(X.tolist()),compute_uv=False);mprank=sum(v>mp.mpf(90)*mp.mpf(float(EPS))*spectrum[0] for v in spectrum)
   notes.append(dict(design=ei,CNV_noise_scale=epsilon,condition_number=info['condition'],numerical_rank=info['rank'],MP_numerical_rank=int(mprank),rank_margin=info['rank_margin'],region=info['region'],double_spectrum=json.dumps(info['singular_values'].tolist()),MP100_spectrum=json.dumps([mp.nstr(v,100) for v in spectrum]),partial_MP50_vs_MP100=mp.nstr(delta50,30),partial_MP100_QR_vs_LU=mp.nstr(delta_ind,30),MP_P_residual_variance=mp.nstr(ref['p_rss']/90,100)))
  algorithms={}
  def fromres(e0,e1):return dict(rss0=float(e0@e0),rss1=float(e1@e1),partial=float(1-(e1@e1)/(e0@e0)),r0=e0,r1=e1)
  b0=np.linalg.lstsq(X0,y,rcond=90*EPS)[0];b1=np.linalg.lstsq(X,y,rcond=90*EPS)[0];algorithms['NumPy_SVD_coefficients']=fromres(y-X0@b0,y-X@b1)
  u0=np.linalg.svd(X0,full_matrices=False)[0];u1=np.linalg.svd(X,full_matrices=False)[0];algorithms['NumPy_SVD_projectors']=fromres(y-u0@(u0.T@y),y-u1@(u1.T@y))
  for driver in ['gelsd','gelss']:
   b0,_,k0,_=linalg.lstsq(X0,y,cond=90*EPS,lapack_driver=driver);b1,_,k1,_=linalg.lstsq(X,y,cond=90*EPS,lapack_driver=driver);algorithms['SciPy_SVD_'+driver]=fromres(y-X0@b0,y-X@b1)
  q0=linalg.qr(X0,mode='economic',pivoting=True)[0];q1=linalg.qr(X,mode='economic',pivoting=True)[0];algorithms['QR_column_pivoting']=fromres(y-q0@(q0.T@y),y-q1@(q1.T@y));algorithms['FWL_pivoted_QR']=double_projection(X,y)
  op,_,er,_=old.fit(Y,d);algorithms['Historical_B0_QR']=dict(partial=float(op[0]),rss0=float(er[0]@er[0]),rss1=float(er[0]@er[0]*(1-op[0])),r0=er[0],r1=np.full(90,np.nan))
  h=next(x for x in historical if float(x['CNV_noise_scale'])==epsilon);assert abs(float(h['QR_partial_R2'])-algorithms['Historical_B0_QR']['partial'])<1e-16 and abs(float(h['SVD_partial_R2'])-algorithms['NumPy_SVD_coefficients']['partial'])<1e-16
  algorithms['New_unified_MP_geometry']=unified(X,y)
  for name,a in algorithms.items():
   err=abs(mp.mpf(float(a['partial']))-ref['partial']);rows.append(dict(design=ei,CNV_noise_scale=epsilon,algorithm=name,precision_digits=16,condition=info['condition'],rank=info['rank'],rank_margin=info['rank_margin'],RSS_M0=a['rss0'],RSS_M1=a['rss1'],partial_R2=a['partial'],MP100_partial_R2=mp.nstr(ref['partial'],100),absolute_error_to_MP100=mp.nstr(err,30),agreement_1e8=int(err<=mp.mpf('1e-8')),agreement_1e10=int(err<=mp.mpf('1e-10'))))
   for i in range(90):residuals.append(dict(design=ei,algorithm=name,case_index=i,M0_residual=a['r0'][i]))
  for name,a,digits in [('MP50_reorthogonalized_QR',r50,50),('MP100_reorthogonalized_QR',ref,100),('MP100_normal_equations_LU',ind,100)]:
   with mp.workdps(100):err=abs(a['partial']-ref['partial'])
   rows.append(dict(design=ei,CNV_noise_scale=epsilon,algorithm=name,precision_digits=digits,condition=info['condition'],rank=info['rank'],rank_margin=info['rank_margin'],RSS_M0=mp.nstr(a['rss0'],digits),RSS_M1=mp.nstr(a['rss1'],digits),partial_R2=mp.nstr(a['partial'],digits),MP100_partial_R2=mp.nstr(ref['partial'],100),absolute_error_to_MP100=mp.nstr(err,30),agreement_1e8=int(err<=mp.mpf('1e-8')),agreement_1e10=int(err<=mp.mpf('1e-10'))))
   for i in range(90):residuals.append(dict(design=ei,algorithm=name,case_index=i,M0_residual=a['r0'][i]))
  for col,label in [(2,'P'),(4,'CNV')]:
   for direction in [-1,1]:
    pert=X.copy();pert[0,col]=np.nextafter(pert[0,col],np.inf if direction==1 else -np.inf);pref=mp_projection(pert,y,100)
    with mp.workdps(100):diff=pref['partial']-ref['partial']
    sens.append(dict(design=ei,perturbed_column=label,case_index=0,one_ULP_direction=direction,absolute_change_partial_R2=mp.nstr(abs(diff),40)))
  # Every deletion is restandardized from the same raw predictor values.
  for deleted in range(90):
   rx=np.delete(raw,deleted,axis=0);yy=np.delete(y,deleted);xx=standardize(rx);ii=region(xx);n=unified(xx,yy);reference=mp_projection(xx,yy,100,True)
   with mp.workdps(100):error=abs(mp.mpf(n['partial'])-reference['partial'])
   jacks.append(dict(design=ei,deleted_case_index=deleted,rank=ii['rank'],rank_margin=ii['rank_margin'],condition=ii['condition'],branch=n['branch'],partial_R2=n['partial'],MP100_partial_R2=mp.nstr(reference['partial'],100),absolute_error=mp.nstr(error,30),status='PASS' if error<=mp.mpf('1e-10') else 'FAIL'))
  print('ADJUDICATED',epsilon,flush=True)
 write(O/'HIGH_PRECISION_NUMERICAL_COMPARISON.tsv',rows);write(O/'results/ORIGINAL_DESIGN_MATRICES.tsv',matrixrows);write(O/'results/M0_RESIDUALS.tsv',residuals);write(O/'results/SINGULAR_SPECTRA_AND_MP_CONVERGENCE.tsv',notes);write(O/'results/ULP_SENSITIVITY.tsv',sens);write(O/'results/THREE_DESIGN_JACKKNIFE.tsv',jacks)
 (O/'logs/adjudication_runtime.json').write_text(json.dumps(dict(seconds=time.time()-start,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2));print('ADJUDICATION_COMPLETE',flush=True)
if __name__=='__main__':main()
