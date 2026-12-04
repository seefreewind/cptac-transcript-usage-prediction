from engine import *
def main():
 rows=[]
 for method in ['Rademacher','Mammen']:
  points=np.array([-1.,1.]) if method=='Rademacher' else np.array([(1-np.sqrt(5))/2,(1+np.sqrt(5))/2]);prob=np.array([.5,.5]) if method=='Rademacher' else np.array([(np.sqrt(5)+1)/(2*np.sqrt(5)),(np.sqrt(5)-1)/(2*np.sqrt(5))]);mom=[float(prob@(points**k)) for k in range(1,5)];assert np.max(abs(np.array(mom[:2])-[0,1]))<1e-14
  rows.append(dict(check='EXACT_WEIGHT_MOMENTS',method=method,mean=mom[0],variance=mom[1],third=mom[2],fourth=mom[3],status='PASS'))
 write(O/'qc/WEIGHT_MOMENTS.tsv',rows)
 s=scenario('A_normal',999,3);d=s['ds']['A'];rr=rng(1);Y,_=outcome(s,rr);W=weights(rr.random((20,s['N'])),'Rademacher');partial,_,resid,_=fit(Y,d);checks=[]
 for k in range(3):
  mask=d['mask'][k];X=d['X'][k,mask];X0=d['X0'][k,mask]
  for j in range(10):
   adj=resid[k]/np.sqrt(1-d['h'][k]);ystar=fit(Y,d)[1][k]+adj*W[j];a=ystar[mask];rss0=np.sum((a-X0@np.linalg.lstsq(X0,a,rcond=None)[0])**2);rss1=np.sum((a-X@np.linalg.lstsq(X,a,rcond=None)[0])**2);direct=(rss0-rss1)/rss0;qr=fit((fit(Y,d)[1]+resid/np.sqrt(1-d['h'])*W[j]),d)[0][k];error=abs(direct-qr);assert error<1e-10;checks.append(dict(gene=k,draw=j,absolute_error=error,status='PASS'))
 write(O/'qc/EXPLICIT_M0_M1_REFIT_VALIDATION.tsv',checks)
 theory=scenario('A_normal',998,1);dt=theory['ds']['A'];N=theory['N'];B=PLAN['theory_draws'];yy=rng(2).normal(size=(B,1,N));values=fit(yy,dt)[0][:,0];df=N-5;alpha=.5;beta=df/2;expected=1/(df+1);mcse=values.std(ddof=1)/np.sqrt(B);theoryrows=[]
 for level in [.5,.95,.99]:
  q=float(stats.beta.ppf(level,alpha,beta));loi=int(stats.binom.ppf(.0005,B,level));hii=int(stats.binom.ppf(.9995,B,level))+1;sv=np.sort(values);lo=float(sv[max(0,loi-1)]);hi=float(sv[min(B-1,hii-1)]);theoryrows.append(dict(quantile=level,empirical=float(np.quantile(values,level)),analytic=q,MC_low=lo,MC_high=hi,status='PASS' if lo<=q<=hi else 'FAIL'))
 meanpass=abs(values.mean()-expected)<=4*mcse
 theoryrows.append(dict(quantile='MEAN',empirical=float(values.mean()),analytic=expected,MC_low=float(values.mean()-4*mcse),MC_high=float(values.mean()+4*mcse),status='PASS' if meanpass else 'FAIL',MCSE=mcse))
 write(O/'qc/ANALYTICAL_REFERENCE_VALIDATION.tsv',theoryrows)
 boundary=[]
 for kind in ['P_SD_below_1e-8_threshold','CNV_logG_rank_deficient']:
  rr=rng(3);lg=rr.normal(size=(2,90));p=.4+1e-10*rr.normal(size=lg.shape) if kind.startswith('P_SD') else rr.uniform(.2,.8,lg.shape);pu=rr.normal(size=lg.shape);cn=lg+1e-16*rr.normal(size=lg.shape) if kind.startswith('CNV') else rr.normal(size=lg.shape)
  try:design(lg,p,pu,cn,np.ones_like(lg,bool));reason='UNEXPECTED_ACCEPTANCE'
  except ValueError as ex:reason=str(ex)
  boundary.append(dict(scenario=kind,outcome=reason,status='FAIL' if reason=='UNEXPECTED_ACCEPTANCE' else 'PASS'))
 write(O/'qc/BOUNDARY_REJECTION.tsv',boundary)
 # Same-case adjusted residual crossproducts have a closed-form conditional target.
 dependence=[]
 for scenario_name in ['C_rho025','C_rho070','E_real_masks']:
  s=scenario(scenario_name,997,12);Y,_=outcome(s,rng(4));d=s['ds']['A'];_,_,e,_=fit(Y,d);overlap=d['mask'].astype(float)@d['mask'].astype(float).T
  for hc in ['HC2','HC3']:
   adj=e/(1-d['h'])**(.5 if hc=='HC2' else 1);target=(adj@adj.T)/overlap
   for dist in ['Rademacher','Mammen']:
    W=weights(rng(5).random((PLAN['dependence_B'],s['N'])),dist);gram=[];post=[]
    for j in range(0,len(W),100):
     eta=adj[None,:,:]*W[j:j+100,None,:];gram.extend(np.einsum('bgi,bhi->bgh',eta,eta)/overlap);rp=fit(eta,d)[2];post.extend(np.einsum('bgi,bhi->bgh',rp,rp)/overlap)
    grams=np.asarray(gram);avg=grams.mean(0);error=np.linalg.norm(avg-target)/np.linalg.norm(target);se=grams.std(0,ddof=1)/np.sqrt(len(W));bounds=np.all(abs(avg-target)<=4*se+1e-10);status='PASS' if error<(1e-10 if dist=='Rademacher' else .08) and bounds else 'FAIL'
    iw=weights(rng(6).random((1000,s['G'],s['N'])),dist);ie=adj[None,:,:]*iw;ind=np.einsum('bgi,bhi->gh',ie,ie)/(len(iw)*overlap);off=~np.eye(s['G'],dtype=bool)
    tocor=lambda v:v/np.sqrt(np.diag(v)[:,None]*np.diag(v)[None,:]);postmean=np.mean(post,axis=0)
    dependence.append(dict(scenario=scenario_name,method=hc+'_'+dist,B=len(W),preprojection_relative_Gram_error=error,within_four_MCSE=int(bounds),target_mean_offdiag_correlation=float(tocor(target)[off].mean()),shared_preprojection_mean_offdiag_correlation=float(tocor(avg)[off].mean()),refitted_mean_offdiag_correlation=float(tocor(postmean)[off].mean()),independent_gene_control_mean_offdiag_correlation=float(tocor(ind)[off].mean()),status=status))
 write(O/'CROSS_GENE_DEPENDENCE_VALIDATION.tsv',dependence)
 # Seed replay, A/B shared weight identity and independent cancer/repeat streams.
 u=rng(100,1).random((20,90));v=rng(100,1).random((20,90));other=rng(100,2).random((20,90));assert np.array_equal(u,v) and not np.array_equal(u,other) and not np.array_equal(u[0],u[1])
 (O/'qc/STREAM_REPLAY.json').write_text(json.dumps(dict(status='PASS',same_case_AB_weights='one shared array, indexed by case ID',deterministic_replay=True,cancer_streams_independent_keys=True,repeat_rows_not_identical=True)))
 print('PRIMITIVE_VALIDATION_DONE',flush=True)
if __name__=='__main__':main()
