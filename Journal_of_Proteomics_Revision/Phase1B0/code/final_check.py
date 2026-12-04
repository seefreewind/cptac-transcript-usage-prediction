from engine import *
from calibrate import summarize_rows
def main():
 checks=[]
 assert hashlib.sha256((P/'S2_DS3116_MEMBERSHIP.tsv').read_bytes()).hexdigest()==PLAN['membership_sha256']
 for rel,h in PLAN['inputs'].items():assert hashlib.sha256((P/rel).read_bytes()).hexdigest()==h
 choice=json.loads((O/'config/METHOD_SELECTION.json').read_text());candidate=choice['candidate'];allraw=[]
 for stage in ['DEVELOPMENT','QUALIFICATION','ALTERNATIVE']:
  rr=[]
  for p in sorted((O/'results').glob(stage+'_*.tsv')):
   if p.name=='DEVELOPMENT_CALIBRATION.tsv':continue
   rows=read(p);ck=json.loads(p.with_suffix('.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==ck['sha256'];rr.extend(rows)
  expected={'DEVELOPMENT':12480,'QUALIFICATION':6240,'ALTERNATIVE':1920}[stage];assert len(rr)==expected
  assert all(x['status']=='OK' and .005<=float(x['p_empirical'])<=1 and 0<=float(x['observed'])<=1 for x in rr)
  allraw.extend(rr);checks.append(dict(check=stage+'_TRIALS_AND_P_RANGE',n=len(rr),status='PASS'))
 # Deterministic replay of selected first outer trials, using existing seed map.
 for name in ['A_normal','C_rho070','E_real_masks','F_nearconstant']:
  index=PLAN['scenarios'].index(name);s=scenario(name,index,12);rr=rng(30,index,0);Y,_=outcome(s,rr);W=weights(rr.random((199,s['N'])),candidate)
  for t in 'AB':
   d=s['ds'][t];bs=boot(Y,d,W,candidate.split('_')[0]);obs=float(fit(Y,d)[0].mean());pv=(1+sum(bs>=obs))/200;record=next(x for x in allraw if x['stage']=='QUALIFICATION' and x['scenario']==name and x['representation']==t and int(x['outer'])==0)
   assert abs(float(record['observed'])-obs)<1e-14 and abs(float(record['null_mean'])-bs.mean())<1e-14 and abs(float(record['p_empirical'])-pv)<1e-14
   checks.append(dict(check='REPLAY_'+name+'_'+t,n=199,status='PASS'))
 # Numerical check with explicitly nontrivial synthetic masks, without redefining
 # any study population or claiming an extra Type I qualification.
 rr=rng(700);G,N=3,90;mask=np.ones((G,N),bool);mask[0,1:9]=False;mask[1,10:25]=False;mask[2,30:40]=False;lg=rr.normal(size=(G,N));p=rr.uniform(.1,.9,size=(G,N));pu=rr.normal(size=(G,N));cn=rr.normal(size=(G,N));d=design(lg,p,pu,cn,mask);Y=rr.normal(size=(G,N));_,f,e,_=fit(Y,d);W=weights(rr.random((30,N)),candidate);bb=boot(Y,d,W,candidate.split('_')[0]);adj=e/(1-d['h'])**(.5 if candidate.startswith('HC2') else 1);errors=[]
 for b in range(30):
  pp=[]
  for g in range(G):
   xx=d['X'][g,mask[g]];x0=d['X0'][g,mask[g]];yy=(f[g]+adj[g]*W[b])[mask[g]];r0=yy-x0@np.linalg.lstsq(x0,yy,rcond=None)[0];r1=yy-xx@np.linalg.lstsq(xx,yy,rcond=None)[0];pp.append(1-(r1@r1)/(r0@r0))
  errors.append(abs(np.mean(pp)-bb[b]))
 assert max(errors)<1e-10;checks.append(dict(check='EXPLICIT_NONTRIVIAL_MASK_M0_M1',n=30,max_absolute_error=max(errors),status='PASS'))
 stress=read(O/'results/TEN_CANCER_SYNTHETIC_NULL_REPLICATES.tsv');assert len(stress)==792 and all(x['status']=='OK' for x in stress)
 assert sum(int(x['AB_mask_different_genes']) for x in read(O/'qc/REAL_MASK_TRANSPORT.tsv'))==88
 gate=next(x for x in read(O/'PHASE1B0_GATE_DECISIONS.tsv') if x['gate']=='FINAL_DECISION');assert gate['status']=='LIMITED_REDESIGN' and not choice['development_has_eligible']
 write(O/'qc/FINAL_INTEGRITY_CHECKS.tsv',checks);print('FINAL_CHECK_PASS',len(allraw),'outer-method-representation rows',flush=True)
if __name__=='__main__':main()
