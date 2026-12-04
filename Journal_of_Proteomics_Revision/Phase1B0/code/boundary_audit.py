from engine import *
# Additional coverage audit of the near-rank-threshold requirement. It cannot rescue
# the frozen development/qualification decision or change any method/threshold.
cfg=dict(status='ADDITIONAL_DIAGNOSTIC_NOT_SELECTION',reason='Frozen collinear calibration rho=.995 is not near the SVD rank threshold; inspect this coverage gap explicitly',after_main_calibration=True,seed_domain=601,epsilons=[1e-10,1e-12,1e-13,3e-14,1e-14,1e-15,1e-16],comparison_tolerance=1e-8,algorithm_unchanged=True,qualification_rescue_allowed=False)
(O/'config/BOUNDARY_COVERAGE_AUDIT.json').write_text(json.dumps(cfg,indent=2))
rows=[]
for epsilon in cfg['epsilons']:
 rr=rng(601);lg=rr.normal(size=(1,90));cn=lg+epsilon*rr.normal(size=lg.shape);pu=rr.normal(size=lg.shape);p=rr.uniform(.2,.8,lg.shape);Y=rr.normal(size=lg.shape)
 try:
  d=design(lg,p,pu,cn,np.ones_like(lg,bool));qr=float(fit(Y,d)[0][0]);X=d['X'][0];X0=d['X0'][0];yy=Y[0];r0=yy-X0@np.linalg.lstsq(X0,yy,rcond=None)[0];r1=yy-X@np.linalg.lstsq(X,yy,rcond=None)[0];svd=float(1-(r1@r1)/(r0@r0));err=abs(qr-svd)
  rows.append(dict(CNV_noise_scale=epsilon,design_status='ACCEPTED',condition_number=float(d['condition'][0]),QR_partial_R2=qr,SVD_partial_R2=svd,absolute_difference=err,status='PASS' if err<=1e-8 else 'NUMERICAL_EQUIVALENCE_NOT_ESTABLISHED'))
 except ValueError as ex:rows.append(dict(CNV_noise_scale=epsilon,design_status=str(ex),status='REJECTED_NO_PRUNING_OR_FALLBACK'))
write(O/'qc/NEAR_RANK_THRESHOLD_AUDIT.tsv',rows);print('BOUNDARY_COVERAGE_AUDIT_DONE',flush=True)
