from kernel import *
def main():
 rows=[];original=read(O/'results/THREE_DESIGN_JACKKNIFE.tsv');index={(int(x['design']),int(x['deleted_case_index'])):x for x in original}
 for ei in range(3):
  z=np.load(O/'results'/f'ORIGINAL_DESIGN_{ei}.npz');raw=z['raw'];y=z['y'];X=z['standardized'];g=Geometry(X);ref=mp_projection(X,y,100);answer=float(g.project(y)[0]);error=abs(mp.mpf(answer)-ref['partial']);assert error<mp.mpf('1e-10');rows.append(dict(design=ei,deleted_case_index='FULL',absolute_error=str(error),branch=g.branch,status='PASS'))
  for j in range(90):
   g=validate_raw(np.delete(raw,j,axis=0));ans=float(g.project(np.delete(y,j))[0]);h=index[ei,j]
   with mp.workdps(100):err=abs(mp.mpf(ans)-mp.mpf(h['MP100_partial_R2']))
   assert err<mp.mpf('1e-10');rows.append(dict(design=ei,deleted_case_index=j,absolute_error=mp.nstr(err,40),branch=g.branch,status='PASS'))
  print('PRODUCTION_KERNEL_VERIFIED',ei,flush=True)
 write(O/'qc/PRODUCTION_KERNEL_JACKKNIFE_CHECKS.tsv',rows)
 # Preserve raw-scale and standardized-scale P variance as distinct quantities.
 notes=read(O/'results/SINGULAR_SPECTRA_AND_MP_CONVERGENCE.tsv')
 for ei,x in enumerate(notes):
  z=np.load(O/'results'/f'ORIGINAL_DESIGN_{ei}.npz');ref=mp_projection(z['standardized'],z['raw'][:,1],100);x['P_residual_variance_standardized_MP100']=x.pop('MP_P_residual_variance');x['P_residual_variance_raw_MP100']=mp.nstr(ref['rss0']/90,100)
 write(O/'results/SINGULAR_SPECTRA_AND_MP_CONVERGENCE.tsv',notes);print('KERNEL_VERIFICATION_COMPLETE',flush=True)
if __name__=='__main__':main()
