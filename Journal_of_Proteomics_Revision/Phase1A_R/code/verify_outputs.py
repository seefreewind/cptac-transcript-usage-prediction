from run import *
def main():
 plan=json.loads((O/'config/frozen_plan.json').read_text());genes=sorted(x['gene_id'] for x in read(O/'S2_DS3116_MEMBERSHIP.tsv'));checks=[]
 assert hashlib.sha256((O/'S2_DS3116_MEMBERSHIP.tsv').read_bytes()).hexdigest()==plan['membership_sha256']
 for c in old.CANCERS:
  z=np.load(O/'results'/f'{c}_replicates.npz');assert z['gene_ids'].tolist()==genes
  support={x['gene_id']:x for x in read(O/'results'/f'{c}_case_support.tsv.gz')}
  estimates=read(O/'results'/f'{c}_estimates.tsv.gz');diag=read(O/'results'/f'{c}_diagnostics.tsv.gz');grows=read(O/'results'/f'{c}_genes.tsv.gz')
  for basis in ['ORIGINAL_CASE_SUPPORT','SHARED_CASE_SUPPORT']:
   for t in 'AB':
    key=basis+'_'+t;F=z[key+'_raw'];NR=z[key+'_null_reference'];base=z[key+'_base'];caseids=z[key+'_case_ids'].tolist()
    assert F.shape==NR.shape==(3116,len(caseids)) and np.isfinite(F).all() and np.isfinite(NR).all()
    gm={x['gene_id']:x for x in grows if x['basis']==basis and x['representation']==t}
    for k,g in enumerate(genes):
     s=support[g];members=set(s['shared_case_ids'].split(';'))
     if basis=='ORIGINAL_CASE_SUPPORT':members.update(filter(None,s[t+'_only_cases'].split(';')))
     nn=len(members);expected=np.array([1/(nn-int(case in members)-4) for case in caseids]);assert np.max(abs(NR[k]-expected))<1e-14
     assert abs(base[k]-float(gm[g]['partial_r2']))<1e-14
    for endpoint in ['raw','null_excess']:
     vals=base if endpoint=='raw' else base-np.array([float(gm[g]['null_reference']) for g in genes]);th=(F if endpoint=='raw' else F-NR).mean(0)
     e=next(x for x in estimates if x['basis']==basis and x['representation']==t and x['endpoint']==endpoint);computed=ci(float(vals.mean()),th)
     assert abs(float(e['mean'])-vals.mean())<1e-14 and abs(float(e['se'])-computed['se'])<1e-14
     assert abs(float(e['negative_fraction'])-np.mean(vals<0))<1e-14
    dd=[x for x in diag if x['basis']==basis and x['representation']==t];assert len(dd)==len(caseids) and all(int(x['n_refits'])==int(x['n_success'])==3116 for x in dd)
    checks.append(dict(cancer=c,representation=t,basis=basis,n_genes=3116,n_deletions=len(caseids),n_gene_refits=F.size,actual_df_reference_check='PASS',fixed_denominator_check='PASS',negative_excess_retained='PASS',saved_matrix_estimate_and_SE_check='PASS'))
 write(O/'qc/INDEPENDENT_OUTPUT_CHECKS.tsv',checks)
 print('INDEPENDENT_OUTPUT_CHECKS_PASS',len(checks),sum(x['n_gene_refits'] for x in checks),flush=True)
if __name__=='__main__':main()
