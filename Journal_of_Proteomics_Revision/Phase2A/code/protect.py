from core import *
def main(mode):
 if mode=='before':
  expected={r['path']:r['sha256'] for r in read(PREV/'manifests/HISTORY_BEFORE.tsv')}
  for r in read(PREV/'SHA256_MANIFEST.tsv'):
   if r['sha256']!='SELF_EXCLUDED':expected[str(PREV/r['relative_path'])]=r['sha256']
  expected[str(PREV/'SHA256_MANIFEST.tsv')]=sha(PREV/'SHA256_MANIFEST.tsv')
  ledger=common.load_ledger(R/'phase0_5/SHA256SUMS')
  for c in C:
   for layer in ['rna_gene','rna_isoform','protein','cnv','phenotype']:
    p=common.acquisition_path(c,layer);expected[str(p)]=common.REPAIRED_SHA.get((c,layer),ledger.get(str(common.historical_path(c,layer).relative_to(R))))
  for p in [R/'phase1a/code/common.py',R/'phase1a/code/run_phase1a.py',R/'phase1a/code/models.py',R/'phase1a/manifests/frozen_principal_transcripts.csv']:
   if str(p) not in expected:expected[str(p)]=sha(p)
 else:expected={r['path']:r['sha256'] for r in read(O/'manifests/HISTORY_BEFORE.tsv')}
 rows=[]
 for name,h in expected.items():
  p=Path(name);v=sha(p);rows.append(dict(path=name,sha256=v,expected_sha256=h,status='PASS' if h==v else 'FAIL',bytes=p.stat().st_size))
 write(O/'manifests'/f'HISTORY_{mode.upper()}.tsv',rows);assert all(r['status']=='PASS' for r in rows)
 g=sorted(membership());assert len(g)==3116 and sha(J/'Phase1A_R/S2_DS3116_MEMBERSHIP.tsv')=='b8f5c7505d333820f37b3cbcc8a1d2310a082077e0baff2514df49dae0a03206' and hashlib.sha256(('\n'.join(g)+'\n').encode()).hexdigest()=='a18942db86d91d3e4f14445e62c0e17dbba03a297b09ed942e6a15c41f09a213'
 atomic(O/'manifests'/f'{mode}_PASS.json',dict(status='PASS',entries=len(rows)));print(mode,len(rows),'PASS',flush=True)
if __name__=='__main__':main(sys.argv[1])
