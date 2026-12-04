from context import *
def main(mode):
 if mode=='before':
  expected={r['path']:r['sha256'] for r in read(PREV/'manifests/historical_before.tsv')}
  for r in read(PREV/'SHA256_MANIFEST.tsv'):
   if r['sha256']!='SELF_EXCLUDED':expected[str(PREV/r['relative_path'])]=r['sha256']
  expected[str(PREV/'SHA256_MANIFEST.tsv')]=sha(PREV/'SHA256_MANIFEST.tsv')
  for r in read(PREV/'manifests/PREDICTOR_INPUTS_BEFORE.tsv'):expected[r['path']]=r['sha256_before']
  for r in read(PREV/'qc/ANNOTATION_AND_SOURCE_CHECKS.tsv'):
   # Exact schema is checked separately by the historical protected manifest.
   if 'path' in r and 'sha256' in r:expected[r['path']]=r['sha256']
 else:expected={r['path']:r['sha256'] for r in read(O/'manifests/HISTORY_BEFORE.tsv')}
 rows=[]
 for name,h in expected.items():
  p=Path(name);assert 'proteomics_gene_abundance' not in name;v=sha(p);rows.append(dict(path=name,sha256=v,expected_sha256=h,status='PASS' if v==h else 'FAIL',bytes=p.stat().st_size))
 write(O/'manifests'/f'HISTORY_{mode.upper()}.tsv',rows)
 assert all(r['status']=='PASS' for r in rows)
 genes=[r['gene_id'] for r in read(AR/'S2_DS3116_MEMBERSHIP.tsv')]
 assert len(genes)==len(set(genes))==3116
 assert sha(AR/'S2_DS3116_MEMBERSHIP.tsv')=='b8f5c7505d333820f37b3cbcc8a1d2310a082077e0baff2514df49dae0a03206'
 assert hashlib.sha256(('\n'.join(sorted(genes))+'\n').encode()).hexdigest()=='a18942db86d91d3e4f14445e62c0e17dbba03a297b09ed942e6a15c41f09a213'
 for name,h in CFG['kernel_sources'].items():assert sha(PREV/'code'/name)==h
 assert sha(OLD/'code/engine.py')==CFG['old_scenario_source_sha256']
 assert sha(PREV/'config/FROZEN_CONFIRMATORY_DESIGN.json')=='4d76ba3a2de8c1921b64d5ed2810ce58f2af93379d06bb66866c2371bb1e1c14'
 atomic_json(O/'manifests'/f'{mode}_PASS.json',dict(status='PASS',entries=len(rows),members=3116,no_protein_outcomes=True));print(mode,len(rows),'PASS',flush=True)
if __name__=='__main__':main(sys.argv[1])
