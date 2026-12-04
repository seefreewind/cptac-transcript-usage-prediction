from util import *
mode=sys.argv[1]
if mode=='before':
 expected={r['path']:r['sha256'] for r in read(P/'manifests/HISTORY_AFTER.tsv')}
 for r in read(P/'SHA256_MANIFEST.tsv'):
  if r['sha256']!='SELF_EXCLUDED':expected[str(P/r['relative_path'])]=r['sha256']
 expected[str(P/'SHA256_MANIFEST.tsv')]=sha(P/'SHA256_MANIFEST.tsv')
 # Phase0 protocol is part of the actual reconstruction contract.
 q=O.parent/'Phase0/OUT_OF_SAMPLE_VALIDATION_PROTOCOL.md'
 if str(q) not in expected:expected[str(q)]=sha(q)
else:expected={r['path']:r['sha256'] for r in read(O/'manifests/HISTORY_BEFORE.tsv')}
rows=[]
for name,h in expected.items():
 p=Path(name);actual=sha(p);rows.append(dict(path=name,sha256=actual,expected_sha256=h,status='PASS' if h==actual else 'FAIL'))
write(O/'manifests'/f'HISTORY_{mode.upper()}.tsv',rows);assert all(x['status']=='PASS' for x in rows)
assert sha(O.parent/'Phase1A_R/S2_DS3116_MEMBERSHIP.tsv')=='b8f5c7505d333820f37b3cbcc8a1d2310a082077e0baff2514df49dae0a03206'
assert hashlib.sha256(('\n'.join(sorted(S))+'\n').encode()).hexdigest()=='a18942db86d91d3e4f14445e62c0e17dbba03a297b09ed942e6a15c41f09a213'
(O/'manifests'/f'{mode}_PASS.json').write_text(json.dumps(dict(status='PASS',entries=len(rows))))
print(mode,len(rows),'PASS',flush=True)
