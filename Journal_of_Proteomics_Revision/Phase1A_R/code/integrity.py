from pathlib import Path
import csv, hashlib, sys, json
O=Path(__file__).resolve().parents[1]; R=O.parents[1]; P=O.parent/'Phase1A'
def read(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
mode=sys.argv[1]; rows=[]
if mode=='before':
 expected={x['path']:x['sha256'] for x in read(P/'manifests/historical_after.tsv')}
 for phase,manifest in [('Phase0','PHASE0_SHA256_MANIFEST.tsv'),('Phase1A','PHASE1A_SHA256_MANIFEST.tsv')]:
  folder=O.parent/phase
  for x in read(folder/manifest):
   if x['sha256']!='SELF_EXCLUDED':expected[str(folder/x['relative_path'])]=x['sha256']
  for p in folder.rglob('*'):
   if p.is_file() and not p.name.startswith('._') and '__pycache__' not in p.parts:expected.setdefault(str(p),None)
else:expected={x['path']:x['sha256'] for x in read(O/'manifests/historical_before.tsv')}
for name,expected_sha in expected.items():
 p=Path(name); actual=sha(p)
 status='PASS' if expected_sha is None or expected_sha==actual else 'FAIL'
 rows.append(dict(path=name,sha256=actual,bytes=p.stat().st_size,status=status,expected_sha256=expected_sha or 'NEW_BASELINE'))
with (O/f'manifests/historical_{mode}.tsv').open('w') as f:
 w=csv.DictWriter(f,rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
assert len(rows)>2500 and all(x['status']=='PASS' for x in rows), 'HISTORICAL_HASH_MISMATCH'
(O/f'manifests/{mode}_PASS.json').write_text(json.dumps(dict(files=len(rows),status='PASS')))
print(mode,len(rows),'PASS',flush=True)
