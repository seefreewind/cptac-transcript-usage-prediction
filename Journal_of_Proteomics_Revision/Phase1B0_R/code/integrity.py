from pathlib import Path
import csv,json,hashlib,sys
O=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
mode=sys.argv[1];expected={}
if mode=='before':
 for phase,name in [('Phase0','PHASE0_SHA256_MANIFEST.tsv'),('Phase1A','PHASE1A_SHA256_MANIFEST.tsv'),('Phase1A_R','SHA256_MANIFEST.tsv'),('Phase1B0','SHA256_MANIFEST.tsv')]:
  folder=O.parent/phase
  for x in read(folder/name):
   if x['sha256']!='SELF_EXCLUDED':expected[str(folder/x['relative_path'])]=x['sha256']
  expected[str(folder/name)]=None
else:expected={x['path']:x['sha256'] for x in read(O/'manifests/historical_before.tsv')}
rows=[]
for name,h in expected.items():
 p=Path(name);v=sha(p);rows.append(dict(path=name,sha256=v,bytes=p.stat().st_size,status='PASS' if h is None or h==v else 'FAIL'))
with (O/f'manifests/historical_{mode}.tsv').open('w',newline='') as f:
 w=csv.DictWriter(f,rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
assert len(rows)==514 and all(x['status']=='PASS' for x in rows)
(O/f'manifests/{mode}_PASS.json').write_text(json.dumps(dict(files=len(rows),status='PASS',scope='Four phase scientific payload manifests; no raw protein file opened')))
print(mode,len(rows),'PASS',flush=True)
