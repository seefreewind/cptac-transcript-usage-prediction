from pathlib import Path
import csv,hashlib,json,sys
O=Path(__file__).resolve().parents[1];R=O.parents[1]
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
mode=sys.argv[1];rows=[]
if mode=='before':
 source=list(csv.DictReader((R/'Journal_of_Proteomics_Revision/Phase0/evidence/historical_sha256_before.tsv').open(),delimiter='\t'))
 for x in source:
  p=Path(x['path']);v=sha(p);assert v==x['sha256'],str(p);rows.append(dict(path=str(p),sha256=v,bytes=p.stat().st_size))
 for p in sorted((R/'Journal_of_Proteomics_Revision/Phase0').rglob('*')):
  if p.is_file() and not p.name.startswith('._'):rows.append(dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size))
else:
 for x in csv.DictReader((O/'manifests/historical_before.tsv').open(),delimiter='\t'):
  v=sha(Path(x['path']));rows.append(dict(path=x['path'],sha256=v,bytes=Path(x['path']).stat().st_size,status='PASS' if v==x['sha256'] else 'FAIL'))
with (O/f'manifests/historical_{mode}.tsv').open('w') as f:
 w=csv.DictWriter(f,rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
assert all(x.get('status','PASS')=='PASS' for x in rows)
print(mode,len(rows),'PASS',flush=True)
