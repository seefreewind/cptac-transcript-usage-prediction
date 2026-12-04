from pathlib import Path
import csv,hashlib,json,sys
O=Path(__file__).resolve().parents[1];P=O.parent/'Phase1A_R'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
mode=sys.argv[1];rows=[]
if mode=='before':
 expected={str(P/x['relative_path']):x['sha256'] for x in csv.DictReader((P/'SHA256_MANIFEST.tsv').open(),delimiter='\t') if x['sha256']!='SELF_EXCLUDED'}
 expected[str(P/'SHA256_MANIFEST.tsv')]=None
else:expected={x['path']:x['sha256'] for x in csv.DictReader((O/'manifests/historical_before.tsv').open(),delimiter='\t')}
for name,h in expected.items():
 p=Path(name);v=sha(p);rows.append(dict(path=name,sha256=v,bytes=p.stat().st_size,status='PASS' if h is None or v==h else 'FAIL'))
with (O/f'manifests/historical_{mode}.tsv').open('w',newline='') as f:
 w=csv.DictWriter(f,rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
assert len(rows)==149 and all(x['status']=='PASS' for x in rows)
(O/f'manifests/{mode}_PASS.json').write_text(json.dumps(dict(files=len(rows),status='PASS')));print(mode,len(rows),'PASS',flush=True)
