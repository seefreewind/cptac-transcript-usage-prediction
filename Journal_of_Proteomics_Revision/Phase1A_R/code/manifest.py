from pathlib import Path
import csv,hashlib,json
O=Path(__file__).resolve().parents[1]
required=['PHASE1A_R_EXECUTIVE_REPORT.md','PHASE1A_R_GATE_DECISIONS.tsv','S2_DS3116_MEMBERSHIP.tsv','EXCLUDED_GENE_AUDIT.tsv','S2_DS3116_CANCER_ESTIMATES.tsv','S2_DS3116_NULL_EXCESS.tsv','S2_DS3116_META_ANALYSIS.tsv','S2_DS3116_JACKKNIFE_DIAGNOSTICS.tsv','S2_COMPARISON_REPORT.md','PHASE1B_RECOMMENDATION.md']
assert all((O/n).is_file() and (O/n).stat().st_size>0 for n in required)
assert (O/'manifests/after_PASS.json').exists()
plan=json.loads((O/'config/frozen_plan.json').read_text());assert hashlib.sha256((O/'S2_DS3116_MEMBERSHIP.tsv').read_bytes()).hexdigest()==plan['membership_sha256']
rows=[]
for p in sorted(O.rglob('*')):
 if not p.is_file() or p.name.startswith('._') or '__pycache__' in p.parts or p.name=='SHA256_MANIFEST.tsv':continue
 h=hashlib.sha256(p.read_bytes()).hexdigest();rows.append(dict(relative_path=str(p.relative_to(O)),sha256=h,bytes=p.stat().st_size))
with (O/'SHA256_MANIFEST.tsv').open('w',newline='') as f:
 w=csv.DictWriter(f,['relative_path','sha256','bytes'],delimiter='\t');w.writeheader();w.writerows(rows);w.writerow(dict(relative_path='SHA256_MANIFEST.tsv',sha256='SELF_EXCLUDED',bytes='NA'))
assert len(rows)>100
# Re-read the completed manifest and verify every non-self payload.
with (O/'SHA256_MANIFEST.tsv').open() as f:verify=list(csv.DictReader(f,delimiter='\t'))
assert len(verify)==len(rows)+1
for x in verify:
 if x['sha256']=='SELF_EXCLUDED':continue
 assert hashlib.sha256((O/x['relative_path']).read_bytes()).hexdigest()==x['sha256']
print('SHA256_MANIFEST_VERIFIED',len(rows),'payloads',flush=True)
