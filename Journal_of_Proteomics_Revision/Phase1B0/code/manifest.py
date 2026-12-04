from engine import *
required=['PHASE1B0_EXECUTIVE_REPORT.md','WILD_BOOTSTRAP_METHOD_COMPARISON.tsv','SYNTHETIC_NULL_CALIBRATION.tsv','SYNTHETIC_ALTERNATIVE_POWER.tsv','CROSS_GENE_DEPENDENCE_VALIDATION.tsv','MISSINGNESS_VALIDATION.md','EMPIRICAL_NULL_FINAL_PROTOCOL.md','REAL_DATA_PILOT_RESOURCE_ESTIMATE.md','PHASE1B0_GATE_DECISIONS.tsv']
assert all((O/x).is_file() and (O/x).stat().st_size>0 for x in required)
assert all(x['status']=='PASS' for x in read(O/'qc/FINAL_INTEGRITY_CHECKS.tsv'))
rows=[]
for p in sorted(O.rglob('*')):
 if not p.is_file() or p.name.startswith('._') or '__pycache__' in p.parts or p.name=='SHA256_MANIFEST.tsv':continue
 rows.append(dict(relative_path=str(p.relative_to(O)),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size))
write(O/'SHA256_MANIFEST.tsv',rows+[dict(relative_path='SHA256_MANIFEST.tsv',sha256='SELF_EXCLUDED',bytes='NA')])
assert len(rows)>100
for x in read(O/'SHA256_MANIFEST.tsv'):
 if x['sha256']!='SELF_EXCLUDED':assert hashlib.sha256((O/x['relative_path']).read_bytes()).hexdigest()==x['sha256']
print('MANIFEST_VERIFIED',len(rows),'payloads',flush=True)
