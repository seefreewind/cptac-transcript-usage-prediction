from core import *
required=['CV_SPLIT_MEMBERSHIP.tsv.gz','TRAINING_ELIGIBILITY.tsv.gz','CV_PAIRED_PREDICTIONS.tsv.gz','CV_GENE_LEVEL_RESULTS.tsv.gz','CV_CANCER_LEVEL_RESULTS.tsv','CV_POOLED_DESCRIPTIVE_RESULTS.tsv','CV_AB_COMMON_SUPPORT.tsv','CV_FAILURE_RECORDS.tsv.gz','CV_REPEAT_STABILITY.tsv','IN_SAMPLE_OUT_OF_SAMPLE_COMPARISON.tsv','HISTORICAL_SET_SENSITIVITY.tsv','PHASE2A_EXECUTIVE_REPORT.md','PHASE2A_FROZEN_CV_PROTOCOL.md','PHASE2A_GATE_DECISIONS.tsv','DATA_LEAKAGE_AUDIT.md','PREDICTIVE_VALUE_SCIENTIFIC_REPORT.md','JOP_PUBLICATION_POTENTIAL_REVIEW.md','PHASE2A_RESOURCE_REPORT.md','HISTORICAL_ASSET_INTEGRITY_REPORT.md','PREDICTION_STORAGE_SCHEMA.md']
for name in required:assert (O/name).is_file() and (O/name).stat().st_size>0,name
assert json.loads((O/'qc/FINAL_DELIVERABLE_VALIDATION.json').read_text())['status']=='PASS'
exclude={'SHA256_MANIFEST.tsv','PHASE2A_DELIVERABLE_MANIFEST.tsv'}
paths=sorted(p for p in O.rglob('*') if p.is_file() and not p.name.startswith('._') and '__pycache__' not in p.parts and p.name not in exclude)
rows=[]
for p in paths:
 rel=str(p.relative_to(O));role='REPORT' if p.suffix=='.md' else 'PREDICTION_SHARD' if rel.startswith('predictions/') else 'INPUT_MATRIX' if rel.startswith('matrices/') else 'SOURCE_CODE' if rel.startswith('code/') else 'INTERNAL_REVIEW_FIGURE' if rel.startswith('figures/') else 'AUDIT_OR_ANALYSIS_DATA'
 rows.append(dict(relative_path=rel,sha256=sha(p),bytes=p.stat().st_size,role=role,requested_deliverable=int(rel in required)))
write(O/'PHASE2A_DELIVERABLE_MANIFEST.tsv',rows+[dict(relative_path='PHASE2A_DELIVERABLE_MANIFEST.tsv',sha256='SELF_EXCLUDED',bytes='NA',role='DELIVERABLE_INDEX',requested_deliverable=1),dict(relative_path='SHA256_MANIFEST.tsv',sha256='CROSS_MANIFEST_REFERENCE_EXCLUDED',bytes='NA',role='CHECKSUM_MANIFEST',requested_deliverable=1)])
m=O/'PHASE2A_DELIVERABLE_MANIFEST.tsv';write(O/'SHA256_MANIFEST.tsv',[{k:r[k] for k in ['relative_path','sha256','bytes']} for r in rows]+[dict(relative_path=m.name,sha256=sha(m),bytes=m.stat().st_size),dict(relative_path='SHA256_MANIFEST.tsv',sha256='SELF_EXCLUDED',bytes='NA')])
# Independent read-back: every listed payload exists and matches; manifests never recurse into their own hashes.
checked=0
for r in read(O/'SHA256_MANIFEST.tsv'):
 if r['sha256']=='SELF_EXCLUDED':continue
 p=O/r['relative_path'];assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'],r['relative_path'];checked+=1
assert checked==len(paths)+1
print(json.dumps(dict(status='MANIFEST_READBACK_PASS',hashed_files=checked,requested_files_verified=len(required)+2,total_payload_GiB=sum(p.stat().st_size for p in paths)/1024**3),indent=2))
