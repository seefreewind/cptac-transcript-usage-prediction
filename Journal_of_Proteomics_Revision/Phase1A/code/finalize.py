from pathlib import Path
import csv,json,hashlib
O=Path(__file__).resolve().parents[1];R=O.parents[1]
post=list(csv.DictReader((O/'manifests/historical_after.tsv').open(),delimiter='\t'));assert post and all(x['status']=='PASS' for x in post)
summary=json.loads((O/'results/summary.json').read_text());required=['GENE_SUPPORT_MEMBERSHIP.tsv.gz','COMMON_GENE_CANCER_ESTIMATES.tsv','COMMON_GENE_JACKKNIFE_REPLICATES.tsv.gz','COMMON_GENE_META_ANALYSIS.tsv','COMMON_GENE_LOCO.tsv','MATCHED_AB_CASE_SUPPORT.tsv','HETEROGENEITY_COMPARISON.tsv','PAIRED_GENE_SET_CONTRASTS.tsv','CANCER_RANK_STABILITY.tsv','NULL_EXCESS_GENE_LEVEL.tsv.gz','NULL_EXCESS_CANCER_ESTIMATES.tsv','NULL_EXCESS_JACKKNIFE_REPLICATES.tsv.gz','NULL_EXCESS_META_ANALYSIS.tsv','NULL_EXCESS_LOCO.tsv','JACKKNIFE_FAILURE_RECORDS.tsv.gz','JACKKNIFE_METHOD_COMPARISON.tsv']
assert all((O/'results'/n).exists() for n in required)
for c in ['BRCA','CCRCC','COAD','GBM','HNSCC','LSCC','LUAD','OV','PDAC','UCEC']:
 ck=json.loads((O/'results'/f'{c}_checkpoint.json').read_text())
 for n,h in ck['payload_hashes'].items():assert hashlib.sha256((O/n).read_bytes()).hexdigest()==h
p=O/'reports/PHASE1A_EXECUTIVE_REPORT.md';p.write_text(p.read_text().replace('HISTORICAL_INTEGRITY = PENDING_POST_RUN_CHECK','HISTORICAL_INTEGRITY = PASS'))
report=f'''# Historical asset integrity

Before and after SHA256 checks passed for all {len(post)} protected historical assets, including the prior project, detected submission DOCX/XLSX and all Phase0 payloads. The Phase0 historical baseline manifest was verified against live bytes before fitting; Phase0 deliverables were added to the protected pre/post baseline and separately verified against their payload manifest during Phase1A. No historical file was altered by this task.

Scope excludes .git internal storage, AppleDouble sidecars and the new Phase1A directory. Full paths, sizes and hashes are recorded in manifests/historical_before.tsv and historical_after.tsv. There were no manuscript or public archive updates.
'''
(O/'reports/HISTORICAL_ASSET_INTEGRITY_REPORT.md').write_text(report)
files=sorted(p for p in O.rglob('*') if p.is_file() and not p.name.startswith('._') and '__pycache__' not in p.parts and p.name not in ['PHASE1A_DELIVERABLE_MANIFEST.tsv','PHASE1A_SHA256_MANIFEST.tsv'])
with (O/'PHASE1A_DELIVERABLE_MANIFEST.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['relative_path','bytes','category'])
 for p in files:w.writerow([str(p.relative_to(O)),p.stat().st_size,p.relative_to(O).parts[0]])
files.append(O/'PHASE1A_DELIVERABLE_MANIFEST.tsv')
with (O/'PHASE1A_SHA256_MANIFEST.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['relative_path','sha256'])
 for p in sorted(files):w.writerow([str(p.relative_to(O)),hashlib.sha256(p.read_bytes()).hexdigest()])
 w.writerow(['PHASE1A_SHA256_MANIFEST.tsv','SELF_EXCLUDED'])
print('FINAL_INTEGRITY_PASS',len(post),'protected assets; payload files',len(files));print('DECISION',summary['decision']);print('S2 CI blocked',summary['S2_blocked'])
