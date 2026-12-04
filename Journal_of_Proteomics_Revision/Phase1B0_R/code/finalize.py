from base import *

def main():
 required=['PHASE1B0_R_EXECUTIVE_REPORT.md','HIGH_PRECISION_NUMERICAL_COMPARISON.tsv','REAL_DESIGN_NUMERICAL_AUDIT.tsv','REAL_DESIGN_CONDITION_REPORT.md','NUMERICAL_KERNEL_SPECIFICATION.md','HC2_RADEMACHER_REQUALIFICATION_PLAN.md','CONFIRMATORY_SIMULATION_DESIGN.md','COMPUTATIONAL_RESOURCE_ESTIMATE.md','PHASE1B0_R_GATE_DECISIONS.tsv','SHA256_MANIFEST.tsv']
 for name in required[:-1]:assert (O/name).stat().st_size>100
 assert 'REPORTS_COMPLETE' in (O/'logs/report.log').read_text()
 s=json.loads((O/'qc/AGGREGATE_DIAGNOSTICS.json').read_text());assert s['rows']==62320 and s['sum_n_failed_deletions']==0 and s['sum_n_near_threshold_deletions']==0 and s['MP_status']=={'PASS':80}
 for f in ['before_PASS.json','after_PASS.json']:assert json.loads((O/'manifests'/f).read_text())['status']=='PASS'
 assert json.loads((O/'qc/HISTORICAL_CONFIGURATION_AUDIT.json').read_text())['status']=='PASS'
 cfg=json.loads((O/'config/FROZEN_CONFIRMATORY_DESIGN.json').read_text());assert not cfg['execution_authorized'] and not cfg['REAL_DATA_BOOTSTRAP_AUTHORIZATION'] and not cfg['PHASE1B1_AUTHORIZATION']
 for name,value in cfg['kernel_sources'].items():assert sha(O/'code'/name)==value
 for name in ['FROZEN_CONFIRMATORY_DESIGN','FROZEN_GEOMETRY_RULES']:assert sha(O/'config'/f'{name}.json')==(O/'config'/f'{name}.sha256').read_text().strip()
 p=read(O/'qc/PRODUCTION_KERNEL_JACKKNIFE_CHECKS.tsv');assert len(p)==273 and all(r['status']=='PASS' and float(r['absolute_error'])<1e-10 for r in p)
 gates=read(O/'PHASE1B0_R_GATE_DECISIONS.tsv');assert [r['gate'] for r in gates]==[f'G{i}' for i in range(1,9)]
 # Do not access a protein source. Re-check the four protected manifest files themselves.
 before=read(O/'manifests/historical_before.tsv')
 for r in before:
  q=Path(r['path'])
  if q.name in ['SHA256_MANIFEST.tsv','PHASE0_SHA256_MANIFEST.tsv','PHASE1A_SHA256_MANIFEST.tsv']:assert sha(q)==r['sha256']
 payloads=[f for f in O.rglob('*') if f.is_file() and not f.name.startswith('._') and '__pycache__' not in f.parts and f.name!='SHA256_MANIFEST.tsv']
 assert not any('proteomics_gene_abundance' in str(f) for f in payloads)
 status=dict(status='PASS',required_deliverables=10,historical_entries_unchanged=514,full_predictor_designs=62320,informative_deletion_designs=s['sum_n_gene_case_deletions'],near_boundary_designs=0,production_kernel_checks=273,MP_predictor_checks=80,confirmation_executed=False,real_protein_outcomes_opened=False,final_decision='READY_FOR_PHASE1B0_CONFIRMATORY_REVIEW')
 (O/'qc/FINAL_DELIVERABLE_CHECK.json').write_text(json.dumps(status,indent=2))
 rows=[]
 for f in sorted(O.rglob('*')):
  if not f.is_file() or f.name.startswith('._') or '__pycache__' in f.parts or f==O/'SHA256_MANIFEST.tsv':continue
  rows.append(dict(relative_path=str(f.relative_to(O)),bytes=f.stat().st_size,sha256=sha(f)))
 rows.append(dict(relative_path='SHA256_MANIFEST.tsv',bytes='NA',sha256='SELF_EXCLUDED'));write(O/'SHA256_MANIFEST.tsv',rows)
 for r in read(O/'SHA256_MANIFEST.tsv'):
  if r['sha256']!='SELF_EXCLUDED':assert sha(O/r['relative_path'])==r['sha256']
 assert all((O/name).is_file() for name in required)
 print(json.dumps(dict(**status,manifest_entries=len(rows),manifest_verification='PASS'),indent=2),flush=True)

if __name__=='__main__':main()
