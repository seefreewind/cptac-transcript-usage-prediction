from context import *
def main():
 status=json.loads((O/'results/FINAL_STATUS.json').read_text());contract=json.loads((O/'config/EXECUTION_CONTRACT.json').read_text());assert sha(O/'config/EXECUTION_CONTRACT.json')==(O/'config/EXECUTION_CONTRACT.sha256').read_text().strip()
 for name,h in contract['source_sha256'].items():assert sha(O/'code'/name)==h
 analysis=json.loads((O/'config/ANALYSIS_SOURCE_FREEZE.json').read_text())
 for name,h in analysis['source_sha256'].items():assert sha(O/'code'/name)==h
 assert json.loads((O/'qc/PREFLIGHT_PASS.json').read_text())['fingerprint']==fingerprint()
 for row in read(O/'config/SYNTHETIC_DESIGN_MANIFEST.tsv'):assert sha(Path(row['path']))==row['sha256']
 checks=[];total=0
 for f in sorted((O/'checkpoints').glob('*.json')):
  if f.name.startswith('._'):continue
  ck=json.loads(f.read_text());tab=f.with_suffix('.tsv');p=f.with_suffix('.npz');assert ck['fingerprint']==fingerprint_cached and sha(tab)==ck['table_sha256'] and sha(p)==ck['null_sha256']
  rows=read(tab);assert len(rows)==100
  with np.load(p) as z:
   for t in 'AB':
    r=sorted([r for r in rows if r['representation']==t],key=lambda r:int(r['outer']));bs=z[t];assert bs.shape==(50,1999)
    obs=np.array([float(x['observed']) for x in r]);count=np.sum(bs>=obs[:,None],axis=1);pv=(1+count)/2000
    assert np.array_equal(pv,np.array([float(x['p_empirical']) for x in r]))
    assert np.array_equal((pv<=.05).astype(int),np.array([int(x['rejected']) for x in r]))
    assert np.max(abs(bs.mean(1)-np.array([float(x['null_mean']) for x in r])))<1e-15
    q=np.quantile(bs,[.025,.975],axis=1);coverage=(q[0]<=obs)&(obs<=q[1]);assert np.array_equal(coverage.astype(int),np.array([int(x['central95_covered']) for x in r]))
    total+=len(r);checks.append(dict(scenario=ck['scenario'],first=ck['first'],representation=t,outer_verified=len(r),inner_verified=bs.size,status='PASS'))
 write(O/'qc/INDEPENDENT_RESULT_RECONSTRUCTION.tsv',checks)
 rows=read(O/'CONFIRMATORY_NULL_DISTRIBUTIONS.tsv');assert len(rows)==total
 cells=read(O/'CONFIRMATORY_CELL_RESULTS.tsv');assert len(cells)==26
 if status['PHASE1B0_C_STATUS']=='COMPLETED':assert total==52000 and len(checks)==1040 and all(int(x['outer_completed'])==2000 for x in cells)
 before=read(O/'manifests/HISTORY_BEFORE.tsv');after=read(O/'manifests/HISTORY_AFTER.tsv');assert len(before)==len(after)==657 and all(x['status']=='PASS' for x in before+after)
 assert {r['path']:r['sha256'] for r in before}=={r['path']:r['sha256'] for r in after}
 required=['PHASE1B0_C_EXECUTIVE_REPORT.md','PHASE1B0_C_GATE_DECISIONS.tsv','CONFIRMATORY_CELL_RESULTS.tsv','CONFIRMATORY_NULL_DISTRIBUTIONS.tsv','MONTE_CARLO_PRECISION_REPORT.md','PAIRED_AB_CALIBRATION.tsv','HISTORICAL_CONFIRMATORY_COMPARISON.tsv','FULL_TARGET_VALIDATION_GAP_REPORT.md','MINIMAL_FULL_TARGET_VALIDATION_PROPOSAL.md','PHASE1B0_C_RESOURCE_REPORT.md','HISTORICAL_ASSET_INTEGRITY_REPORT.md']
 assert all((O/f).stat().st_size>100 for f in required)
 atomic_json(O/'qc/FINAL_DELIVERABLE_VALIDATION.json',dict(status='PASS',required_deliverables=12,extra_pre_execution_validation=True,outer_results_reconstructed=total,protected_assets=657,full_target_simulation=False,real_outcome_bootstrap=False,decision=status['PHASE1B0_C_DECISION']))
 # All writers must be closed before hashing logs and scientific payloads.
 records=[]
 for p in sorted(O.rglob('*')):
  if p.is_file() and not p.name.startswith('._') and '__pycache__' not in p.parts and p!=O/'SHA256_MANIFEST.tsv':records.append(dict(relative_path=str(p.relative_to(O)),bytes=p.stat().st_size,sha256=sha(p)))
 records.append(dict(relative_path='SHA256_MANIFEST.tsv',bytes='NA',sha256='SELF_EXCLUDED'));write(O/'SHA256_MANIFEST.tsv',records)
 for r in read(O/'SHA256_MANIFEST.tsv'):
  if r['sha256']!='SELF_EXCLUDED':assert sha(O/r['relative_path'])==r['sha256']
 print(json.dumps(dict(status='PASS',manifest_entries=len(records),outer_reconstructed=total,decision=status['PHASE1B0_C_DECISION']),indent=2),flush=True)
if __name__=='__main__':
 fingerprint_cached=fingerprint();main()
