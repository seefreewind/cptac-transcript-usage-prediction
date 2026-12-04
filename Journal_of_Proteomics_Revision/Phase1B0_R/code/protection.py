from base import *
sys.path.insert(0,str(R/'phase1a/code'));import common
def main():
 after=[]
 for x in read(O/'manifests/PREDICTOR_INPUTS_BEFORE.tsv'):
  p=Path(x['path']);assert 'proteomics_gene_abundance' not in str(p);h=sha(p);after.append({**x,'sha256_after':h,'status':'PASS' if h==x['sha256_before'] else 'FAIL'})
 assert len(after)==30 and all(x['status']=='PASS' for x in after);write(O/'manifests/PREDICTOR_INPUTS_AFTER.tsv',after)
 expected={x['path']:x['sha256'] for x in read(A/'manifests/historical_after.tsv')};extra=[]
 for p in [R/'phase1a/code/common.py',R/'phase1a/code/run_phase1a.py',R/'phase1a/code/models.py',common.GTF,R/'phase1a/manifests/frozen_principal_transcripts.csv']:
  h=sha(p);assert h==expected[str(p)];extra.append(dict(path=str(p),sha256=h,status='PASS'))
 assert sha(common.GTF)==common.GTF_SHA
 tx,principal,rule=common.load_annotation();frozen=list(csv.DictReader((R/'phase1a/manifests/frozen_principal_transcripts.csv').open()));mapping={x['gene_id']:x for x in frozen};genes=[x['gene_id'] for x in read(A/'S2_DS3116_MEMBERSHIP.tsv')]
 assert all(principal[g]==mapping[g]['principal_transcript_id'] and rule[g]==mapping[g]['principal_rule'] for g in genes)
 write(O/'qc/ANNOTATION_AND_SOURCE_CHECKS.tsv',extra)
 old=json.loads((P/'config/FROZEN_PLAN.json').read_text());assert sha(P/'config/FROZEN_PLAN.json')==(P/'config/FROZEN_PLAN.sha256').read_text().strip();config_hashes={str(p.relative_to(P)):sha(p) for p in (P/'config').rglob('*') if p.is_file() and not p.name.startswith('._')}
 dev=read(P/'results/DEVELOPMENT_CALIBRATION.tsv');qual=[x for x in read(P/'SYNTHETIC_NULL_CALIBRATION.tsv') if x['stage']=='QUALIFICATION'];counts={method:sum(x['status']!='PASS' for x in dev if x['method']==method) for method in old['methods']};assert list(counts.values())==[3,6,4,6] and len(qual)==26 and all(x['status']=='PASS' for x in qual)
 (O/'qc/HISTORICAL_CONFIGURATION_AUDIT.json').write_text(json.dumps(dict(status='PASS',all_B0_config_hashes=config_hashes,old_master_seed=old['seed'],development_seed_domain=20,independent_qualification_seed_domain=30,alternative_seed_domain=40,original_problem_seed_domain=601,original_rank_rule='max(n,p)*eps*smax',historical_development_failures=counts,historical_independent_validation_cells=26,historical_independent_validation_pass=26,principal_mapping_matches=3116,original_membership_sha256=sha(A/'S2_DS3116_MEMBERSHIP.tsv')),indent=2));print('PREDICTOR_AND_CONFIGURATION_PROTECTION_PASS',flush=True)
if __name__=='__main__':main()
