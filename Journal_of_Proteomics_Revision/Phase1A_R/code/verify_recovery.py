from pathlib import Path
import csv,gzip,json,hashlib
O=Path(__file__).resolve().parents[1];R=O.parents[1];P=O.parent/'Phase1A'
sets={}
for t in 'AB':
 with gzip.open(R/f'phase1a/results/primary_literal_{t}_gene_fits.tsv.gz','rt') as f:
  for x in csv.DictReader(f,delimiter='\t'):
   key=(x['cancer'],t);sets.setdefault(key,set())
   if x['fit_status']=='OK':sets[key].add(x['gene_id'])
strict=set.intersection(*sets.values());assert len(sets)==20 and len(strict)==3126
with (O/'S2_DS3116_MEMBERSHIP.tsv').open() as f:ds={x['gene_id'] for x in csv.DictReader(f,delimiter='\t')}
plan=json.loads((O/'config/frozen_plan.json').read_text())
assert strict-ds==set(plan['excluded']) and ds<=strict and len(ds)==3116
assert hashlib.sha256((O/'S2_DS3116_MEMBERSHIP.tsv').read_bytes()).hexdigest()==plan['membership_sha256']
result=dict(status='PASS',full_fit_combinations=20,original_strict_S2=3126,retained=3116,excluded=10,all_members_full_fit_success=True,two_membership_routes_equal=True,routes=['Intersection of per-gene all20 numerical stability flags','Independent strict all20 original full-fit intersection minus exact historical failing genes'],membership_sha256=plan['membership_sha256'],gene_list_sha256=plan['canonical_gene_list_sha256'])
(O/'qc/EXACT_MEMBERSHIP_RECOVERY.json').write_text(json.dumps(result,indent=2));print(json.dumps(result))
