from pathlib import Path
import csv,gzip,hashlib,json
O=Path(__file__).resolve().parents[1]; P=O.parent/'Phase1A'
def read(p):
 with (gzip.open(p,'rt') if p.suffix=='.gz' else p.open()) as f:return list(csv.DictReader(f,delimiter='\t'))
strict={r['gene_id'] for r in read(P/'results/GENE_SUPPORT_MEMBERSHIP.tsv.gz') if r['strict20']=='1'}
assert len(strict)==3126
records=read(P/'results/JACKKNIFE_FAILURE_RECORDS.tsv.gz')
fail={r['gene_id'] for r in records if r['gene_id'] in strict and r['representation'] in 'AB'}
flags={}; combos={}
for r in read(P/'results/NULL_EXCESS_GENE_LEVEL.tsv.gz'):
 if r['gene_id'] not in strict:continue
 g=r['gene_id']; flags.setdefault(g,[]).append(r['predictor_stable']=='1' and r['n_unified_delete_failures']=='0')
 combos.setdefault(g,set()).add((r['cancer'],r['representation']))
assert all(len(flags[g])==20 and len(combos[g])==20 for g in strict)
ds={g for g in strict if all(flags[g])}
assert len(ds)==3116 and len(fail)==10 and strict-ds==fail, 'EXACT_3116_NOT_RECONSTRUCTED'
out=O/'S2_DS3116_MEMBERSHIP.tsv'
assert not out.exists(), 'FROZEN_MEMBERSHIP_ALREADY_EXISTS'
with out.open('w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['gene_id','in_original_S2','historical_full_fit_combinations','historical_all_deletions_pass_combinations','selection_basis'])
 for g in sorted(ds):w.writerow([g,1,20,20,'NUMERICAL_ESTIMABILITY_ONLY'])
plan=dict(estimand='S2_DS3116',label='POST_HOC_NUMERICAL_STABILITY_SENSITIVITY',n_genes=3116,original_S2_n=3126,excluded=sorted(fail),membership_sha256=hashlib.sha256(out.read_bytes()).hexdigest(),canonical_gene_list_sha256=hashlib.sha256(('\n'.join(sorted(ds))+'\n').encode()).hexdigest(),freeze_stage='Before any Phase1A_R effect-summary recomputation',selection_inputs=['Original S2 membership','Full fit status','Predictor-only deletion stability flag','Unified full deletion failure count'],selection_excludes=['partial R2 magnitude','p value','effect direction','null-excess'],rule='Intersection of numerical full-fit and all-deletion success across all20 combinations; no recursive pruning',denominator=3116,jackknife='All3116 refitted for every active case deletion, including unchanged support',null_reference='1/(actual_n-rank_M1+1)',CI='t(N_active_cases-1), delete-one-case Jackknife',meta='10-cancer REML; original Hartung-Knapp t9 CI; t8 PI',shared_case='Separately labeled common-case sensitivity with same3116; no further removal',selection_uncertainty_accounted=False,manuscript_changes=False,archive_update=False,date='2026-11-28')
(O/'config/frozen_plan.json').write_text(json.dumps(plan,indent=2))
print(json.dumps(plan,indent=2))
