from core import *
import pandas as pd
def main():
 S=membership();genes=[];cases=[];eligstats=[];numbranches=[];support=[]
 for c in C:
  d=dict(np.load(O/'matrices'/f'{c}.npz'));n=len(d['case_ids']);counts=np.zeros((2,len(d['gene_ids']),n),np.int16)
  for rep in range(10):
   z=np.load(O/'predictions'/f'{c}_R{rep:02d}.npz');p=z['native_predictions'];counts+=np.isfinite(p[:,0])
   # All records retain exact train/test supports; audit disjointness and model pairing.
   a=pd.read_csv(O/'results'/f'{c}_R{rep:02d}_eligibility.tsv.gz',sep='\t',keep_default_na=False)
   assert all(int(x,16)&int(y,16)==0 for x,y in zip(a.train_case_bits,a.test_observed_case_bits))
   assert np.array_equal(np.isfinite(p[:,0]),np.isfinite(p[:,1]))
   cp=p.copy();cp[:,:,z['common_override_gene_indices']]=z['common_override_predictions'];assert np.array_equal(np.isfinite(cp[0,0]),np.isfinite(cp[1,0]));assert np.array_equal(np.isfinite(cp[:,0]),np.isfinite(cp[:,1]))
   for key,b in a.groupby(['support','representation']):eligstats.append(dict(cancer=c,repeat=rep,support=key[0],representation=key[1],n_gene_folds=len(b),M0_train_eligible=int(pd.to_numeric(b.M0_eligible).sum()),M1_train_eligible=int(pd.to_numeric(b.M1_eligible).sum()),no_observed_test_gene_folds=int((pd.to_numeric(b.n_test_observed)==0).sum()),n_ok_scoring_units=int((b.reason=='OK').sum())))
   for key,b in a.groupby(['kernel_branch','reason']):numbranches.append(dict(cancer=c,repeat=rep,kernel_branch=key[0],reason=key[1],n=len(b)))
  for ti,t in enumerate('AB'):
   for gi,g in enumerate(d['gene_ids']):
    if counts[ti,gi].sum()==0:genes.append(dict(cancer=c,representation=t,gene_id=g,historical_S=int(g in S),reason='NO_PAIRED_TEST_PREDICTIONS_IN_ANY_REPEAT',available_complete_cases=int(d[t+'_mask'][gi].sum())))
   for i,case in enumerate(d['case_ids']):cases.append(dict(cancer=c,representation=t,case_id=case,n_genes_ever_predicted=int((counts[ti,:,i]>0).sum()),total_gene_repeat_predictions=int(counts[ti,:,i].sum()),n_genes_complete=int(d[t+'_mask'][:,i].sum()),not_evaluable=int(counts[ti,:,i].sum()==0)))
  support.append(dict(cancer=c,n_candidate_gene_cases=len(d['gene_ids'])*n,n_A_complete=int(d['A_mask'].sum()),n_B_complete=int(d['B_mask'].sum()),n_shared_complete=int(d['AB_mask'].sum()),n_gene_case_mask_disagreements=int(np.sum(d['A_mask']!=d['B_mask'])),n_genes_mask_disagreement=int(np.any(d['A_mask']!=d['B_mask'],axis=1).sum())))
  print('COVERAGE_AUDITED',c,flush=True)
 write(O/'qc/NEVER_EVALUATED_GENES.tsv',genes);write(O/'qc/CASE_PREDICTION_COVERAGE.tsv',cases);write(O/'qc/TRAINING_QUALIFICATION_COUNTS.tsv',eligstats);write(O/'qc/NUMERICAL_BRANCH_COUNTS.tsv',numbranches);write(O/'qc/AB_INPUT_SUPPORT_COUNTS.tsv',support);atomic(O/'qc/PAIRED_SUPPORT_AUDIT_PASS.json',dict(status='PASS',batches=100,exact_train_test_disjoint=True,model_prediction_masks_identical=True,common_AB_masks_identical=True))
if __name__=='__main__':main()
