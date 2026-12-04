from core import *
import pandas as pd
x=pd.read_csv(O/'qc/EXTREME_LOSS_PREDICTION_NUMERICAL_AUDIT.tsv',sep='\t').sort_values('max_absolute_prediction',ascending=False).iloc[0];c=x.cancer;t=x.representation;rep=int(x['repeat']);fold=int(x.fold);d=dict(np.load(O/'matrices'/f'{c}.npz'));gi=list(d['gene_ids']).index(x.gene_id);labels=np.load(O/'config'/f'{c}_FOLDS.npy')[rep];mask=d[t+'_mask'][gi];tr=mask&(labels!=fold);te=mask&(labels==fold);raw=d[t][gi];mean=raw[tr].mean(0);sd=raw[tr].std(0);X=np.column_stack([np.ones(tr.sum()),(raw[tr]-mean)/sd]);XT=np.column_stack([np.ones(te.sum()),(raw[te]-mean)/sd]);stored=np.load(O/'predictions'/f'{c}_R{rep:02d}.npz')['native_predictions']['AB'.index(t),1,gi,te]
with mp.workdps(100):
 M=mp.matrix(X.tolist());b=mp.qr_solve(M,mp.matrix(d['Y'][gi,tr].tolist()))[0];ref=np.array([float(v) for v in mp.matrix(XT.tolist())*b])
error=float(np.max(abs(stored-ref))/max(1,np.max(abs(ref))));assert error<1e-7
write(O/'qc/HIGH_PRECISION_EXTREME_PREDICTION.tsv',[dict(cancer=c,representation=t,repeat=rep,fold=fold,gene_id=x.gene_id,n_train=int(tr.sum()),n_test=int(te.sum()),condition=float(np.linalg.cond(X)),reference_precision_digits=100,max_absolute_prediction=float(np.max(abs(ref))),max_relative_prediction_difference=error,status='PASS_NO_PREDICTION_REPLACEMENT')]);print('HIGH_PRECISION_TAIL_PASS',error)
