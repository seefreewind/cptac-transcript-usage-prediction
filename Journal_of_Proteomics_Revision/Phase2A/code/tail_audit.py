from core import *
import pandas as pd
def main():
 S=membership();rows=[];con=[]
 gm=pd.read_csv(O/'results/GENE_MEAN_ACROSS_REPEATS.tsv.gz',sep='\t')
 for key,a in gm[gm.support=='native'].groupby(['cancer','representation']):
  for branch,z in [('P',a),('S_historical3116',a[a.historical_S==1])]:
   z=z.dropna(subset=['delta_r2']);v=z.delta_r2.to_numpy();k=max(1,int(np.ceil(len(v)*.01)));pos=np.sort(v[v>0])[::-1];neg=np.sort(-v[v<0])[::-1];con.append(dict(cancer=key[0],representation=key[1],branch=branch,n_genes=len(v),mean_delta_r2=np.mean(v),median_delta_r2=np.median(v),minimum_delta_r2=np.min(v),maximum_delta_r2=np.max(v),positive_fraction=np.mean(v>0),top1pct_genes_positive_contribution_share=pos[:k].sum()/pos.sum() if pos.sum()>0 else np.nan,top1pct_genes_negative_contribution_share=neg[:k].sum()/neg.sum() if neg.sum()>0 else np.nan))
 for c in C:
  d=dict(np.load(O/'matrices'/f'{c}.npz'));gindex={g:i for i,g in enumerate(d['gene_ids'])};foldall=np.load(O/'config'/f'{c}_FOLDS.npy')
  for rep in range(10):
   df=pd.read_csv(O/'results'/f'{c}_R{rep:02d}_genes.tsv.gz',sep='\t');pred=np.load(O/'predictions'/f'{c}_R{rep:02d}.npz')['native_predictions'];folds=foldall[rep]
   for ti,t in enumerate('AB'):
    a=df[(df.support=='native')&(df.representation==t)].dropna(subset=['delta_r2']).nsmallest(2,'delta_r2')
    for r in a.itertuples():
     gi=gindex[r.gene_id];raw=d[t][gi];mask=d[t+'_mask'][gi]
     for fold in range(5):
      tr=mask&(folds!=fold);te=mask&(folds==fold);ok=te&np.isfinite(pred[ti,1,gi]);
      if not ok.any():continue
      rr=raw[tr];yy=d['Y'][gi,tr];mean=rr.mean(0);sd=rr.std(0);X=np.column_stack([np.ones(len(rr)),(rr-mean)/sd]);XT=np.column_stack([np.ones(ok.sum()),(raw[ok]-mean)/sd]);bb=np.linalg.lstsq(X,yy,rcond=max(X.shape)*EPS)[0];reference=XT@bb;stored=pred[ti,1,gi,ok];err=float(np.max(abs(reference-stored))/max(1,np.max(abs(stored))));assert err<=1e-7,(c,t,rep,r.gene_id,fold,err)
      X0=X[:,[0,1,3,4]];a0=np.linalg.lstsq(X0,X[:,2],rcond=max(X0.shape)*EPS)[0];rp=X[:,2]-X0@a0;rt=XT[:,2]-XT[:,[0,1,3,4]]@a0;ratio=float(np.max(abs(rt))/np.sqrt(np.mean(rp*rp)))
      rows.append(dict(cancer=c,representation=t,repeat=rep,gene_id=r.gene_id,historical_S=int(r.gene_id in S),gene_repeat_delta_r2=r.delta_r2,fold=fold,n_train=int(tr.sum()),n_test=int(ok.sum()),condition=float(np.linalg.cond(X)),train_P_min=float(rr[:,1].min()),train_P_max=float(rr[:,1].max()),test_P_min=float(raw[ok,1].min()),test_P_max=float(raw[ok,1].max()),P_residual_train_SD_raw=float(np.sqrt(np.mean(rp*rp))*sd[1]),max_test_P_residual_over_train_SD=ratio,max_absolute_prediction=float(np.max(abs(stored))),independent_SVD_relative_prediction_error=err,status='PASS_RETAINED_UNTRIMMED'))
  print('TAIL_CHECKED',c,flush=True)
 write(O/'qc/GENE_GAIN_LOSS_CONCENTRATION.tsv',con);write(O/'qc/EXTREME_LOSS_PREDICTION_NUMERICAL_AUDIT.tsv',rows);atomic(O/'qc/TAIL_AUDIT_PASS.json',dict(status='PASS',fold_checks=len(rows),criterion='Two most negative native gene-repeat deltas per combination; no exclusion or refit replacement'))
if __name__=='__main__':main()
