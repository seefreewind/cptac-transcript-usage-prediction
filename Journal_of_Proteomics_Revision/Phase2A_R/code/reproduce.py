from util import *
start=time.monotonic();assert (O/'manifests/before_PASS.json').exists();checks=[];reps=[];tops=[];worst=[];totals=[];maxerr=0;fullcount=0
out=gzip.open(O/'results/REPRODUCED_GENE_METRICS.tsv.gz','wt',compresslevel=1);first=True
for c in C:
 d=matrix(c);Y=d['Y'];foldall=np.load(P/'config'/f'{c}_FOLDS.npy');genes=d['gene_ids'];si=np.isin(genes,list(S))
 for rep in range(10):
  groups,z=shard(c,rep);old=pd.read_csv(P/'results'/f'{c}_R{rep:02d}_genes.tsv.gz',sep='\t');batcherrors=[]
  for su,(pr,storedmean,storedvar) in enumerate(groups):
   support=['native','common'][su]
   for ti,t in enumerate('AB'):
    finite=np.isfinite(pr[ti,0])&np.isfinite(pr[ti,1]);assert np.array_equal(np.isfinite(pr[ti,0]),np.isfinite(pr[ti,1]));mask=d[t+'_mask'] if su==0 else d['AB_mask'];assert np.all(~finite|mask)
    mean=np.full_like(Y,np.nan);var=np.full_like(Y,np.nan)
    for fold in range(5):
     tr=(foldall[rep]!=fold)[None,:]&mask;nn=tr.sum(1);my=np.divide(np.where(tr,Y,0).sum(1),nn,out=np.full(len(genes),np.nan),where=nn>0);vy=np.divide(np.where(tr,(Y-my[:,None])**2,0).sum(1),nn,out=np.full(len(genes),np.nan),where=nn>0);test=foldall[rep]==fold;mean[:,test]=my[:,None];var[:,test]=vy[:,None]
    assert np.allclose(mean[finite],storedmean[ti][finite],rtol=1e-10,atol=1e-10);assert np.allclose(var[finite],storedvar[ti][finite],rtol=1e-10,atol=1e-10)
    e0=np.where(finite,Y-pr[ti,0],0);e1=np.where(finite,Y-pr[ti,1],0);s0=np.einsum('ij,ij->i',e0,e0);s1=np.einsum('ij,ij->i',e1,e1);base=np.where(finite,(Y-mean)**2,0).sum(1);n=finite.sum(1);valid=(n>0)&(base>0);gain=np.divide(s0-s1,base,out=np.full(len(genes),np.nan),where=valid);std=np.divide(np.where(finite,(e0*e0-e1*e1)/var,0).sum(1),n,out=np.full(len(genes),np.nan),where=n>0)
    frame=pd.DataFrame(dict(cancer=c,repeat=rep,support=support,representation=t,gene_id=genes,n_test=n,sse0=np.where(n>0,s0,np.nan),sse1=np.where(n>0,s1,np.nan),baseline_sse=np.where(n>0,base,np.nan),delta_r2=gain,standardized_loss_increment=std))
    ref=old[(old.support==support)&(old.representation==t)].set_index('gene_id').loc[genes]
    for field in ['n_test','sse0','sse1','baseline_sse','delta_r2','standardized_loss_increment']:
     actual=frame[field].to_numpy();expected=ref[field].to_numpy();ok=np.isclose(actual,expected,rtol=1e-10,atol=1e-10,equal_nan=True)
     if not ok.all():
      bad=frame.loc[~ok].copy();bad['field']=field;bad['historical_value']=expected[~ok];write(O/'PRIMARY_PREDICTIVE_METRIC_REPRODUCTION.tsv',bad);raise RuntimeError('INDEPENDENT_METRIC_MISMATCH_STOP_PUBLICATION_REVIEW')
     err=np.nanmax(abs(actual-expected)) if np.isfinite(actual).any() else 0;batcherrors.append(err)
    frame.to_csv(out,sep='\t',index=False,header=first,na_rep='NA');first=False;fullcount+=len(frame)
    for branch,select in [('P',np.ones(len(genes),bool)),('S_fixed3116',si),('S_available_descriptive',si)]:
     good=valid&select;v=gain[good];qualified=branch!='S_fixed3116' or good.sum()==3116;r=dict(cancer=c,repeat=rep,support=support,representation=t,branch=branch,n_candidate_genes=int(select.sum()),n_primary_genes=int(good.sum()),delta_r2=float(v.mean()) if len(v) and qualified else np.nan,positive_fraction=float(np.mean(v>0)) if len(v) else np.nan,negative_fraction=float(np.mean(v<0)) if len(v) else np.nan)
     for q in [.01,.05,.25,.5,.75,.95,.99]:r[f'q{int(q*100):02}']=float(np.quantile(v,q)) if len(v) else np.nan
     r['mean_gene_test_coverage_full_frame']=float(np.mean(n[select]/Y.shape[1]));r['mean_gene_test_coverage_among_observed']=float(np.nanmean(np.divide(n[select],mask[select].sum(1),out=np.full(select.sum(),np.nan),where=mask[select].sum(1)>0)));r['standardized_loss_increment']=float(np.nanmean(std[select])) if qualified else np.nan
     r['delta_mse']=float(np.nanmean(np.divide(s0-s1,n,out=np.full(len(n),np.nan),where=n>0)[select]));r['delta_rmse']=float(np.nanmean((np.sqrt(np.divide(s0,n,out=np.full(len(n),np.nan),where=n>0))-np.sqrt(np.divide(s1,n,out=np.full(len(n),np.nan),where=n>0)))[select]));r['delta_mae']=float(np.nanmean(np.divide((abs(e0)-abs(e1)).sum(1),n,out=np.full(len(n),np.nan),where=n>0)[select]));reps.append(r)
    if ti==0:
     vframe=frame[valid].copy();vframe['gene_index']=np.flatnonzero(valid);vframe['eligible_genes_in_repeat']=int(valid.sum());vframe['weight_in_pooled_mean']=1/(100*valid.sum());vframe['weighted_contribution']=vframe.delta_r2/(100*valid.sum());vframe['historical_S']=np.isin(vframe.gene_id,list(S)).astype(int);tops.append(vframe.nsmallest(100,'weighted_contribution'));worst.append(vframe.nsmallest(1,'weighted_contribution'))
     totals.append(dict(cancer=c,repeat=rep,support=support,weighted_net_mean=float(vframe.weighted_contribution.sum()),weighted_negative_sum=float(vframe.loc[vframe.weighted_contribution<0,'weighted_contribution'].sum()),weighted_positive_sum=float(vframe.loc[vframe.weighted_contribution>0,'weighted_contribution'].sum())))
  checks.append(dict(level='BATCH_GENE_METRICS',cancer=c,repeat=rep,n_gene_support_representation_rows=43180,max_absolute_arithmetic_difference=max(batcherrors),status='PASS'))
 print('REPRODUCED',c,flush=True)
out.close();rr=pd.DataFrame(reps);oldrr=pd.read_csv(P/'CV_REPEAT_STABILITY.tsv',sep='\t');joined=rr.merge(oldrr[['cancer','repeat','support','representation','branch','delta_r2']],on=['cancer','repeat','support','representation','branch'],suffixes=('_new','_old'));assert len(joined)==1200 and np.allclose(joined.delta_r2_new,joined.delta_r2_old,rtol=1e-10,atol=1e-10,equal_nan=True)
write(O/'results/INDEPENDENT_REPEAT_METRICS.tsv',rr);summary=[]
for key,a in rr.groupby(['support','representation','branch']):
 cancer=a.groupby('cancer').delta_r2.agg(lambda v:v.mean() if len(v)==10 and v.notna().all() else np.nan);pooled=cancer.mean() if len(cancer)==10 and cancer.notna().all() else np.nan
 for c,value in cancer.items():checks.append(dict(level='CANCER',support=key[0],representation=key[1],branch=key[2],cancer=c,value=value,status='PASS'))
 hist=pd.read_csv(P/'CV_POOLED_DESCRIPTIVE_RESULTS.tsv',sep='\t');h=hist[(hist.support==key[0])&(hist.representation==key[1])&(hist.branch==key[2])].iloc[0];assert np.isclose(pooled,h.delta_r2,rtol=1e-10,atol=1e-10,equal_nan=True)
 checks.append(dict(level='POOLED',support=key[0],representation=key[1],branch=key[2],value=pooled,historical_value=h.delta_r2,status='PASS'))
 for level,group in [('CANCER',a.groupby('cancer')),('POOLED',[('ALL_TEN_CANCERS',a)])]:
  for name,b in group:
   r=dict(level=level,cancer=name,support=key[0],representation=key[1],branch=key[2],n_repeats_or_cancer_repeats=len(b),arithmetic_mean_delta_r2=float(b.delta_r2.mean()),positive_repeat_means=int((b.delta_r2>0).sum()),negative_repeat_means=int((b.delta_r2<0).sum()),split_mean_min=float(b.groupby('repeat').delta_r2.mean().min()),split_mean_max=float(b.groupby('repeat').delta_r2.mean().max()),summary_definition='equal repeats within cancer, equal cancers; quantiles/fractions averaged within corresponding gene-repeat populations')
   for col in ['q01','q05','q25','q50','q75','q95','q99','positive_fraction','negative_fraction','mean_gene_test_coverage_full_frame','mean_gene_test_coverage_among_observed','n_primary_genes','standardized_loss_increment','delta_mse','delta_rmse','delta_mae']:r[col]=b[col].mean()
   summary.append(r)
top=pd.concat(tops);tot=pd.DataFrame(totals);selected=[];cutoffs=[]
for support,a in top.groupby('support'):
 a=a.nsmallest(100,'weighted_contribution').copy();a['tail_rank']=np.arange(1,len(a)+1);a['selection']='GLOBAL_TOP100_NEGATIVE_POOLED_CONTRIBUTION';selected.append(a)
 tt=tot[tot.support==support];neg=tt.weighted_negative_sum.sum();net=tt.weighted_net_mean.sum()
 for k in [1,10,50,100]:
  v=a.head(k).weighted_contribution.sum();cutoffs.append(dict(support=support,top_k=k,weighted_contribution=v,original_pooled_mean=net,total_negative_contribution=neg,share_of_total_negative_contribution=v/neg,share_of_net_negative_mean=v/net,remaining_original_weight_contribution=net-v,definition='additive decomposition under original weights; no trimmed/reweighted replacement mean'))
sel=pd.concat(selected);extra=pd.concat(worst);extra=extra[extra.support=='native'].sort_values('weighted_contribution').drop_duplicates('cancer');extra['selection']='WORST_NATIVE_UNIT_PER_CANCER';extra['tail_rank']=np.nan;allsel=pd.concat([sel,extra]).drop_duplicates(['cancer','repeat','support','gene_id']);write(O/'EXTREME_LOSS_CONTRIBUTION.tsv',allsel);write(O/'results/TAIL_TOPK_DECOMPOSITION.tsv',cutoffs);write(O/'FINAL_PREDICTIVE_SUMMARY.tsv',pd.DataFrame(summary));write(O/'PRIMARY_PREDICTIVE_METRIC_REPRODUCTION.tsv',checks)
(O/'results/REPRODUCTION_PASS.json').write_text(json.dumps(dict(status='PASS',gene_rows=fullcount,repeat_rows=len(rr),primary_metric_definition_unchanged=True,seconds=time.monotonic()-start,selected_A_gene_repeat_units=len(allsel),no_model_refits_in_metric_reconstruction=True)))
print('INDEPENDENT_REPRODUCTION_PASS',fullcount,flush=True)
