from util import *
import mpmath as mp
sys.path.insert(0,str(ROOT/'phase1a/code'));import common
assert (O/'results/REPRODUCTION_PASS.json').exists()
selected=pd.read_csv(O/'EXTREME_LOSS_CONTRIBUTION.tsv',sep='\t');targets=selected[['cancer','repeat','gene_id']].drop_duplicates();case_rows=[];mechanisms=[];reproductions=[];ab=[];rawrows=[];diagnoses={}
# Original stored RNA is inspected only for genes in the predeclared bounded tail set.
txgene,principal,_=common.load_annotation();frozen=pd.read_csv(ROOT/'phase1a/manifests/frozen_principal_transcripts.csv');ntx=dict(zip(frozen.gene_id,frozen.n_isoform_rows))
def scalar(raw,y):
 mu=raw.mean(0);sd=raw.std(0);X=np.column_stack([np.ones(len(y)),(raw-mu)/sd]);X0=X[:,[0,1,3,4]];b0=linalg.lstsq(X0,y,cond=max(X0.shape)*EPS,lapack_driver='gelsd')[0];b1=linalg.lstsq(X,y,cond=max(X.shape)*EPS,lapack_driver='gelsd')[0];u,s,vt=linalg.svd(X,full_matrices=False);u0,s0,vt0=linalg.svd(X0,full_matrices=False);a=linalg.lstsq(X0,raw[:,1],cond=max(X0.shape)*EPS,lapack_driver='gelsd')[0];rp=raw[:,1]-X0@a
 return dict(mu=mu,sd=sd,X=X,X0=X0,b0=b0,b1=b1,rank=int(np.sum(s>max(X.shape)*EPS*s[0])),s=s,vt=vt,a=a,rp=rp,rpvar=float(rp@rp/len(y)),condition=float(s[0]/s[-1]),max_train_leverage=float(np.max(np.sum(u*u,axis=1))))
for c,ct in targets.groupby('cancer'):
 d=matrix(c);genes=list(d['gene_ids']);caseids=list(d['case_ids']);folds=np.load(P/'config'/f'{c}_FOLDS.npy');wanted=set(ct.gene_id);rna={g:[] for g in wanted};p=common.acquisition_path(c,'rna_isoform');names=common.header_names(p);loc={n:i for i,n in enumerate(names)};cols=[loc[v] for v in caseids]
 with p.open('rb') as f:
  f.readline()
  for line in f:
   tx=line.split(b'\t',1)[0].decode();g=txgene.get(tx)
   if g in wanted:rna[g].append((tx,common.parse_numeric_row(line.rstrip(b'\r\n').split(b'\t'),cols)))
 rstats={}
 for g,items in rna.items():
  yy=np.array([v for tx,v in items]);assert len(yy)==ntx[g];pp=np.flatnonzero([tx==principal[g] for tx,v in items]);assert len(pp)==1;ia=np.exp2(yy);ib=np.expm1(yy*np.log(2));ga=ia.sum(0);gb=ib.sum(0);pa=ia[pp[0]]/ga;pb=np.divide(ib[pp[0]],gb,out=np.full(len(gb),np.nan),where=gb>0);gi=genes.index(g);assert np.allclose(np.log2(ga),d['A'][gi,:,0],rtol=1e-10,atol=1e-10) and np.allclose(pa,d['A'][gi,:,1],rtol=1e-10,atol=1e-10);assert np.allclose(pb,d['B'][gi,:,1],rtol=1e-10,atol=1e-10,equal_nan=True)
  rstats[g]=dict(stored=yy,A=ia,B=ib,principal=yy[pp[0]],ga=ga,gb=gb)
  for i,case in enumerate(caseids):rawrows.append(dict(cancer=c,gene_id=g,case_id=case,n_transcripts=len(yy),n_stored_zero=int(np.sum(yy[:,i]==0)),n_stored_small_positive_le1e_6=int(np.sum((yy[:,i]>0)&(yy[:,i]<=1e-6))),n_B_small_positive_le1e_6=int(np.sum((ib[:,i]>0)&(ib[:,i]<=1e-6))),all_stored_zero=int(np.all(yy[:,i]==0)),stored_principal_value=yy[pp[0],i],sum_inverse_A=ga[i],sum_inverse_B=gb[i],P_A=pa[i],P_B=pb[i],B_complete=int(d['B_mask'][gi,i])))
 for rep,rt in ct.groupby('repeat'):
  rep=int(rep);groups,z=shard(c,rep);elig=pd.read_csv(P/'results'/f'{c}_R{rep:02d}_eligibility.tsv.gz',sep='\t',dtype={'gene_id':str,'train_case_bits':str,'test_observed_case_bits':str});elig=elig[elig.gene_id.isin(set(rt.gene_id))].set_index(['gene_id','fold','support','representation']);metric=pd.read_csv(P/'results'/f'{c}_R{rep:02d}_genes.tsv.gz',sep='\t').set_index(['gene_id','support','representation']);repeatstats=pd.read_csv(P/'CV_REPEAT_STABILITY.tsv',sep='\t');repeatstats=repeatstats[(repeatstats.cancer==c)&(repeatstats['repeat']==rep)&(repeatstats.branch=='P')].set_index(['support','representation'])
  for g in rt.gene_id:
   gi=genes.index(g);rawstat=rstats[g];foldinfo={}
   for su,support in enumerate(['native','common']):
    for ti,t in enumerate('AB'):
     pr=groups[su][0][ti];raw=d[t][gi];mask=d[t+'_mask'][gi] if su==0 else d['AB_mask'][gi];mr=metric.loc[(g,support,t)];ng=int(repeatstats.loc[(support,t),'n_primary_genes']);unit_weight=1/(100*ng)
     for fold in range(5):
      rr=elig.loc[(g,fold,support,t)];tr=(folds[rep]!=fold)&mask;te=(folds[rep]==fold)&mask;scored=te&np.isfinite(pr[1,gi]);assert tr.sum()==int(rr.n_train);key=(support,t,fold);foldinfo[key]=dict(train=tr,test=te,scored=scored,eligible=int(rr.M1_eligible),reason=rr.reason,fit=None)
      if not int(rr.M1_eligible):continue
      f=scalar(raw[tr],d['Y'][gi,tr]);foldinfo[key]['fit']=f;assert f['rank']==5
      # Refit even an eligible common representation withheld because its A/B partner failed; it remains unscored.
      tx=np.column_stack([np.ones(scored.sum()),(raw[scored]-f['mu'])/f['sd']]);tx0=tx[:,[0,1,3,4]];p0=tx0@f['b0'];p1=tx@f['b1'];err=0
      if scored.any():
       err=max(float(np.max(abs(p0-pr[0,gi,scored]))/max(1,np.max(abs(pr[0,gi,scored])))),float(np.max(abs(p1-pr[1,gi,scored]))/max(1,np.max(abs(pr[1,gi,scored])))))
       if err>1e-7:
        with mp.workdps(100):bb=mp.qr_solve(mp.matrix(f['X'].tolist()),mp.matrix(d['Y'][gi,tr].tolist()))[0];high=np.array([float(v) for v in mp.matrix(tx.tolist())*bb])
        he=float(np.max(abs(high-pr[1,gi,scored]))/max(1,np.max(abs(pr[1,gi,scored]))));
        if he>1e-7:write(O/'INDEPENDENT_PREDICTION_REPRODUCTION.tsv',[dict(cancer=c,repeat=rep,gene_id=g,support=support,representation=t,fold=fold,error=he,status='VERIFIED_IMPLEMENTATION_ERROR')]);raise RuntimeError('BOUNDED_PREDICTION_ERROR_STOP_JOURNAL_DECISION')
      reproductions.append(dict(cancer=c,repeat=rep,gene_id=g,support=support,representation=t,fold=fold,n_train=int(tr.sum()),n_scored=int(scored.sum()),relative_prediction_difference=err,M0_standardized_coefficients=json.dumps(f['b0'].tolist()),M1_standardized_coefficients=json.dumps(f['b1'].tolist()),status='PASS' if err<=1e-7 else 'PASS_HIGH_PRECISION_ADJUDICATED'))
      if ti!=0:continue
      y=d['Y'][gi,scored];mean_y=float(d['Y'][gi,tr].mean());var_y=float(d['Y'][gi,tr].var());rp_test=raw[scored,1]-tx0@f['a'];rz=np.abs(rp_test)/np.sqrt(f['rpvar']);lev=np.sum((tx@f['vt'].T/f['s'])**2,axis=1);outP=(raw[scored,1]<raw[tr,1].min())|(raw[scored,1]>raw[tr,1].max());extra=((outP)&(rz>5))|(lev>10*f['max_train_leverage']);denratio=float(mr.baseline_sse/mr.n_test/np.nanmean(groups[su][2][ti,gi,np.isfinite(pr[1,gi])])) if mr.n_test>0 and scored.any() else np.nan;small=np.isfinite(denratio) and denratio<1e-6
      cause='MULTIPLE_SUPPORTED_FACTORS' if small and np.any(extra) else 'VERIFIED_EXTRAPOLATION' if np.any(extra) else 'VERIFIED_SMALL_DENOMINATOR' if small else 'UNRESOLVED';fitdata=dict(cancer=c,repeat=rep,gene_id=g,support=support,fold=fold,n_train=int(tr.sum()),n_scored=int(scored.sum()),rank=f['rank'],condition=f['condition'],train_y_variance=var_y,train_P_SD=f['sd'][1],P_residual_variance=f['rpvar'],P_coefficient_standardized=f['b1'][2],P_coefficient_raw=f['b1'][2]/f['sd'][1],train_P_min=float(raw[tr,1].min()),train_P_max=float(raw[tr,1].max()),max_test_P_residual_z=float(rz.max()) if len(rz) else np.nan,max_test_design_leverage=float(lev.max()) if len(lev) else np.nan,max_train_leverage=f['max_train_leverage'],gene_repeat_test_baseline=mr.baseline_sse,gene_repeat_test_count=mr.n_test,baseline_per_test_over_training_variance=denratio,near_zero_denominator=int(small),n_extrapolative_scored_cases=int(extra.sum()),n_allzero_RNA_training_cases=int(np.sum(np.all(rawstat['stored'][:,tr]==0,axis=0))),n_allzero_RNA_test_cases=int(np.sum(np.all(rawstat['stored'][:,scored]==0,axis=0))),train_stored_zero_fraction=float(np.mean(rawstat['stored'][:,tr]==0)),train_stored_small_positive_fraction=float(np.mean((rawstat['stored'][:,tr]>0)&(rawstat['stored'][:,tr]<=1e-6))),cause=cause,independent_refit_relative_error=err)
      for j,name in enumerate(['logG','P','purity','CNV']):fitdata['train_mean_'+name]=f['mu'][j];fitdata['train_SD_'+name]=f['sd'][j]
      mechanisms.append(fitdata)
      ids=np.flatnonzero(scored)
      for kk,i in enumerate(ids):
       e0=float((d['Y'][gi,i]-pr[0,gi,i])**2);e1=float((d['Y'][gi,i]-pr[1,gi,i])**2);r=dict(cancer=c,repeat=rep,gene_id=g,support=support,fold=fold,case_id=caseids[i],n_train=int(tr.sum()),n_test_fold=int(scored.sum()),n_test_gene_repeat=int(mr.n_test),train_y_variance=var_y,test_baseline_case=float((d['Y'][gi,i]-mean_y)**2),test_baseline_gene_repeat=mr.baseline_sse,M0_prediction=pr[0,gi,i],M1_prediction=pr[1,gi,i],actual_protein=d['Y'][gi,i],squared_error_M0=e0,squared_error_M1=e1,weighted_contribution_to_pooled_mean=(e0-e1)/mr.baseline_sse*unit_weight,principal_stored_RNA=rawstat['principal'][i],n_zero_transcript_rows=int(np.sum(rawstat['stored'][:,i]==0)),n_small_positive_transcript_rows=int(np.sum((rawstat['stored'][:,i]>0)&(rawstat['stored'][:,i]<=1e-6))),RNA_B_total=rawstat['gb'][i],B_observed_support=int(d['B_mask'][gi,i]),P_residual_z=rz[kk],test_design_leverage=lev[kk],outside_train_P_range=int(outP[kk]),extrapolation_diagnostic=int(extra[kk]))
       for j,name in enumerate(['logG','P','purity','CNV']):r['raw_'+name]=raw[i,j];r['training_standardized_'+name]=(raw[i,j]-f['mu'][j])/f['sd'][j]
       case_rows.append(r)
   for fold in range(5):
    aa=foldinfo['native','A',fold];ac=foldinfo['common','A',fold];bn=foldinfo['native','B',fold];bc=foldinfo['common','B',fold];u=metric.loc[(g,'native','A')];v=metric.loc[(g,'common','A')];b=metric.loc[(g,'native','B')];fa=aa['fit'];fc=ac['fit'];coefdelta=np.linalg.norm(fa['b1'][1:]/fa['sd']-fc['b1'][1:]/fc['sd']) if fa and fc else np.nan
    ab.append(dict(cancer=c,repeat=rep,gene_id=g,fold=fold,n_train_A_native=int(aa['train'].sum()),n_train_A_common=int(ac['train'].sum()),n_test_A_native=int(aa['scored'].sum()),n_test_A_common=int(ac['scored'].sum()),training_case_membership_changed=int(not np.array_equal(aa['train'],ac['train'])),scored_test_membership_changed=int(not np.array_equal(aa['scored'],ac['scored'])),A_native_M1_eligible=aa['eligible'],A_common_M1_eligible=ac['eligible'],B_native_M1_eligible=bn['eligible'],common_partner_reason=ac['reason'],raw_slope_vector_change_norm=coefdelta,native_delta_r2=u.delta_r2,common_delta_r2=v.delta_r2,B_native_delta_r2=b.delta_r2,native_gene_repeat_denominator=u.baseline_sse,common_gene_repeat_denominator=v.baseline_sse,native_repeat_eligible_genes=int(repeatstats.loc[('native','A'),'n_primary_genes']),common_repeat_eligible_genes=int(repeatstats.loc[('common','A'),'n_primary_genes']),native_gene_pooled_weight=1/(100*repeatstats.loc[('native','A'),'n_primary_genes']),common_gene_pooled_weight=1/(100*repeatstats.loc[('common','A'),'n_primary_genes']),B_native_common_training_equal=int(np.array_equal(bn['train'],bc['train'])),B_native_common_scoring_equal=int(np.array_equal(bn['scored'],bc['scored'])),counterfactual_decomposition='NOT_IDENTIFIED_NO_HYBRID_MODEL_OR_SUPPORT_COUNTERFACTUAL'))
 print('BOUNDED_SCALAR_AUDIT',c,len(ct),flush=True)
write(O/'EXTREME_PREDICTION_CASES.tsv',case_rows);write(O/'EXTREME_LOSS_MECHANISM_AUDIT.tsv',mechanisms);write(O/'INDEPENDENT_PREDICTION_REPRODUCTION.tsv',reproductions);write(O/'AB_SUPPORT_DECOMPOSITION.tsv',ab);write(O/'results/BOUNDED_RNA_TRANSFORM_CHECK.tsv',rawrows)
(O/'results/MECHANISM_PASS.json').write_text(json.dumps(dict(status='PASS',selected_cancer_gene_repeat_units=len(targets),independent_scalar_fits=len(reproductions),counting_unit="fold x support x representation; independently fitted nested M0/M1 pair",A_case_records=len(case_rows),raw_RNA_gene_case_records=len(rawrows),new_full_cross_validation=False)))
