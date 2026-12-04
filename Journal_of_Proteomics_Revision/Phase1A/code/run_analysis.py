import os,sys
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
sys.dont_write_bytecode=True
from pathlib import Path
import csv,gzip,json,hashlib,time,resource,re
from collections import Counter
O=Path(__file__).resolve().parents[1];R=O.parents[1];sys.path.insert(0,str(R/'phase1a/code'))
import run_phase1a as old, models,numpy as np
from scipy import stats
from numerics import deletion_batch

def write(p,rows):
 if not rows:return
 with (gzip.open(p,'wt',newline='') if str(p).endswith('.gz') else p.open('w',newline='')) as f:
  w=csv.DictWriter(f,list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
def finite(v):return float(v) if np.isfinite(v) else None

def ci(base,theta):
 theta=np.asarray(theta);n=len(theta)
 if n<2 or not np.isfinite(theta).all():return dict(se=None,ci_low=None,ci_high=None,status='BLOCKED_FIXED_TARGET_FAILURE')
 se=float(np.sqrt((n-1)/n*np.sum((theta-theta.mean())**2)));q=stats.t.ppf(.975,n-1)
 return dict(se=se,ci_low=base-q*se,ci_high=base+q*se,status='ESTIMATED_MODEL_CONDITIONAL')

def main():
 start=time.time();assert (O/'manifests/historical_before.tsv').exists()
 originals={};sets={};records=[]
 for t in 'AB':
  with gzip.open(R/f'phase1a/results/primary_literal_{t}_gene_fits.tsv.gz','rt') as f:
   for x in csv.DictReader(f,delimiter='\t'):
    originals[x['cancer'],t,x['gene_id']]=x
    sets.setdefault((x['cancer'],t),set())
    if x['fit_status']=='OK':sets[x['cancer'],t].add(x['gene_id'])
 common={t:set.intersection(*(sets[c,t] for c in old.CANCERS)) for t in 'AB'};strict=common['A']&common['B'];assert [len(common[t]) for t in 'AB']==[3200,3126] and len(strict)==3126
 frozen=list(csv.DictReader((R/'phase1a/manifests/frozen_principal_transcripts.csv').open()));genes=[x['gene_id'] for x in frozen if x['in_candidate_universe']=='1'];assert len(genes)==len(set(genes))==10795
 assert len({re.sub(r'\.\d+(?=_PAR_Y$|$)','',g) for g in genes})==len(genes);assert all('.' in g for g in genes);assert common['B']==strict
 membership=[]
 for g in genes:
  row={'gene_id':g,'strict20':int(g in strict),'all10_A':int(g in common['A']),'all10_B':int(g in common['B'])}
  row.update({c+'_'+t:int(g in sets[c,t]) for c in old.CANCERS for t in 'AB'});membership.append(row)
 write(O/'results/GENE_SUPPORT_MEMBERSHIP.tsv.gz',membership)
 write(O/'qc/COMMON_SUPPORT_VERIFICATION.tsv',[dict(check=k,value=v,status='PASS') for k,v in [('candidate_unique_versioned',len(genes)),('A_common',len(common['A'])),('B_common',len(common['B'])),('strict20',len(strict)),('B_common_equals_strict_members',int(common['B']==strict)),('Phase0_members_equal',int(strict=={x['gene_id'] for x in csv.DictReader((R/'Journal_of_Proteomics_Revision/Phase0/evidence/gene_membership.tsv').open(),delimiter='\t') if x['strict20']=='1'}))]])
 txgene,principal,rule=old.load_annotation();txs=old.transcript_ids(old.acquisition_path('BRCA','rna_isoform'));counts=Counter(txgene[t] for t in txs)
 fingerprint=hashlib.sha256(b''.join(p.read_bytes() for p in [Path(__file__),Path(__file__).with_name('numerics.py'),O/'config/analysis_plan.json'])).hexdigest()
 for c in old.CANCERS:
  target=O/'results'/f'{c}_checkpoint.json'
  if target.exists():
   checkpoint=json.loads(target.read_text());assert checkpoint['fingerprint']==fingerprint
   for rel,h in checkpoint['payload_hashes'].items():assert hashlib.sha256((O/rel).read_bytes()).hexdigest()==h
   print('RESUME VERIFIED',c,flush=True);continue
  ct=time.time();cases=old.triple_from_headers(c);pack=old.prepare_cancer(c,cases,txs,genes,{g:i for i,g in enumerate(genes)},counts,txgene,principal,rule);nc=len(cases)
  data={};failures=[];qual=[];match=[];geneout=[];selection=[]
  for t in 'AB':
   rows,base,mem=old.fit_rows(pack,t,[]);idx=np.flatnonzero(np.isfinite(base));n=len(idx)
   F=np.tile(base[idx,None],(1,nc));L=F.copy();refs=np.array([1/(len(mem[g])-4) for g in idx]);N=np.tile(refs[:,None],(1,nc));stable=np.ones(n,bool);fullfail=np.zeros(n,int)
   mask=np.zeros((n,nc),bool)
   for k,g in enumerate(idx):
    x=rows[g];h=originals[c,t,genes[g]];assert x['fit_status']==h['fit_status'] and x['n_complete']==int(h['n_complete'])
    assert abs(base[g]-float(h['partial_r2']))<=1e-10+1e-8*abs(base[g]);assert int(x['df_residual_m1'])==len(mem[g])-5 and int(x['rank_m1'])==5
    ids=mem[g];mask[k,ids]=True;a=(pack[f'logG_{t}'][g,ids],pack[f'P_{t}'][g,ids],pack['purity'][ids],pack['cnv'][g,ids],pack['protein'][g,ids])
    with np.errstate(divide='ignore',invalid='ignore'):b=deletion_batch(a)
    F[k,ids]=b['full'];L[k,ids]=b['legacy'];N[k,ids]=1/(b['df']+1);stable[k]=b['predictor_valid'].all();fullfail[k]=np.sum(~np.isfinite(b['full']))
    # Independent full/fast comparisons on real deletion batches for first 5 successful genes per representation/cancer.
    if k<5:
     for j in [0,len(ids)//2,len(ids)-1]:
      aa=[np.delete(v,j) for v in a];ff=models.fit_nested(*aa);ll=models.partial_r2_fast(*aa);eq=(ff['fit_status']=='OK')==np.isfinite(b['full'][j]);diff=abs(ff['partial_r2']-b['full'][j]) if ff['fit_status']=='OK' else 0
      assert eq and diff<1e-8
      qual.append(dict(cancer=c,representation=t,gene_id=genes[g],case_id=cases[ids[j]],full_status=ff['fit_status'],abs_difference=diff,legacy_abs_difference=abs(ll-b['legacy'][j]) if ll is not None else None,status='PASS'))
    for j in np.flatnonzero(~np.isfinite(b['full'])|~np.isfinite(b['legacy'])):
     failures.append(dict(cancer=c,representation=t,gene_id=genes[g],deleted_case_id=cases[ids[j]],full_status=b['status'][j],legacy_failed=int(not np.isfinite(b['legacy'][j])),n_after=len(ids)-1,rank_m1=int(b['rank'][j]),df=int(b['df'][j]),rss0=finite(b['rss0'][j]),rss1=finite(b['rss1'][j]),residual_p_rss=finite(b['residual_p_rss'][j]),predictor_valid=int(b['predictor_valid'][j])))
    gv=dict(cancer=c,representation=t,gene_id=genes[g],n_complete=len(ids),df_residual_m1=len(ids)-5,partial_r2=base[g],null_reference=refs[k],null_excess=base[g]-refs[k],in_S2=int(genes[g] in strict),predictor_stable=int(stable[k]),n_unified_delete_failures=int(fullfail[k]),complete_case_ids=';'.join(cases[j] for j in ids))
    geneout.append(gv)
   # Check ALL fit statuses/members, including excluded candidates, not just successes.
   assert all(x['fit_status']==originals[c,t,x['gene_id']]['fit_status'] and int(x['n_complete'])==int(originals[c,t,x['gene_id']]['n_complete']) for x in rows)
   data[t]=dict(idx=idx,base=base[idx],mem=mem,F=F,L=L,N=N,refs=refs,stable=stable,mask=mask,fullfail=fullfail)
   print('DELETIONS DONE',c,t,n,flush=True)
  # S3 real paired-case qualification. Cache reuse only where exact member IDs match.
  s3keep=[];s3data={t:dict(base=[],refs=[],F=[],L=[],N=[],stable=[],mask=[],idx=[]) for t in 'AB'}
  for g in [i for i in range(len(genes)) if genes[i] in strict]:
   ids=np.intersect1d(data['A']['mem'][g],data['B']['mem'][g]);fits={};args={}
   for t in 'AB':
    args[t]=(pack[f'logG_{t}'][g,ids],pack[f'P_{t}'][g,ids],pack['purity'][ids],pack['cnv'][g,ids],pack['protein'][g,ids]);fits[t]=models.fit_nested(*args[t]) if len(ids)>=71 else {'fit_status':'BELOW_N'}
   valid=all(fits[t]['fit_status']=='OK' for t in 'AB');match.append(dict(cancer=c,gene_id=genes[g],n_A=len(data['A']['mem'][g]),n_B=len(data['B']['mem'][g]),n_paired=len(ids),A_status=fits['A']['fit_status'],B_status=fits['B']['fit_status'],S3_eligible=int(valid),paired_case_ids=';'.join(cases[j] for j in ids)))
   if not valid:continue
   s3keep.append(g)
   for t in 'AB':
    oldd=data[t];k=int(np.flatnonzero(oldd['idx']==g)[0]);same=np.array_equal(ids,oldd['mem'][g]);bvalue=fits[t]['partial_r2'];ref=1/(len(ids)-4)
    f=oldd['F'][k].copy() if same else np.full(nc,bvalue);l=oldd['L'][k].copy() if same else f.copy();nr=oldd['N'][k].copy() if same else np.full(nc,ref);mm=np.zeros(nc,bool);mm[ids]=True;stable=oldd['stable'][k] if same else False
    if not same:
     with np.errstate(divide='ignore',invalid='ignore'):bb=deletion_batch(args[t])
     f[ids]=bb['full'];l[ids]=bb['legacy'];nr[ids]=1/(bb['df']+1);stable=bb['predictor_valid'].all()
     for j in np.flatnonzero(~np.isfinite(bb['full'])):failures.append(dict(cancer=c,representation=t+'_S3',gene_id=genes[g],deleted_case_id=cases[ids[j]],full_status=bb['status'][j],legacy_failed=int(not np.isfinite(bb['legacy'][j])),n_after=len(ids)-1,rank_m1=int(bb['rank'][j]),df=int(bb['df'][j]),rss0=finite(bb['rss0'][j]),rss1=finite(bb['rss1'][j]),residual_p_rss=finite(bb['residual_p_rss'][j]),predictor_valid=int(bb['predictor_valid'][j])))
    for key,val in dict(base=bvalue,refs=ref,F=f,L=l,N=nr,stable=stable,mask=mm,idx=g).items():s3data[t][key].append(val)
  estimates=[];replicates=[];contrasts=[];methods=[]
  for t in 'AB':
   D=data[t];populations={'S0':(D,np.ones(len(D['idx']),bool)),'S1':(D,np.array([genes[g] in common[t] for g in D['idx']])),'S2':(D,np.array([genes[g] in strict for g in D['idx']]))}
   SD={k:np.array(v) for k,v in s3data[t].items()};populations['S3']=(SD,np.ones(len(SD['idx']),bool))
   for pop,(d,choose) in list(populations.items()):populations[pop+'_STABLE']=(d,choose&d['stable'])
   repcache={}
   for pop,(d,choose) in populations.items():
    nn=int(choose.sum())
    if not nn:continue
    active=d['mask'][choose].any(0);b=d['base'][choose];rr=d['refs'][choose];f=d['F'][choose][:,active];l=d['L'][choose][:,active];nr=d['N'][choose][:,active];strict_theta=np.mean(f,0);ex_theta=np.mean(f-nr,0)
    repcache[pop]=(active,strict_theta,ex_theta)
    for endpoint,vals,theta in [('raw',b,strict_theta),('null_excess',b-rr,ex_theta)]:
     summary=dict(cancer=c,representation=t,population=pop,endpoint=endpoint,n_genes=nn,mean=float(vals.mean()),median=float(np.median(vals)),p10=float(np.quantile(vals,.1)),p25=float(np.quantile(vals,.25)),p75=float(np.quantile(vals,.75)),p90=float(np.quantile(vals,.9)),negative_fraction=float(np.mean(vals<0)),mean_null_reference=float(rr.mean()),n_active=int(active.sum()),n_incomplete_replicates=int(np.sum(~np.isfinite(theta))),**ci(float(vals.mean()),theta))
     nvals=np.array([d['mask'][k].sum() for k in np.flatnonzero(choose)]);summary.update(n_min=int(nvals.min()),n_median=float(np.median(nvals)),n_max=int(nvals.max()),top10_share=float(np.sort(b)[-max(1,int(np.ceil(.1*nn))):].sum()/b.sum()))
     estimates.append(summary)
     for case,v in zip(np.flatnonzero(active),theta):replicates.append(dict(cancer=c,representation=t,population=pop,endpoint=endpoint,deleted_case_id=cases[case],replicate=finite(v),n_target=nn,n_valid=int(np.isfinite(d['F'][choose,case]).sum()),status='OK' if np.isfinite(v) else 'FIXED_TARGET_FAILURE'))
    for label,mat in [('historical_dynamic',l),('unified_dynamic',f),('unified_fixed',f)]:
     th=np.mean(mat,0) if label=='unified_fixed' else np.nanmean(mat,0);den=np.isfinite(mat).sum(0)
     methods.append(dict(cancer=c,representation=t,population=pop,method=label,n_genes=nn,full_data_mean=float(b.mean()),replicate_center=finite(np.mean(th)),min_denominator=int(den.min()),max_denominator=int(den.max()),n_omission_replicates=int(np.sum(den<nn)),**ci(float(b.mean()),th)))
    # Selection summaries use measured complete-case P and source RSEM/protein coverage.
    ii=d['idx'][choose];selection.append(dict(cancer=c,representation=t,population=pop,n_genes=nn,MANE_n=sum(rule[genes[g]]=='MANE_Select' for g in ii),APPRIS_n=sum(rule[genes[g]]=='APPRIS_principal_1' for g in ii),median_transcript_count=float(np.median([counts[genes[g]] for g in ii])),median_RSEM=float(np.nanmedian(np.nanmedian(pack['rsem'][ii],axis=1))),median_protein=float(np.nanmedian(np.nanmedian(pack['protein'][ii],axis=1))),mean_protein_missing=float(np.mean(~np.isfinite(pack['protein'][ii]))),median_P_SD=float(np.median([np.std(pack[f'P_{t}'][g,d['mask'][k]]) for k,g in enumerate(d['idx']) if choose[k]]))))
   # Shared full cohort deletion sequence; unchanged-case estimates used if a set has no members for that case.
   for endpoint in ['raw','null_excess']:
    ths=[]
    for pop in ['S0','S2']:
     act,raw,ex=repcache[pop];point=next(x['mean'] for x in estimates if x['population']==pop and x['representation']==t and x['endpoint']==endpoint);arr=np.full(nc,point);arr[act]=raw if endpoint=='raw' else ex;ths.append(arr)
    active=data[t]['mask'].any(0);diff=ths[1][active]-ths[0][active];pts=[next(x['mean'] for x in estimates if x['population']==pop and x['representation']==t and x['endpoint']==endpoint) for pop in ['S0','S2']];contrasts.append(dict(cancer=c,representation=t,endpoint=endpoint,contrast='S2_minus_S0',mean=pts[1]-pts[0],**ci(pts[1]-pts[0],diff)))
  payloads={}
  for name,rr in [('estimates',estimates),('replicates',replicates),('failures',failures),('validation',qual),('matched',match),('genes',geneout),('selection',selection),('contrasts',contrasts),('methods',methods)]:
   path=O/'results'/f'{c}_{name}.tsv.gz';write(path,rr)
   if path.exists():payloads[str(path.relative_to(O))]=hashlib.sha256(path.read_bytes()).hexdigest()
  checkpoint=dict(cancer=c,fingerprint=fingerprint,payload_hashes=payloads,elapsed_seconds=time.time()-ct,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,S3_genes=len(s3keep))
  tmp=target.with_suffix('.tmp');tmp.write_text(json.dumps(checkpoint,indent=2));tmp.replace(target)
  print('CHECKPOINT',c,checkpoint['elapsed_seconds'],checkpoint['peak_rss_bytes'],flush=True);del pack,data
 (O/'logs/runtime.json').write_text(json.dumps(dict(seconds=time.time()-start,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2));print('ALL_COHORTS_DONE',flush=True)
if __name__=='__main__':main()
