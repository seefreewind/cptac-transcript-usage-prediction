from base import *
from adjudicate import mp_basis
sys.path.insert(0,str(R/'phase1a/code'));import common;import run_phase1a as historical
from collections import Counter
C=common.CANCERS
def deny_protein_outcomes(event,args):
 if event=='open' and isinstance(args[0],(str,bytes)) and 'proteomics_gene_abundance' in str(args[0]):raise PermissionError('REAL_PROTEIN_OUTCOME_ACCESS_PROHIBITED')
sys.addaudithook(deny_protein_outcomes)
def geom(raw):
 n=len(raw);sd=raw.std(0);sd_ratio=sd/(1e-8*np.maximum(1,np.max(abs(raw),axis=0)));X=np.column_stack([np.ones(n),(raw-raw.mean(0))/np.where(sd==0,1,sd)]);z=region(X);Q=linalg.qr(X[:,[0,1,3,4]],mode='economic',pivoting=True)[0];p=raw[:,1];rp=p-Q@(Q.T@p);rp-=Q@(Q.T@rp);prss=float(rp@rp);threshold=1e-18*max(1,float(p@p));z.update(X=X,P_residual_RSS=prss,P_residual_variance=prss/n,P_RSS_ratio=prss/threshold,SD_ratio=float(sd_ratio.min()))
 return z
def deletions(raw):
 n=len(raw);keep=np.array([[j for j in range(n) if j!=i] for i in range(n)]);rr=raw[keep];sd=rr.std(1);scale=np.maximum(1,np.max(abs(rr),axis=1));ratio=sd/(1e-8*scale);X=np.concatenate([np.ones((n,n-1,1)),(rr-rr.mean(1)[:,None,:])/np.where(sd==0,1,sd)[:,None,:]],axis=2);ss=np.linalg.svd(X,compute_uv=False);tau=(n-1)*EPS*ss[:,0];ranks=(ss>tau[:,None]).sum(1);condition=ss[:,0]/ss[:,-1];margin=ss[:,-1]/tau;indicator=64*(n-1)*EPS/(1-64*(n-1)*EPS)*condition
 Q=np.linalg.qr(X[:,:,[0,1,3,4]],mode='reduced')[0];p=rr[:,:,1];rp=p-np.einsum('bni,bi->bn',Q,np.einsum('bni,bn->bi',Q,p));rp-=np.einsum('bni,bi->bn',Q,np.einsum('bni,bn->bi',Q,rp));rss=(rp*rp).sum(1);P_ratio=rss/(1e-18*np.maximum(1,(p*p).sum(1)));SD_ratio=ratio.min(1);near=(margin<=10)|(P_ratio<=10)|(SD_ratio<=10);fail=(ranks<5)|(P_ratio<=1)|(SD_ratio<=1)
 return dict(spectrum=ss,rank=ranks,condition=condition,margin=margin,indicator=indicator,P_ratio=P_ratio,P_variance=rss/(n-1),SD_ratio=SD_ratio,near=near,fail=fail)
def main():
 start=time.time();assert (O/'manifests/before_PASS.json').exists();assert sha(O/'config/FROZEN_GEOMETRY_RULES.json')==(O/'config/FROZEN_GEOMETRY_RULES.sha256').read_text().strip()
 genes=[x['gene_id'] for x in read(A/'S2_DS3116_MEMBERSHIP.tsv')];support=read(A/'results/AB_CASE_SUPPORT.tsv');annotation,principal,rule=common.load_annotation();txs=historical.transcript_ids(common.acquisition_path('BRCA','rna_isoform'));index={g:i for i,g in enumerate(genes)};sources=[]
 fingerprint=hashlib.sha256(Path(__file__).read_bytes()+Path(__file__).with_name('base.py').read_bytes()+(O/'config/FROZEN_GEOMETRY_RULES.json').read_bytes()).hexdigest()
 # Hard access boundary. No path to any original protein matrix is opened.
 for c in C:
  target=O/'results'/f'{c}_audit.tsv';ck=target.with_suffix('.json')
  if ck.exists():
   checkpoint=json.loads(ck.read_text());assert checkpoint['fingerprint']==fingerprint and sha(target)==checkpoint['sha256'];print('RESUMED',c,flush=True);sources.extend(checkpoint['input_hashes']);continue
  rows={x['gene_id']:x for x in support if x['cancer']==c};cases=sorted({v for x in rows.values() for k in ['shared_case_ids','A_only_cases','B_only_cases'] for v in x[k].split(';') if v});nc=len(cases)
  for layer in ['rna_isoform','cnv','phenotype']:
   p=common.acquisition_path(c,layer);assert 'proteomics' not in str(p);sources.append(dict(cancer=c,layer=layer,path=str(p),sha256_before=sha(p)))
  iso=historical.accumulate(common.acquisition_path(c,'rna_isoform'),cases,txs,index,annotation,principal);cnv=common.load_gene_matrix(common.acquisition_path(c,'cnv'),cases,allow_missing=True);purity=common.load_phenotype(common.acquisition_path(c,'phenotype'),cases)[0];cn=np.array([cnv[g] for g in genes]);raws={};audit=[];failures=[];highprec=[]
  for t in 'AB':
   mats=np.stack([iso['logG_'+t],iso['P_'+t],np.tile(purity,(3116,1)),cn],axis=-1);masks=[]
   for g in genes:
    s=rows[g];ids=set(filter(None,(s['shared_case_ids']+';'+s[t+'_only_cases']).split(';')));masks.append(np.array([case in ids for case in cases]))
   masks=np.array(masks);raws[t]=mats;raws[t+'_mask']=masks
   for gi,g in enumerate(genes):
    mask=masks[gi];ids=np.flatnonzero(mask);raw=mats[gi,mask];assert np.isfinite(raw).all() and len(raw)==int(rows[g]['n_'+t]) and len(raw)>=71
    z=geom(raw);dd=deletions(raw);worst=int(np.argmax(dd['condition']));pworst=int(np.argmin(dd['P_ratio']));bad=np.flatnonzero(dd['fail']);near=np.flatnonzero(dd['near'])
    audit.append(dict(cancer=c,representation=t,gene_id=g,n_complete=len(raw),condition_full=z['condition'],region_full=z['region'],rank_full=z['rank'],rank_tolerance_full=z['rank_tolerance'],rank_margin_full=z['rank_margin'],roundoff_indicator_full=z['roundoff_indicator'],P_residual_variance_full=z['P_residual_variance'],P_residual_RSS_full=z['P_residual_RSS'],P_RSS_threshold_ratio_full=z['P_RSS_ratio'],SD_threshold_ratio_full=z['SD_ratio'],**{f'singular_{j+1}_full':v for j,v in enumerate(z['singular_values'])},n_gene_case_deletions=len(raw),n_unchanged_active_deletions=nc-len(raw),max_condition_delete=float(dd['condition'].max()),worst_condition_deleted_case=cases[ids[worst]],min_rank_delete=int(dd['rank'].min()),min_rank_margin_delete=float(dd['margin'].min()),min_P_residual_variance_delete=float(dd['P_variance'].min()),min_P_RSS_ratio_delete=float(dd['P_ratio'].min()),worst_P_variation_deleted_case=cases[ids[pworst]],min_SD_ratio_delete=float(dd['SD_ratio'].min()),n_near_threshold_deletions=len(near),n_failed_deletions=len(bad),max_roundoff_indicator_delete=float(dd['indicator'].max()),**{f'singular_{j+1}_worst_condition_delete':v for j,v in enumerate(dd['spectrum'][worst])},status='PASS' if z['rank']==5 and z['P_RSS_ratio']>1 and z['SD_ratio']>1 and not len(bad) else 'UNRESOLVED_NO_GENE_REMOVAL'))
    for j in bad:failures.append(dict(cancer=c,representation=t,gene_id=g,deleted_case_id=cases[ids[j]],rank=dd['rank'][j],rank_margin=dd['margin'][j],P_RSS_ratio=dd['P_ratio'][j],SD_ratio=dd['SD_ratio'][j]))
   # Hardest full designs plus the smallest residual-P margin, chosen on geometry only.
   rr=[x for x in audit if x['representation']==t];selected=set([genes.index(x['gene_id']) for x in sorted(rr,key=lambda x:x['condition_full'],reverse=True)[:3]]+[genes.index(min(rr,key=lambda x:x['P_RSS_threshold_ratio_full'])['gene_id'])])
   for gi in sorted(selected):
    raw=mats[gi,masks[gi]];X=standardize(raw);Q=linalg.qr(X[:,[0,1,3,4]],mode='economic',pivoting=True)[0];rp=X[:,2]-Q@(Q.T@X[:,2]);rp-=Q@(Q.T@rp);v=rp/np.linalg.norm(rp);mQ,mv=mp_basis(X,100);q50,v50=mp_basis(X,50);gap=float(np.linalg.norm(Q-mQ@(mQ.T@Q)));vgap=float(min(np.linalg.norm(v-mv),np.linalg.norm(v+mv)));precisiongap=float(np.max(abs(mQ@mQ.T-q50@q50.T)))
    # P is a predictor here, never a protein outcome.
    praw=mp_projection(X,raw[:,1],100);highprec.append(dict(cancer=c,representation=t,gene_id=genes[gi],condition=region(X)['condition'],M0_subspace_gap_double_MP100=gap,P_unit_vector_gap_double_MP100=vgap,MP50_MP100_projector_gap=precisiongap,raw_P_residual_variance_MP100=str(praw['rss0']/len(raw)),status='PASS' if gap<1e-10 and vgap<1e-10 and precisiongap<1e-12 else 'REQUIRES_MP_GEOMETRY'))
  np.savez_compressed(O/'results'/f'{c}_PREDICTORS_ONLY.npz',gene_ids=np.array(genes),case_ids=np.array(cases),**raws);write(target,audit);write(O/'results'/f'{c}_failures.tsv',failures);write(O/'results'/f'{c}_MP_geometry_checks.tsv',highprec)
  local=[x for x in sources if x['cancer']==c];ck.write_text(json.dumps(dict(fingerprint=fingerprint,sha256=sha(target),input_hashes=local),indent=2));print('REAL_GEOMETRY_COMPLETE',c,flush=True)
 write(O/'REAL_DESIGN_NUMERICAL_AUDIT.tsv',sum([read(O/'results'/f'{c}_audit.tsv') for c in C],[]));write(O/'manifests/PREDICTOR_INPUTS_BEFORE.tsv',sources)
 (O/'logs/real_design_runtime.json').write_text(json.dumps(dict(seconds=time.time()-start,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2));print('REAL_AUDIT_COMPLETE',flush=True)
if __name__=='__main__':main()
