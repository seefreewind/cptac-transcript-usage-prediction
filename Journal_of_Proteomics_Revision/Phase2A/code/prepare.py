from core import *
def main():
 genes=candidates();txgene,principal,rule=common.load_annotation();txs=historical.transcript_ids(common.acquisition_path('BRCA','rna_isoform'));index={g:i for i,g in enumerate(genes)};assert all(principal[r['gene_id']]==r['principal_transcript_id'] for r in read(R/'phase1a/manifests/frozen_principal_transcripts.csv') if r['in_candidate_universe']=='1')
 splits=[];matrixmanifest=[]
 for ci,c in enumerate(C):
  cases=common.triple_from_headers(c);assert len(cases)==common.EXPECTED[c];p=O/'matrices'/f'{c}.npz';meta=p.with_suffix('.json')
  if not meta.exists():
   protein=common.load_gene_matrix(common.acquisition_path(c,'protein'),cases);cnv=common.load_gene_matrix(common.acquisition_path(c,'cnv'),cases,allow_missing=True);purity=common.load_phenotype(common.acquisition_path(c,'phenotype'),cases)[0]
   iso=historical.accumulate(common.acquisition_path(c,'rna_isoform'),cases,txs,index,txgene,principal)
   yy=np.array([protein.get(g,np.full(len(cases),np.nan)) for g in genes]);cn=np.array([cnv.get(g,np.full(len(cases),np.nan)) for g in genes]);raw={t:np.stack([iso['logG_'+t],iso['P_'+t],np.tile(purity,(len(genes),1)),cn],axis=-1) for t in 'AB'}
   masks={t:np.isfinite(raw[t]).all(2)&np.isfinite(yy) for t in 'AB'}
   np.savez_compressed(p,gene_ids=np.array(genes),case_ids=np.array(cases),Y=yy,A=raw['A'],B=raw['B'],A_mask=masks['A'],B_mask=masks['B'],AB_mask=masks['A']&masks['B']);atomic(meta,dict(sha256=sha(p),cases=len(cases),genes=len(genes),sources={str(common.acquisition_path(c,l)):sha(common.acquisition_path(c,l)) for l in ['rna_isoform','protein','cnv','phenotype']}))
  assert sha(p)==json.loads(meta.read_text())['sha256'];matrixmanifest.append(dict(cancer=c,path=str(p),sha256=sha(p),n_cases=len(cases),n_candidates=len(genes)))
  folds=[]
  for rep in range(10):
   order=np.random.default_rng(np.random.SeedSequence([20261128,ci,rep])).permutation(len(cases));labels=np.empty(len(cases),int)
   for fold,ids in enumerate(np.array_split(order,5)):labels[ids]=fold
   folds.append(labels)
   for k,case in enumerate(cases):splits.append(dict(cancer=c,repeat=rep,case_id=case,fold=int(labels[k]),seed_key=f'20261128:{ci}:{rep}',unit='CASE_ID',representations='A;B'))
  np.save(O/'config'/f'{c}_FOLDS.npy',np.array(folds));print('MATRICES_AND_SPLITS_FROZEN',c,flush=True)
 write(O/'CV_SPLIT_MEMBERSHIP.tsv.gz',splits);write(O/'config/MATRIX_MANIFEST.tsv',matrixmanifest);atomic(O/'config/SPLIT_FREEZE.json',dict(split_sha256=sha(O/'CV_SPLIT_MEMBERSHIP.tsv.gz'),total_cases=sum(common.EXPECTED.values()),folds={c:sha(O/'config'/f'{c}_FOLDS.npy') for c in C},matrix_manifest_sha256=sha(O/'config/MATRIX_MANIFEST.tsv'),no_prediction_results_read=True))
if __name__=='__main__':main()
