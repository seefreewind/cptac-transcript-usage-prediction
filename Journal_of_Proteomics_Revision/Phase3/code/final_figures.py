import os
from pathlib import Path
O=Path('Journal_of_Proteomics_Revision/Phase3');os.environ['MPLCONFIGDIR']=str((O/'qa/mpl').resolve())
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
from docx import Document
R=O.parent/'Phase2A_R';S=Path('phase4j/submission_package');cov=pd.read_csv(R/'results/COVERAGE_DENOMINATOR_CHECK.tsv',sep='\t');co=cov[cov.representation=='A'];primary=pd.read_csv(S/'S1_complete_cancer_gene_fit_summaries.csv');meta=pd.read_csv(S/'S1_Q_and_heterogeneity.csv');ds=pd.read_csv(O.parent/'Phase1A_R/S2_DS3116_CANCER_ESTIMATES.tsv',sep='\t');plt.rcParams.update({'font.size':10,'savefig.dpi':300})
d=Document(O/'01_JOP_Main_Manuscript.docx')
def update(n,fig,cap):
 fn=O/'qa'/f'Final_Figure_{n}.png';fig.savefig(fn,bbox_inches='tight');plt.close(fig)
 p=next(p for p in d.paragraphs if p.text.startswith(f'Figure {n}.'));prev=p._element.getprevious();rid=prev.xpath('.//a:blip')[0].get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed');d.part.related_parts[rid]._blob=fn.read_bytes();p.text=cap
f,ax=plt.subplots(figsize=(9,3));ax.axis('off');ax.text(.03,.83,f'{co.n_framework_cases.sum():,} tumor cases across {len(co)} CPTAC cohorts',fontsize=16);ax.text(.03,.58,f'{co.n_candidate_genes.iloc[0]:,} annotation-defined candidate genes → Literal A and B');ax.text(.03,.33,'Nested protein models: total RNA + purity + CNV → add principal proportion');ax.text(.03,.08,'In-sample partial R² and synthesis  |  Internal 10-repeat × 5-fold case CV');update(1,f,'Figure 1. Study design. Counts come from the fixed cohort and candidate framework. Two RNA representations feed nested gene-level protein models. The in-sample analysis and internal case-held-out prediction address separate endpoints. Matching is at case level; aliquot correspondence remains unresolved. CV denotes cross-validation; CNV, copy-number variation.')
f=plt.figure(figsize=(10,7));gs=f.add_gridspec(2,2);axes=[f.add_subplot(gs[0,i]) for i in range(2)]
for ax,tr in zip(axes,'AB'):
 x=pd.read_csv(S/f'S1_full_gene_fits_literal_{tr}.tsv.gz',sep='\t')
 for c,a in x.groupby('cancer'):
  v=np.sort(a.partial_r2.dropna());ax.plot(v,np.arange(1,len(v)+1)/len(v),label=c)
 ax.set_xlim(0,.1);ax.set_title('Literal '+tr);ax.set_xlabel('Gene-level partial R²');ax.set_ylabel('Empirical cumulative proportion')
axes[1].legend(fontsize=7,ncol=2);ax=f.add_subplot(gs[1,:]);b=meta[meta.analysis=='all_ten'];
for i,(_,r) in enumerate(b.iterrows()):ax.errorbar(r.mu,i,xerr=[[r.mu-r.ci_low],[r.ci_high-r.mu]],fmt='o',capsize=4,label='Literal '+r.transformation)
ax.set_yticks(range(len(b)),['Literal '+v for v in b.transformation]);ax.axvline(.02,color='gray',linestyle='--');ax.set_xlabel('Original pooled partial R² with 95% Hartung–Knapp CI');f.tight_layout();update(2,f,'Figure 2. Original in-sample distributions and synthesis. Top panels include all successful primary gene fits, with identical cancer colors across Literal A and B. The displayed range is 0–0.10; complete records preserve the full upper tail. Bottom points show ten-cancer REML means and Hartung–Knapp 95% CIs. The dashed 0.02 line is the study-defined interpretive benchmark, not a clinical threshold. These historical intervals retain their original jackknife provenance; they are not the later fixed-target stability-set intervals.')
f,axs=plt.subplots(1,2,figsize=(10,5),sharey=True);cs=list(co.cancer)
for ax,tr in zip(axs,'AB'):
 a=primary[primary.transformation==tr].set_index('cancer').loc[cs];b=ds[(ds.representation==tr)&(ds.endpoint=='raw')].set_index('cancer').loc[cs]
 for offset,x,mu,label in [(-.12,a,'mean_partial_r2','Original successful fits'),(.12,b,'mean','Post hoc stable 3116')]:
  ax.errorbar(x[mu],np.arange(10)+offset,xerr=[x[mu]-x.ci_low,x.ci_high-x[mu]],fmt='o',capsize=2,label=label)
 ax.set_title('Literal '+tr);ax.set_xlabel('Mean partial R² with 95% interval');ax.set_yticks(np.arange(10),cs);ax.legend(fontsize=7)
f.tight_layout();update(3,f,'Figure 3. Cancer variation and common-gene sensitivity. Original successful-gene means and their historical intervals are shown beside fixed-target S2_DS3116 estimates. The stable set is selected post hoc by numerical estimability; its inference is conditional and does not account for selection uncertainty. The original 3,126-member S2 target is not replaced. A/B original case supports may differ. Intervals are case-jackknife intervals under each separately identified procedure.')
m=pd.read_csv(R/'EXTREME_LOSS_MECHANISM_AUDIT.tsv',sep='\t');a=pd.read_csv(R/'EXTREME_PREDICTION_CASES.tsv',sep='\t');b=a[(a.cancer=='HNSCC')&(a.gene_id=='ENSG00000145321.13')&(a['repeat']==5)&(a.fold==1)&(a.support=='native')];r=m[(m.cancer=='HNSCC')&(m.gene_id=='ENSG00000145321.13')&(m['repeat']==5)&(m.fold==1)&(m.support=='native')].iloc[0];f,ax=plt.subplots(figsize=(8,4));ax.scatter(b.raw_P,b.M1_prediction,label='M1 test predictions');ax.axvspan(r.train_P_min,r.train_P_max,alpha=.2,label='Training P range');ax.set_xlabel('Principal-transcript proportion');ax.set_ylabel('Predicted gene-level protein abundance');ax.legend();f.tight_layout();update(6,f,f'Figure 6. Verified HNSCC extrapolation for ENSG00000145321.13, repeat 5 fold 1. Points show all {len(b)} scored test cases and shading marks the {int(r.n_train)}-case training P range. The largest M1 prediction is {b.M1_prediction.max():,.0f}. Independent regression reproduced saved predictions. The narrow training support does not describe the held-out range.')
d.save(O/'01_JOP_Main_Manuscript.docx');print('FINAL_FIGURES_EXPORTED_FROM_FROZEN_SOURCES')
