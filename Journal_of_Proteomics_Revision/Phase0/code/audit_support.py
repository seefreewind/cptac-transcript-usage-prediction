from pathlib import Path
import csv,gzip,json,statistics,itertools
R=Path(__file__).resolve().parents[3]; O=R/'Journal_of_Proteomics_Revision/Phase0'; E=O/'evidence'
sets={}; rows={}; annotations={}; candidates=set()
for t in 'AB':
 with gzip.open(R/f'phase1a/results/primary_literal_{t}_gene_fits.tsv.gz','rt') as f:
  for x in csv.DictReader(f,delimiter='\t'):
   c=x['cancer'];g=x['gene_id'];candidates.add(g);annotations[g]=(x['principal_rule'],int(x['n_isoform_rows']))
   rows.setdefault((c,t),{})[g]=x
   sets.setdefault((c,t),set())
   if x['fit_status']=='OK':sets[c,t].add(g)
cs=sorted({c for c,t in sets}); common={t:set.intersection(*(sets[c,t] for c in cs)) for t in 'AB'}; strict=common['A']&common['B']
records=[]
for c in cs:
 a,b=sets[c,'A'],sets[c,'B']; ab=a&b
 for t in 'AB':
  s=sets[c,t]; records.append(dict(cancer=c,representation=t,n_success=len(s),n_within_cancer_AB=len(ab),n_all10_same_representation=len(common[t]),n_strict20=len(strict),strict_fraction_success=len(strict)/len(s),strict_fraction_candidates=len(strict)/len(candidates),within_AB_jaccard=len(ab)/len(a|b)))
with (O/'CROSS_CANCER_GENE_SUPPORT_AUDIT.tsv').open('w') as f:
 w=csv.DictWriter(f,records[0].keys(),delimiter='\t');w.writeheader();w.writerows(records)
with (E/'pairwise_jaccard.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['set1','set2','n_intersection','n_union','jaccard'])
 for k,l in itertools.combinations(sorted(sets),2):
  a,b=sets[k],sets[l];w.writerow(['_'.join(k),'_'.join(l),len(a&b),len(a|b),len(a&b)/len(a|b)])
with (E/'gene_membership.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['gene_id','principal_rule','n_isoform_rows','n_success_A','n_success_B','all10_A','all10_B','strict20'])
 for g in sorted(candidates):w.writerow([g,*annotations[g],sum(g in sets[c,'A'] for c in cs),sum(g in sets[c,'B'] for c in cs),int(g in common['A']),int(g in common['B']),int(g in strict)])
summary={'candidate_n':len(candidates),'common_A':len(common['A']),'common_B':len(common['B']),'strict20':len(strict),'sets':records,'selection':{}}
for label,s in [('candidates',candidates),('strict20',strict),('excluded_strict',candidates-strict),('common_A',common['A']),('common_B',common['B'])]:
 summary['selection'][label]={'n':len(s),'MANE_n':sum(annotations[g][0]=='MANE_Select' for g in s),'APPRIS_n':sum(annotations[g][0]=='APPRIS_principal_1' for g in s),'median_isoform_rows':statistics.median(annotations[g][1] for g in s)}
summary['n_complete']={}
for k in sorted(rows):
 for label,s in [('strict20',strict),('other_success',sets[k]-strict),('excluded_candidates',candidates-sets[k])]:
  vals=[int(rows[k][g]['n_complete']) for g in s if rows[k][g].get('n_complete')]
  summary['n_complete']['_'.join(k)+'_'+label]={'n':len(vals),'median':statistics.median(vals) if vals else None}
(E/'support_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
