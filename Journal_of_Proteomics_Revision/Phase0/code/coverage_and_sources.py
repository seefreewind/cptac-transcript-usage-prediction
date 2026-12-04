from pathlib import Path
import csv,json,sys,statistics,zipfile,xml.etree.ElementTree as ET,hashlib
R=Path(__file__).resolve().parents[3];O=R/'Journal_of_Proteomics_Revision/Phase0';sys.dont_write_bytecode=True;sys.path.insert(0,str(R/'phase1a/code'))
import common
ann=list(csv.DictReader((O/'evidence/gene_membership.tsv').open(),delimiter='\t'));cand={x['gene_id'] for x in ann};strict={x['gene_id'] for x in ann if x['strict20']=='1'}; results=[]
for c in common.CANCERS:
 cases=common.triple_from_headers(c)
 for layer in ['protein','rna_gene']:
  p=common.acquisition_path(c,layer); vals={}
  with p.open() as f:
   names=f.readline().rstrip().split('\t')[1:];idx=[names.index(i)+1 for i in cases]
   for line in f:
    v=line.rstrip('\r\n').split('\t');g=v[0]
    if g not in cand:continue
    a=[]
    for i in idx:
     if i<len(v) and v[i] not in ['', 'NA','NaN','nan','Na']:
      try:a.append(float(v[i]))
      except ValueError:pass
    vals[g]=(len(a)/len(cases),statistics.median(a) if a else None)
  for label,s in [('strict20',strict),('other_candidates',cand-strict)]:
   frac=[vals.get(g,(0,None))[0] for g in s]; levels=[vals[g][1] for g in s if g in vals and vals[g][1] is not None]
   results.append(dict(cancer=c,layer=layer,group=label,n_genes=len(s),n_in_matrix=sum(g in vals for g in s),median_observed_fraction=statistics.median(frac),mean_observed_fraction=statistics.mean(frac),n_with_numeric=len(levels),median_gene_median=statistics.median(levels) if levels else 'NA'))
with (O/'evidence/selection_measurements.tsv').open('w') as f:
 w=csv.DictWriter(f,results[0].keys(),delimiter='\t');w.writeheader();w.writerows(results)
D=Path('/Users/zy/Downloads/Molecular & Cellular Proteomics投稿');inventory=[]
for p in sorted(D.iterdir()):
 if p.name.startswith('._') or not p.is_file():continue
 row={'path':str(p),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
 with zipfile.ZipFile(p) as z:
  row['zip_test']=z.testzip()
  if p.suffix=='.docx':
   root=ET.fromstring(z.read('word/document.xml'));ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
   lines=[''.join(x.itertext()) for x in []]
   lines=[''.join(q.text or '' for q in x.findall('.//w:t',ns)) for x in root.findall('.//w:p',ns)]
   (O/'evidence'/p.with_suffix('.txt').name).write_text('\n'.join(lines));row['paragraphs']=len(lines)
  else:
   root=ET.fromstring(z.read('xl/workbook.xml'));row['sheet_names']=[x.attrib['name'] for x in root.findall('.//{*}sheet')]
 inventory.append(row)
(O/'evidence/submission_inventory.json').write_text(json.dumps(inventory,ensure_ascii=False,indent=2));print('Coverage audit complete:',len(results),'strata; document inventories:',len(inventory))
