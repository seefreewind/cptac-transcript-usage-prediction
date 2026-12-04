from core import *
def nrows(p):
 n=0
 with gzip.open(p,'rb') as f:
  for b in iter(lambda:f.read(8*1024**2),b''):n+=b.count(b'\n')
 return n-1
rows=[]
for kind,name,expected in [('genes','CV_GENE_LEVEL_RESULTS.tsv.gz',4318000),('eligibility','TRAINING_ELIGIBILITY.tsv.gz',21590000),('failures','CV_FAILURE_RECORDS.tsv.gz',None)]:
 headers=set()
 for c in C:
  for rep in range(10):
   with gzip.open(O/'results'/f'{c}_R{rep:02d}_{kind}.tsv.gz','rt') as f:headers.add(next(f))
 assert len(headers)==1,(kind,'INCOMPATIBLE_SHARD_COLUMN_ORDER',len(headers))
 if expected is None:expected=sum(int(r['n_gene_folds']) for r in read(O/'qc/FAILURE_REASON_COUNTS.tsv'))
 actual=nrows(O/name);assert actual==expected,(name,actual,expected);rows.append(dict(file=name,rows=actual,expected_rows=expected,shard_header_variants=len(headers),status='PASS'))
for name,expected in [('CV_SPLIT_MEMBERSHIP.tsv.gz',10270),('CV_PAIRED_PREDICTIONS.tsv.gz',100)]:
 actual=nrows(O/name);assert actual==expected;rows.append(dict(file=name,rows=actual,expected_rows=expected,shard_header_variants=1,status='PASS'))
write(O/'qc/ROOT_TABLE_INTEGRITY.tsv',rows);print('ROOT_TABLE_INTEGRITY_PASS')
