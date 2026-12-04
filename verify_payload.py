from pathlib import Path
import csv,hashlib,argparse,sys
p=argparse.ArgumentParser();p.add_argument('--available-only',action='store_true');a=p.parse_args();root=Path(__file__).resolve().parent
missing=[];checked=0
for r in csv.DictReader((root/'DATA_MANIFEST.tsv').open(),delimiter='\t'):
 f=root/r['path']
 if not f.is_file():missing.append(r['path']);continue
 h=hashlib.sha256()
 with f.open('rb') as src:
  for b in iter(lambda:src.read(8*1024**2),b''):h.update(b)
 if f.stat().st_size!=int(r['bytes']) or h.hexdigest()!=r['sha256']:raise SystemExit('CHECKSUM_FAILED '+r['path'])
 checked+=1
print('VERIFIED',checked,'MISSING',len(missing))
if missing and not a.available_only:sys.exit('Download and extract all data assets before full verification.')
