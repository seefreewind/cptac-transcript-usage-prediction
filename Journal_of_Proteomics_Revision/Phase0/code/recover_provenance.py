from pathlib import Path
import urllib.request,json,xml.etree.ElementTree as ET,concurrent.futures
O=Path(__file__).resolve().parents[1]/'evidence'
U={'cptac_resource':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10506762/fullTextXML','linkedomics_paper':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10530292/fullTextXML','portal_LSCC':'https://linkedomics.org/data_download/CPTAC-pancan-LSCC/','kb_download':'https://kb.linkedomics.org/download.php'}
def get(kv):
 k,u=kv
 try:
  with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=25) as r:b=r.read();status=r.status
  (O/(k+('.xml' if k.endswith('paper') or k=='cptac_resource' else '.html'))).write_bytes(b)
  if k in ['cptac_resource','linkedomics_paper']:
   root=ET.fromstring(b);ps=[''.join(e.itertext()) for e in root.iter() if e.tag in ['p','title','article-title']];(O/(k+'.txt')).write_text('\n'.join(ps))
  return {'key':k,'url':u,'status':status,'bytes':len(b)}
 except Exception as e:return {'key':k,'url':u,'status':'BLOCKED','error':str(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:r=list(ex.map(get,U.items()))
(O/'provenance_access.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
