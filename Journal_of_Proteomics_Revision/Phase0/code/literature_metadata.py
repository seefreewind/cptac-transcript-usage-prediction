import urllib.request,urllib.parse,concurrent.futures,json
from pathlib import Path
O=Path(__file__).resolve().parents[1]/'evidence'
dois=['10.1002/pro.70806','10.1038/s41416-026-03638-0','10.1016/j.celrep.2026.117898','10.1073/pnas.2614319123','10.1093/bioinformatics/btaf450','10.1016/j.ccell.2023.06.009','10.1158/1538-7445.AM2026-7687','10.1093/nar/gkaf1305','10.1016/j.jprot.2025.105494','10.1016/j.jprot.2024.105322','10.1016/j.jprot.2025.105542','10.1002/pmic.70175']
def fetch(d):
 try:
  req=urllib.request.Request('https://api.crossref.org/works/'+urllib.parse.quote(d,safe=''),headers={'User-Agent':'CPTAC Phase0 scholarly metadata audit'})
  with urllib.request.urlopen(req,timeout=25) as r:j=json.load(r)
  return {'doi':d,'status':'VERIFIED','metadata':j['message']}
 except Exception as e:return {'doi':d,'status':'BLOCKED','error':str(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:result=list(ex.map(fetch,dois))
(O/'crossref_metadata.json').write_text(json.dumps(result,ensure_ascii=False,indent=2))
for r in result:print(r['doi'],r['status'],r.get('metadata',{}).get('title'),r.get('metadata',{}).get('published'))
