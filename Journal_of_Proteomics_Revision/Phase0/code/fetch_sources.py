from pathlib import Path
import urllib.request,json,time
O=Path(__file__).resolve().parents[1]/'evidence'; log=[]
urls={
'journal_scope':'https://www.sciencedirect.com/journal/journal-of-proteomics/about/aims-and-scope',
'journal_guide':'https://www.sciencedirect.com/journal/journal-of-proteomics/publish/guide-for-authors',
'journal_shop':'https://shop.elsevier.com/journals/journal-of-proteomics/1874-3919',
'linkedomics':'https://www.linkedomics.org/linkedomicskb/download.php',
'elsevier_ai':'https://www.elsevier.com/about/policies-and-standards/generative-ai-policies-for-journals',
'elsevier_data':'https://www.elsevier.com/about/policies-and-standards/research-data',
'github_release':'https://api.github.com/repos/seefreewind/cptac-transcript-usage-protein-abundance/releases/tags/v1.0.0',
'zenodo':'https://zenodo.org/api/records/24279929',
}
for key,u in urls.items():
 try:
  req=urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'})
  with urllib.request.urlopen(req,timeout=25) as r: b=r.read(); status=r.status
  (O/(key+('.json' if key in ['github_release','zenodo'] else '.html'))).write_bytes(b)
  log.append({'key':key,'url':u,'status':status,'bytes':len(b)})
 except Exception as e:log.append({'key':key,'url':u,'status':'BLOCKED','error':str(e)})
(O/'upstream_access.json').write_text(json.dumps(log,indent=2));print(json.dumps(log,indent=2))
