from pathlib import Path
import json,urllib.request,concurrent.futures,hashlib,subprocess
OUT=Path(__file__).parent.parent/'05_原始文献与提取记录/continuous-source-evidence'
jobs=[('E01','https://arxiv.org/pdf/2208.05118v1'),('E01html','https://arxiv.org/html/2208.05118v1'),('E07','https://www.researchgate.net/publication/380386867_Error_Estimates_of_Finite_Element_Method_for_the_Incompressible_Ferrohydrodynamics_Equations/links/680aebcb60241d51401a4d36/Error-Estimates-of-Finite-Element-Method-for-the-Incompressible-Ferrohydrodynamics-Equations.pdf'),('E03preview','https://www.global-sci.com/galley-file/25221'),('E10oa','https://api.elsevier.com/content/article/pii/S0021999125008435?httpAccept=text/xml')]
def run(job):
 key,url=job;r={'key':key,'url':url}
 try:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=20) as resp:data=resp.read();r['final_url']=resp.url
  path=OUT/(key+'-'+hashlib.sha256(url.encode()).hexdigest()[:7]+('.pdf' if data.startswith(b'%PDF') else '.html'));path.write_bytes(data)
  r.update(path=str(path),bytes=len(data),pdf=data.startswith(b'%PDF'))
  if r['pdf']:subprocess.run(['pdftotext','-layout',str(path),str(OUT/(key+'.txt'))],check=True,stderr=subprocess.PIPE)
 except Exception as e:r['error']=str(e)
 return r
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as p:res=list(p.map(run,jobs))
(OUT/'retrieval-alternatives.json').write_text(json.dumps(res,ensure_ascii=False,indent=2),encoding='utf-8')
for r in res:print(json.dumps(r,ensure_ascii=False))
