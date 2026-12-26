from pathlib import Path
import json,urllib.request,concurrent.futures,hashlib,subprocess
OUT=Path(__file__).parent.parent/'05_原始文献与提取记录/continuous-source-evidence'
jobs=[('E01','https://arxiv.org/pdf/2208.05118'),('E10','https://scholarsmine.mst.edu/cgi/viewcontent.cgi?article=2786&context=math_stat_facwork'),('E03','https://global-sci.com/index.php/JCM/article/download/12653/25221/26451'),('E18','https://research.me.udel.edu/lwang/reprints/'),('E12J','https://epubs.siam.org/doi/pdf/10.1137/25M1772769')]
def run(job):
 key,url=job;r={'key':key,'url':url}
 try:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=25) as resp:data=resp.read();r['final_url']=resp.url
  path=OUT/(key+'-'+hashlib.sha256(url.encode()).hexdigest()[:7]+('.pdf' if data.startswith(b'%PDF') else '.html'));path.write_bytes(data)
  r.update(path=str(path),bytes=len(data),pdf=data.startswith(b'%PDF'))
  if r['pdf']:subprocess.run(['pdftotext','-layout',str(path),str(OUT/(key+'.txt'))],check=True,stderr=subprocess.PIPE)
 except Exception as e:r['error']=str(e)
 return r
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as p:res=list(p.map(run,jobs))
(OUT/'retrieval-more.json').write_text(json.dumps(res,ensure_ascii=False,indent=2),encoding='utf-8')
for r in res:print(json.dumps(r,ensure_ascii=False))
