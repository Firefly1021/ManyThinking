from pathlib import Path
import json,urllib.request,concurrent.futures,hashlib,re,subprocess
BASE=Path(__file__).parent;META=BASE.parent/'03_作者与研究方向';OUT=BASE.parent/'05_原始文献与提取记录/continuous-source-evidence';OUT.mkdir(exist_ok=True)
jobs=[
('E01','https://global-sci.org/index.php/nmtma/article/download/14442/28790/30020'),
('E02','https://arxiv.org/pdf/2206.03129'),
('E03','https://global-sci.org/index.php/JCM/article/download/12653/25221/26451'),
('E04','https://link.springer.com/content/pdf/10.1007/s10444-025-10249-5.pdf'),
('E05','https://onlinelibrary.wiley.com/doi/pdfdirect/10.1002/zamm.202400025'),
('E06','https://link.springer.com/content/pdf/10.1007/s10473-026-0223-1.pdf'),
('E07','https://link.springer.com/content/pdf/10.1007/s42967-023-00347-w.pdf'),
('E08','https://link.springer.com/content/pdf/10.1007/s11425-024-2393-y.pdf'),
('E10','https://scholarsmine.mst.edu/math_stat_facwork/1733/'),
('E12','https://arxiv.org/pdf/2507.03099'),
('E13','https://www.sciencedirect.com/science/article/pii/S0045793023000464/pdfft?isDTMRedir=true&download=true'),
('E14','https://www.sciencedirect.com/science/article/pii/S0378475425001685/pdfft?isDTMRedir=true&download=true'),
('E17','https://www.sciencedirect.com/science/article/pii/S0096300320307220/pdfft?isDTMRedir=true&download=true'),
('E18','https://www.sciencedirect.com/science/article/pii/S0307904X22006060/pdfft?isDTMRedir=true&download=true'),
('E19','https://www.sciencedirect.com/science/article/pii/S009630032200577X/pdfft?isDTMRedir=true&download=true')]
papers=json.loads((META/'papers.json').read_text(encoding='utf-8'))
for r in papers:
 m=json.loads((META/(r['doi'].replace('/','_')+'.json')).read_text(encoding='utf-8'))
 for link in m.get('link',[]):
  if link.get('content-type')=='application/pdf':jobs.append((r['key'],link['URL']))
def run(job):
 key,url=job;tag=hashlib.sha256(url.encode()).hexdigest()[:7];r={'key':key,'url':url}
 try:
  req=urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0 (research full-text retrieval)'})
  with urllib.request.urlopen(req,timeout=30) as response: data=response.read();r['final_url']=response.url
  suffix='.pdf' if data.startswith(b'%PDF') else '.html'
  path=OUT/(key+'-'+tag+suffix);path.write_bytes(data);r.update(path=str(path),bytes=len(data),pdf=suffix=='.pdf',sha256=hashlib.sha256(data).hexdigest())
  if suffix=='.pdf':
   tool=r'C:\Users\A\.cache\codex-runtimes\codex-primary-runtime\dependencies\native\poppler\Library\bin\pdftotext.exe'
   subprocess.run([tool,'-layout',str(path),str(path.with_suffix('.txt'))],check=True,stderr=subprocess.PIPE)
 except Exception as e:r['error']=str(e)
 return r
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:result=list(pool.map(run,jobs))
(OUT/'retrieval.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
for r in result:print(json.dumps(r,ensure_ascii=False))
