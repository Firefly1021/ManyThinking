import json, pathlib, urllib.request, urllib.parse, concurrent.futures
ROOT=pathlib.Path(__file__).parent.parent/'03_作者与研究方向'
ROOT.mkdir(exist_ok=True)
DOIS='''10.1016/j.cnsns.2023.107330
10.4208/nmtma.OA-2022-0163
10.4208/jcm.2402-m2023-0181
10.1007/s11425-024-2393-y
10.1007/s10444-025-10249-5
10.1016/j.jcp.2025.114561
10.1002/zamm.202400025
10.1016/j.cma.2025.118018
10.1016/j.cnsns.2025.109271
10.1007/s10473-026-0223-1
10.1007/s42967-023-00347-w
10.1137/25M1772769
10.1016/j.cma.2026.119323
10.1016/j.matcom.2025.04.034
10.1016/j.compfluid.2023.105821
10.1063/5.0207888
10.1063/5.0349892
10.1016/j.apm.2024.115810
10.1063/5.0173602
10.1016/j.amc.2020.125769
10.1016/j.apm.2022.12.025
10.1063/5.0256574
10.1016/j.amc.2022.127503'''.splitlines()
def fetch(doi):
    url='https://api.crossref.org/works/'+urllib.parse.quote(doi,safe='')
    try:
        req=urllib.request.Request(url,headers={'User-Agent':'FHDLiteratureReview/1.0 (research metadata verification)'})
        data=json.load(urllib.request.urlopen(req,timeout=25))['message']
        (ROOT/(doi.replace('/','_')+'.json')).write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
        return {'doi':doi,'title':data.get('title'),'author':[a.get('given','')+' '+a.get('family','') for a in data.get('author',[])],'volume':data.get('volume'),'page':data.get('page'),'article':data.get('article-number'),'published':data.get('published'),'online':data.get('published-online'),'print':data.get('published-print'),'abstract':data.get('abstract','')}
    except Exception as e:return {'doi':doi,'error':str(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex: result=list(ex.map(fetch,DOIS))
(ROOT/'crossref-summary.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
for r in result: print(json.dumps(r,ensure_ascii=False))
