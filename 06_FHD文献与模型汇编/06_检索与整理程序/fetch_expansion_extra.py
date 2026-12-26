import json, pathlib, urllib.request, urllib.parse, time
ROOT=pathlib.Path(__file__).parent.parent/'03_作者与研究方向'
tasks=[('query','Ferrofluid dynamics with a free energy magnetic model in the simplified lattice Boltzmann method'),('doi','10.4208/jcm.2402-m2023-0181'),('doi','10.1007/s11425-024-2393-y')]
for kind,value in tasks:
    url='https://api.crossref.org/works/'+urllib.parse.quote(value,safe='') if kind=='doi' else 'https://api.crossref.org/works?rows=1&query.title='+urllib.parse.quote(value)
    try:
        m=json.load(urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'FHDResearchMetadata/1.0'}),timeout=30))['message']
        if kind=='query':m=m['items'][0]
        (ROOT/(m['DOI'].replace('/','_')+'.json')).write_text(json.dumps(m,ensure_ascii=False,indent=2),encoding='utf-8')
        print(json.dumps({k:m.get(k) for k in ['DOI','title','author','container-title','volume','issue','page','article-number','published-online','published-print','abstract']},ensure_ascii=False))
    except Exception as e:print(value,str(e))
    time.sleep(2)
