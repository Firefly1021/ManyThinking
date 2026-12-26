"""Read-only extraction of the closest local papers, preserving page locators."""
from pathlib import Path
from pypdf import PdfReader
import hashlib,json,urllib.request

root=Path(r'D:\CelianFile\CelianFile\Article\FHD')
out=Path(__file__).parent/'01_模型与方法阅读卡'
out.mkdir(exist_ok=True)
patterns={
 'fhd2021':'2021 - Decoupled, Linear, and Unconditionally*',
 'fhd2023':'2023 - Reformulated Weak Formulation*',
 'fhd2025two':'2025 - A decoupled, linear, unconditionally stable*',
 'rosen2025':'2025 - Efficient Fully Discrete*',
 'rosen2026':'2026 - A fully discrete finite element method with second-order*',
 'mixed2024':'2024 - Energy-stable mixed finite element methods*',
 'boundary2015':'2015 - The equations of ferrohydrodynamics*',
 'unknown2026':'1-s2.0-S004578252600513X-main.pdf',
}
sources={key:next(root.rglob(pattern)) for key,pattern in patterns.items()}
download=out/'viscoelastic-maxwell-2024.pdf'
if not download.exists():
    urllib.request.urlretrieve('https://arxiv.org/pdf/2311.12667',download)
sources['maxwell2024']=download
manifest=[]
for key,path in sources.items():
    reader=PdfReader(path)
    pages=[p.extract_text() or '' for p in reader.pages]
    (out/(key+'.txt')).write_text('\n\n'.join(f'=== PDF PAGE {i+1} ===\n'+p for i,p in enumerate(pages)),encoding='utf-8')
    row={'id':key,'path':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
         'pages':len(pages),'keywords':{word:[i+1 for i,p in enumerate(pages) if word.lower() in p.lower()]
                  for word in ('eliminat','Schur','auxiliary','Step 1','Neumann','boundary','stabilization')},
         'first_page':pages[0][:3600]}
    manifest.append(row)
(out/'source-manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(manifest,ensure_ascii=False,indent=2))
