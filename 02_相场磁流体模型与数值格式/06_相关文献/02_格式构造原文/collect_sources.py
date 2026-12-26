"""Read-only source inventory and author-copy retrieval for construction survey."""
from pathlib import Path
import hashlib, json, subprocess, urllib.request
from pypdf import PdfReader

ROOT=Path(__file__).resolve().parent
ASSETS=ROOT/'sources'
ASSETS.mkdir(exist_ok=True)
downloads=[
 ('shen-yang-2015','https://www.math.purdue.edu/~shen7/pub/SheY15.pdf'),
 ('guermond-shen-2003','https://www.oden.utexas.edu/media/reports/2003/0307.pdf'),
 ('pyo-shen-2007','https://www.math.purdue.edu/~shen7/pub/gauge.pdf'),
 ('shen-yang-2010','https://www.math.purdue.edu/~shen7/pub/CH_phase_field.pdf'),
]
result=[]
for sid,url in downloads:
    target=ASSETS/(sid+'.pdf')
    try:
        if not target.exists():
            request=urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'})
            with urllib.request.urlopen(request,timeout=35) as response:
                data=response.read()
            if not data.startswith(b'%PDF'):
                raise ValueError('Response was not a PDF')
            target.write_bytes(data)
        reader=PdfReader(target)
        pages=[page.extract_text() or '' for page in reader.pages]
        (ASSETS/(sid+'.txt')).write_text('\n'.join(
            f'=== PDF PAGE {i+1} ===\n{page}' for i,page in enumerate(pages)),encoding='utf-8')
        result.append(dict(id=sid,url=url,path=str(target),pages=len(pages),
            sha256=hashlib.sha256(target.read_bytes()).hexdigest(),status='downloaded and text extracted'))
    except Exception as error:
        result.append(dict(id=sid,url=url,status='access failure',error=str(error)))

# Original library PDFs remain untouched; extract only selected new method texts.
library=Path(r'D:\CelianFile\CelianFile\Article\FHD')
selected=[
 ('fhd2021','2021 - Decoupled, Linear, and Unconditionally Energy Stable Fully Discrete'),
 ('rosen2025','2025 - Efficient Fully Discrete Finite Element Scheme'),
 ('sharp2026','2026 - Sharp interface modeling and simulations'),
 ('nst2015','2015 - The equations of ferrohydrodynamics'),
 ('nonisothermal2026','2026 - A fully discrete decoupled scheme'),
 ('fhd2025two','2025 - A decoupled, linear, unconditionally stable, and fully discrete'),
]
for sid,prefix in selected:
    matches=[p for p in library.rglob('*.pdf') if p.name.startswith(prefix)]
    if len(matches)!=1:
        result.append(dict(id=sid,status='ambiguous local match',matches=[str(p) for p in matches]));continue
    source=matches[0]
    reader=PdfReader(source)
    pages=[page.extract_text() or '' for page in reader.pages]
    (ASSETS/(sid+'.txt')).write_text('\n'.join(
        f'=== PDF PAGE {i+1} ===\n{page}' for i,page in enumerate(pages)),encoding='utf-8')
    result.append(dict(id=sid,path=str(source),pages=len(pages),
        sha256=hashlib.sha256(source.read_bytes()).hexdigest(),status='local original read only; text extracted'))

(ROOT/'source-access.json').write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps(result,indent=2,ensure_ascii=False))
