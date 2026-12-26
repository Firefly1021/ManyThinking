from pathlib import Path
import json,re,hashlib,csv,subprocess,zipfile
from pypdf import PdfReader
from PIL import Image,ImageDraw
root=Path(__file__).parent
papers=json.loads((root/'papers.json').read_text(encoding='utf-8'))
included_dois={r['doi'].lower() for r in papers}
raw=[json.loads(p.read_text(encoding='utf-8')) for p in sorted(root.glob('10.*.json')) if json.loads(p.read_text(encoding='utf-8'))['DOI'].lower() in included_dois]
(root/'crossref-summary.json').write_text(json.dumps([{'doi':r['DOI'],'title':r['title'],'authors':[a.get('given','')+' '+a.get('family','') for a in r.get('author',[])],'published_online':r.get('published-online'),'published_print':r.get('published-print')} for r in raw],ensure_ascii=False,indent=2),encoding='utf-8')
with (root/'papers.csv').open('w',encoding='utf-8-sig',newline='') as f:
    columns=['key','status','year','title','authors','journal','volume','issue','pages','doi','group','model_branch','overlap','seed','url']
    w=csv.DictWriter(f,fieldnames=columns);w.writeheader()
    for r in papers:w.writerow({k:'; '.join(r[k]) if isinstance(r[k],list) else r[k] for k in columns})
qa=root/'qa';pages=qa/'pages';pages.mkdir(parents=True,exist_ok=True)
pdf=root/'build'/'main.pdf';reader=PdfReader(pdf)
texts=[p.extract_text() or '' for p in reader.pages]
(qa/'pdf-text.txt').write_text('\n\n'.join(f'=== {i+1} ===\n'+t for i,t in enumerate(texts)),encoding='utf-8')
log=(root/'build'/'main.log').read_text(encoding='utf-8',errors='replace')
bbl=(root/'build'/'main.bbl').read_text(encoding='utf-8')
tex=(root/'main.tex').read_text(encoding='utf-8')
sources=json.loads((root.parent/'05_原始文献与提取记录/source-manifest.json').read_text(encoding='utf-8'))
changed=[s['key'] for s in sources if hashlib.sha256(Path(s['path']).read_bytes()).hexdigest()!=s['sha256']]
report=dict(pages=len(reader.pages),confirmed_journal_papers=sum(r['status']=='confirmed' for r in papers),single_phase=sum(r['group']=='单相 FHD' for r in papers),two_phase=sum(r['group']=='两相 FHD' for r in papers),date_pending=0,preprint=0,bibliography_items=len(re.findall(r'\\bibitem',bbl)),paper_sections=len(re.findall(r'\\section\{',tex)),undefined_citations=bool(re.search(r'undefined|Rerun to get cross-references',log,re.I)),overfull_boxes=len(re.findall(r'Overfull',log)),missing_glyphs=bool(re.search('Missing character',log)),source_pdf_count=len(sources),source_hash_changes=changed,scope='Bibliographic screening, provenance, citation integrity and PDF layout; not full-text model/theorem verification.')
(qa/'verification.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
assert report['bibliography_items']==19 and report['paper_sections']==19
assert not report['undefined_citations'] and not report['missing_glyphs'] and not changed
subprocess.run([r'C:\Users\A\.cache\codex-runtimes\codex-primary-runtime\dependencies\native\poppler\Library\bin\pdftoppm.exe','-scale-to','1500','-png',str(pdf),str(pages/'page')],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)
images=sorted(p for p in pages.glob('page-*.png') if int(p.stem.split('-')[-1])<=len(reader.pages))
for start in range(0,len(images),10):
    sheet=Image.new('RGB',(1300,780),'#eef0f3');d=ImageDraw.Draw(sheet)
    for j,p in enumerate(images[start:start+10]):
        im=Image.open(p).convert('RGB');im.thumbnail((245,350));x=(j%5)*260+(260-im.width)//2;y=(j//5)*390+26
        sheet.paste(im,(x,y));d.text((x,y-20),f'PDF {start+j+1}',fill='black')
    sheet.save(qa/f'contact-{start//10+1}.png')
with zipfile.ZipFile(root/'FHD作者扩展检索_LaTeX与书目.zip','w',zipfile.ZIP_DEFLATED) as z:
    for p in root.iterdir():
        if p.is_file() and (not p.name.startswith('10.') or p.stem.replace('_','/',1).lower() in included_dois) and p.suffix in ('.tex','.bib','.md','.json','.csv','.py'):z.write(p,p.name)
print(json.dumps(report,ensure_ascii=False,indent=2))
