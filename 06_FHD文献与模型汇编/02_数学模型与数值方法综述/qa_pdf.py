from pathlib import Path
import hashlib,json,re,subprocess,zipfile
from pypdf import PdfReader
from PIL import Image,ImageOps,ImageDraw

root=Path(__file__).resolve().parent
qa=root/'qa'; pages=qa/'pages'; pages.mkdir(parents=True,exist_ok=True)
pdf=root/'build'/'main.pdf'
reader=PdfReader(str(pdf))
page_text=[p.extract_text() or '' for p in reader.pages]
(qa/'pdf-text.txt').write_text('\n\n'.join(f'=== PDF PAGE {i+1} ===\n{v}' for i,v in enumerate(page_text)),encoding='utf-8')
subprocess.run([r'C:\Users\A\.cache\codex-runtimes\codex-primary-runtime\dependencies\native\poppler\Library\bin\pdftoppm.exe',
 '-scale-to','1500','-png',str(pdf),str(pages/'page')],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)
images=sorted(p for p in pages.glob('page-*.png') if int(p.stem.split('-')[-1])<=len(reader.pages))
for start in range(0,len(images),10):
    sheet=Image.new('RGB',(1300,780),'#e9edf1'); draw=ImageDraw.Draw(sheet)
    for j,p in enumerate(images[start:start+10]):
        im=Image.open(p).convert('RGB'); im.thumbnail((245,350))
        x=(j%5)*260+(260-im.width)//2; y=(j//5)*390+26
        sheet.paste(im,(x,y)); draw.text((x,y-20),f'PDF {start+j+1}',fill='black')
    sheet.save(qa/f'contact-{start//10+1}.png')

tex='\n'.join(p.read_text(encoding='utf-8') for p in [root/'main.tex',root/'frontmatter.tex',*sorted((root/'chapters').glob('*.tex')),*sorted((root/'appendices').glob('*.tex'))])
bib=(root/'references.bib').read_text(encoding='utf-8')
keys=set(re.findall(r'@article\{([^,]+),',bib))
cited=set(k.strip() for block in re.findall(r'\\cite(?:\[[^\]]*\])?\{([^}]+)\}',tex) for k in block.split(','))
bbl=(root/'build'/'main.bbl').read_text(encoding='utf-8')
log=(root/'build'/'main.log').read_text(encoding='utf-8',errors='replace')
sources=json.loads((root.parent/'05_原始文献与提取记录/source-manifest.json').read_text(encoding='utf-8'))
mapping=dict(R09='rosensweig1985',R07='nochetto2016',R08='nochetto2019',R16='wuxie2025',R17='zhang2025',R03='dong2026',R10='zhang2021',R14='zhang2023',R06='keram2025',R19='chen2025',R15='zhang2024',R37='hu2018',R36='yuan2024',R02='wang2026',R28='lebedev2003')
selected=[dict(key=x['key'],cite_key=mapping[x['key']],relative_path=x['relative_path'],sha256=x['sha256'],pages=x['pages']) for x in sources if x['key'] in mapping]
(root/'model_sources.json').write_text(json.dumps(selected,ensure_ascii=False,indent=2),encoding='utf-8')
changed=[x['key'] for x in sources if hashlib.sha256(Path(x['path']).read_bytes()).hexdigest()!=x['sha256']]
report=dict(pdf_pages=len(reader.pages),model_chapters=len(re.findall(r'\\chapter\{', '\n'.join(p.read_text(encoding='utf-8') for p in (root/'chapters').glob('*.tex')))),
 paper_sections=len(re.findall(r'\\section\{','\n'.join(p.read_text(encoding='utf-8') for p in (root/'chapters').glob('*.tex')))),
 bibliography_entries=len(keys),printed_bibitems=len(re.findall(r'\\bibitem',bbl)),cited_keys=sorted(cited),
 missing_citations=sorted(cited-keys),uncited_entries=sorted(keys-cited),
 undefined_reference_warning=bool(re.search(r'undefined|Rerun to get cross-references right',log,re.I)),
 overfull_boxes=len(re.findall(r'Overfull',log)),missing_character_warning=bool(re.search('Missing character',log)),
 source_hash_changes=changed,pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest(),
 source_tex_characters=len(tex),scope='Model transcription and layout QA; not a re-proof of all source theorems')
(qa/'build-check.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))
assert len(keys)==15 and len(cited)==15 and report['paper_sections']==15 and report['model_chapters']==7
assert not report['missing_citations'] and not report['undefined_reference_warning'] and not changed
assert not report['overfull_boxes'] and not report['missing_character_warning']

archive=root/'FHD模型汇编_LaTeX源码.zip'
files=[root/'main.tex',root/'frontmatter.tex',root/'references.bib',root/'README.md',root/'model_sources.json',*sorted((root/'chapters').glob('*.tex')),*sorted((root/'appendices').glob('*.tex'))]
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for p in files: z.write(p,Path('FHD-models')/p.relative_to(root))
print(str(archive))
