from pathlib import Path
import json,re,hashlib,subprocess,zipfile
from pypdf import PdfReader
from PIL import Image,ImageDraw
root=Path(__file__).parent;qa=root/'qa';pages=qa/'pages';pages.mkdir(parents=True,exist_ok=True)
_archive=root.resolve().parents[2]/'90_历史档案/01_稿件版本/06_FHD文献与模型汇编/连续方程汇编'
_source=root/'main.tex'
_pdf=root/'build'/'main.pdf'
if not _source.exists(): _source=_archive/'FHD连续方程汇编_v1.tex'
if not _pdf.exists(): _pdf=_archive/'FHD连续方程汇编_v1.pdf'
pdf=_pdf;reader=PdfReader(pdf)
files=['local-single.tex','new-single.tex','local-two.tex','new-two.tex']
tex='\n'.join((root/f).read_text(encoding='utf-8') for f in files)
log=(root/'build'/'main.log').read_text(encoding='utf-8',errors='replace')
bbl=(root/'build'/'main.bbl').read_text(encoding='utf-8')
bib=(root/'references.bib').read_text(encoding='utf-8')
keys=set(re.findall(r'@article\{([^,]+),',bib));cites=set(re.findall(r'\\cite\{([^}]+)\}',tex))
manifest=json.loads((root.parent.parent/'05_原始文献与提取记录/source-manifest.json').read_text(encoding='utf-8'))
changes=[m['key'] for m in manifest if hashlib.sha256(Path(m['path']).read_bytes()).hexdigest()!=m['sha256']]
texts=[p.extract_text() or '' for p in reader.pages]
(qa/'pdf-text.txt').write_text('\n\n'.join(f'=== PDF {i+1} ===\n'+t for i,t in enumerate(texts)),encoding='utf-8')
report=dict(pdf_pages=len(reader.pages),single_phase_papers=8,two_phase_papers=9,paper_sections=len(re.findall(r'\\section\{',tex)),bibliography_items=len(re.findall(r'\\bibitem',bbl)),missing_citations=sorted(cites-keys),undefined_reference_warning=bool(re.search(r'undefined|Rerun to get cross-references right',log,re.I)),overfull_boxes=len(re.findall('Overfull',log)),missing_glyphs='Missing character' in log,source_hash_changes=changes,scope='Continuous model transcription and visual/citation QA; full-text version limitations recorded in source appendix.')
assert keys==cites and len(keys)==17 and report['paper_sections']==17 and report['bibliography_items']==17
assert not report['undefined_reference_warning'] and not report['missing_glyphs'] and not changes and not report['overfull_boxes']
assert not any(word in tex for word in ['SAV','IEQ','ZEC','BDF2','算法','误差分析'])
(qa/'verification.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
subprocess.run([r'C:\Users\A\.cache\codex-runtimes\codex-primary-runtime\dependencies\native\poppler\Library\bin\pdftoppm.exe','-scale-to','1500','-png',str(pdf),str(pages/'page')],check=True,stderr=subprocess.PIPE)
images=sorted(pages.glob('page-*.png'))
for start in range(0,len(images),8):
 sheet=Image.new('RGB',(1200,900),'#edf0f4');d=ImageDraw.Draw(sheet)
 for j,p in enumerate(images[start:start+8]):
  im=Image.open(p).convert('RGB');im.thumbnail((285,405));x=(j%4)*300+(300-im.width)//2;y=(j//4)*450+25
  sheet.paste(im,(x,y));d.text((x,y-20),f'PDF {start+j+1}',fill='black')
 sheet.save(qa/f'contact-{start//8+1}.png')
with zipfile.ZipFile(root/'FHD连续方程汇编_LaTeX源码.zip','w',zipfile.ZIP_DEFLATED) as z:
 for p in root.iterdir():
  if p.is_file() and p.suffix in ('.tex','.bib','.md','.json','.py'):z.write(p,Path('FHD-continuous-models')/p.name)
print(json.dumps(report,ensure_ascii=False,indent=2))
