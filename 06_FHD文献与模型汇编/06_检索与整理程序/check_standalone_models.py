from pathlib import Path
import re,json,zipfile,subprocess
from pypdf import PdfReader
from PIL import Image,ImageDraw
base=Path(__file__).parent;root=base.parent/'06_检索与整理程序/连续方程汇编生成资料';qa=root/'qa-standalone';qa.mkdir(exist_ok=True)
_archive=root.resolve().parents[2]/'90_历史档案/01_稿件版本/06_FHD文献与模型汇编/连续方程汇编'
_source=root/'main.tex'
_pdf=root/'build'/'main.pdf'
if not _source.exists(): _source=_archive/'FHD连续方程汇编_v1.tex'
if not _pdf.exists(): _pdf=_archive/'FHD连续方程汇编_v1.pdf'
tex=_source.read_text(encoding='utf-8');bib=(root/'references.bib').read_text(encoding='utf-8')
log=(root/'build'/'main.log').read_text(encoding='utf-8',errors='replace');bbl=(root/'build'/'main.bbl').read_text(encoding='utf-8')
keys=set(re.findall(r'@article\{([^,]+),',bib));cited=set(re.findall(r'\\cite\{([^}]+)\}',tex))
assert not re.search(r'local|arxiv|本地|consulted|journal identity',bib,re.I)
assert keys==cited and len(keys)==17
assert len(re.findall(r'\\chapter\{',tex))==2
assert len(re.findall(r'\\subsection\{',tex))==19
assert not re.search(r'\\(?:input|include)\b',tex)
for word in ['本地','PDF','来源','作者','算法','研究','附录','arXiv','待核','公开','文件夹','source-manifest']:
 assert word not in tex,word
assert not re.search(r'undefined|Overfull|Missing character',log,re.I)
reader=PdfReader(_pdf)
(qa/'pdf-text.txt').write_text('\n\n'.join(p.extract_text() or '' for p in reader.pages),encoding='utf-8')
subprocess.run([r'C:\Users\A\.cache\codex-runtimes\codex-primary-runtime\dependencies\native\poppler\Library\bin\pdftoppm.exe','-scale-to','1500','-png',str(_pdf),str(qa/'page')],check=True,stderr=subprocess.PIPE)
images=sorted(qa.glob('page-*.png'))
for start in range(0,len(images),8):
 sheet=Image.new('RGB',(1200,900),'#edf0f4');draw=ImageDraw.Draw(sheet)
 for j,p in enumerate(images[start:start+8]):
  im=Image.open(p).convert('RGB');im.thumbnail((285,405));x=(j%4)*300+(300-im.width)//2;y=(j//4)*450+25
  sheet.paste(im,(x,y));draw.text((x,y-20),f'PDF {start+j+1}',fill='black')
 sheet.save(qa/f'contact-{start//8+1}.png')
with zipfile.ZipFile(base.parent/'本/06_FHD文献与模型汇编/连续方程汇编/FHD连续方程汇编_v1.zip','w',zipfile.ZIP_DEFLATED) as z:
 for name in ['main.tex','references.bib']:z.write(_source if name=='main.tex' else root/name,name)
result={'pages':len(reader.pages),'chapters':2,'model_forms':19,'references':17,'external_input_files':0,'compiled':True}
(qa/'verification.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(result,ensure_ascii=False))
