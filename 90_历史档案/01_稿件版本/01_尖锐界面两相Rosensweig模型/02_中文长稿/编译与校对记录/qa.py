import re, pathlib, collections
from PIL import Image,ImageDraw,ImageChops
import pypdfium2 as pdfium
from pypdf import PdfReader
base=str(pathlib.Path(__file__).resolve().parent.parent/'两相Rosensweig模型的ALE-BDF2格式_中文长稿_v3')
pdf=pdfium.PdfDocument(base+'.pdf')
print(len(pdf),'pages')
src=pathlib.Path(base+'.tex').read_text(encoding='utf8')
labels=re.findall(r'\\label\{([^}]+)\}',src)
references=re.findall(r'\\(?:eqref|ref)\{([^}]+)\}',src)
print('missing',set(references)-set(labels),'duplicates',[k for k,v in collections.Counter(labels).items() if v>1])
print('labels',len(labels),'references',len(references),'chinese',len(re.findall(r'[\u4e00-\u9fff]',src)))
print('headers',re.findall(r'\\(?:sub)?section\{(.*?)\}',src))
print('bad-text',[(x,src.count(x)) for x in ['功','载体','闭合条件','零接触','此前','本文的结论截至','读出','原稿','下一步我们','我们之前','拆开','试值','我认为','换句话说','上一版','历史相容性零修改','交给','合法网格'] if x in src])
texts=[]
for p in range(0,len(pdf),6):
    group=Image.new('RGB',(3*434,2*605),(201,201,201))
    for j in range(p,min(p+6,len(pdf))):
        page=pdf[j]
        tp=page.get_textpage()
        t=tp.get_text_range().replace('\r','')
        tp.close()
        texts.append(t)
        scale=2.0
        bitmap=page.render(scale=scale)
        im=bitmap.to_pil().convert('RGB')
        bitmap.close()
        if (j+1) in [1,2,6,8,9,10,13,15,16,18,21,22,23,24,25,26,27,28,29,30,31,32]:
            im.resize((911,1289),Image.Resampling.LANCZOS).save('page-%02d.png'%(j+1))
        bw=im.convert('L').point(lambda x:255 if x<184 else 0)
        bb=bw.crop((0,104,im.width,im.height-90)).getbbox()
        if len(t.strip())<300:print('SHORT PAGE',j+1)
        if not bb or bb[0]/scale < 60 or bb[2]/scale > 537:print('EDGE',j+1)
        if any(x in t for x in ['??','[?]','\ufffd','\u25a1\u25a1']):print('CHECK',j+1)
        group.paste(im.resize((422,595),Image.Resampling.LANCZOS),((j-p)%3*434+6,(j-p)//3*605+5))
        page.close()
    group.save('sheet-%02d.jpg'%(1+p//6),quality=90,subsampling=0)
pathlib.Path('rendered.txt').write_text('\n\f'.join(texts),encoding='utf8')
rd=PdfReader(base+'.pdf')
print('outline',len(rd.outline),'has links',sum(len(x['/Annots']) if '/Annots' in x else 0 for x in rd.pages))
print([(t.title,rd.get_destination_page_number(t)+1) for t in rd.outline if hasattr(t,'title')])
