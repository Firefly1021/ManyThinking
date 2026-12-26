from pathlib import Path
import hashlib, json, subprocess
from pypdf import PdfReader

ROOT = Path(r'D:\CelianFile\CelianFile\Article\FHD')
OUT = Path(__file__).resolve().parent.parent / '05_原始文献与提取记录'
TEXT = OUT / 'source-text'
TEXT.mkdir(parents=True, exist_ok=True)
old = json.loads((ROOT / '_分类清单.json').read_text(encoding='utf-8-sig'))
by_path = {x['relative_path']: x for x in old}
rows = []
new_id = 0
for p in sorted(ROOT.rglob('*.pdf')):
    rel = p.relative_to(ROOT).as_posix()
    meta = by_path.get(rel, {})
    if meta:
        key = f"R{meta['id']:02d}"
    else:
        new_id += 1
        key = f'N{new_id:02d}'
    reader = PdfReader(str(p))
    typ = meta.get('document_type', '待核验')
    excluded = any(s in typ for s in ['专著', '编著'])
    texts = []
    if not excluded:
        dst = TEXT / f'{key}.txt'
        subprocess.run(['pdftotext', '-layout', '-enc', 'UTF-8', str(p), str(dst)], check=True)
        texts = dst.read_text(encoding='utf-8').split('\f')
        (TEXT / f'{key}-first.txt').write_text('\n'.join(f'=== PDF PAGE {i+1} ===\n{t}' for i,t in enumerate(texts[:3])), encoding='utf-8')
    rows.append(dict(key=key, path=str(p), relative_path=rel, title=meta.get('title', ''),
        pages=len(reader.pages), document_type=typ, sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
        indexed_hash_matches=(meta.get('sha256')==hashlib.sha256(p.read_bytes()).hexdigest()) if meta else None,
        excluded_book=excluded, text_path=str(TEXT/f'{key}.txt') if not excluded else None,
        metadata={str(k):str(v) for k,v in (reader.metadata or {}).items()}))
(OUT/'source-manifest.json').write_text(json.dumps(rows, ensure_ascii=False, indent=2), encoding='utf-8')
(OUT/'inventory.tsv').write_text('key\tpages\ttype\ttitle\tpath\n'+'\n'.join(f"{x['key']}\t{x['pages']}\t{x['document_type']}\t{x['title']}\t{x['relative_path']}" for x in rows), encoding='utf-8')
print(json.dumps({'pdf_count':len(rows),'books_excluded':sum(x['excluded_book'] for x in rows),'hash_mismatches':[x['key'] for x in rows if x['indexed_hash_matches'] is False]},ensure_ascii=False))
