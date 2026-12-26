from pathlib import Path
import sys
base=Path(__file__).resolve().parent.parent/'05_原始文献与提取记录/source-text'
for spec in sys.argv[1:]:
    key, ran=spec.split(':')
    lo,hi=map(int,ran.split('-'))
    pages=(base/f'{key}.txt').read_text(encoding='utf-8').split('\f')
    for i in range(lo-1,min(hi,len(pages))):
        print(f'\n=== {key} PDF PAGE {i+1} ===')
        for line in pages[i].splitlines():
            s=line.strip()
            if not s or 'Downloaded ' in s or s.count('\\mathrm')>8:
                continue
            print(s)
