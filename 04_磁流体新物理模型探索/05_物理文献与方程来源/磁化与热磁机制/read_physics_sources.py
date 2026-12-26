"""Read public physics papers; preserve source PDFs and access evidence."""
import concurrent.futures
import hashlib
import json
import urllib.request
from pathlib import Path

from pypdf import PdfReader

ROOT = Path(__file__).parent
SOURCES = ROOT / "sources"
SOURCES.mkdir(exist_ok=True)
PAPERS = [
    ("ivanov-camp-2023-polydisperse", "https://www.pure.ed.ac.uk/ws/portalfiles/portal/334515620/20230322CampPhysRevE.107.034604VoR.pdf", "10.1103/PhysRevE.107.034604"),
    ("ilg-2019-diffusion-jump", "https://centaur.reading.ac.uk/85701/1/Ilg_ferroEggMC.pdf", "10.1103/PhysRevE.100.022608"),
    ("hardy-2024-particle-interface", "https://oro.open.ac.uk/100177/9/100177VOR.pdf", "10.1103/PhysRevE.110.044606"),
    ("hardy-2024-particle-interface-preprint", "https://arxiv.org/pdf/2407.18850", "10.1103/PhysRevE.110.044606"),
]


def fetch(item):
    name, url, doi = item
    path = SOURCES / (name + ".pdf")
    try:
        if not path.exists():
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=25) as response:
                raw = response.read()
            if not raw.startswith(b"%PDF"):
                raise ValueError("server did not return a PDF")
            path.write_bytes(raw)
        raw = path.read_bytes()
        reader = PdfReader(path)
        text = "\n\n".join("=== PDF PAGE %d ===\n%s" % (i+1, page.extract_text()) for i,page in enumerate(reader.pages))
        path.with_suffix(".txt").write_text(text, encoding="utf-8")
        return {"paper":name,"url":url,"doi":doi,"status":"source downloaded and extracted; reading depth recorded separately",
                "pages":len(reader.pages),"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest()}
    except Exception as exc:
        return {"paper":name,"url":url,"doi":doi,"status":"access_failed","error":str(exc)}


with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
    rows = list(pool.map(fetch, PAPERS))
(ROOT / "source-access.json").write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding="utf-8")
print(json.dumps(rows,ensure_ascii=False,indent=2))
