"""Archive public original papers for the macroscopic-mechanism follow-up."""
import concurrent.futures
import hashlib
import json
import urllib.request
from pathlib import Path

from pypdf import PdfReader

ROOT = Path(__file__).parent
SOURCES = ROOT / "sources"
PAPERS = [
    ("tesanovic-2026-collective-magnetic-transport", "https://journals.aps.org/prfluids/pdf/10.1103/9vzx-5dyv", "10.1103/9vzx-5dyv"),
    ("nelsone-kitenbergs-2024-phase-separated-temperature", "https://arxiv.org/pdf/2402.11117", "10.1016/j.jmmm.2024.171880"),
    ("laalam-bazazi-2025-interfacial-viscoelasticity", "https://journals.aps.org/prfluids/pdf/10.1103/93gd-fjll", "10.1103/93gd-fjll"),
    ("li-2025-diffuse-interface-marangoni", "https://arxiv.org/pdf/2506.09945", "10.1017/jfm.2025.10895"),
]


def fetch(item):
    name, url, doi = item
    path = SOURCES / (name + ".pdf")
    try:
        if not path.exists():
            request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(request, timeout=25) as response:
                raw = response.read()
            if not raw.startswith(b"%PDF"):
                raise ValueError("server did not return a PDF")
            path.write_bytes(raw)
        raw = path.read_bytes()
        reader = PdfReader(path)
        extracted = "\n\n".join(
            "=== PDF PAGE %d ===\n%s" % (index + 1, page.extract_text())
            for index, page in enumerate(reader.pages)
        )
        path.with_suffix(".txt").write_text(extracted, encoding="utf-8")
        return {"paper": name, "url": url, "doi": doi,
                "status": "downloaded and extracted; reading depth is recorded separately",
                "pages": len(reader.pages), "bytes": len(raw),
                "sha256": hashlib.sha256(raw).hexdigest()}
    except Exception as error:
        return {"paper": name, "url": url, "doi": doi,
                "status": "access_failed", "error": str(error)}


SOURCES.mkdir(exist_ok=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
    results = list(pool.map(fetch, PAPERS))
(ROOT / "source-access-macroscopic-followup.json").write_text(
    json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8"
)
print(json.dumps(results, ensure_ascii=False, indent=2))
