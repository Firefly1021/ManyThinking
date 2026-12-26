"""Try public publisher and public full-text repository routes; record actual access."""
import concurrent.futures
import hashlib
import json
import urllib.request
from pathlib import Path
import xml.etree.ElementTree as ET

ROOT = Path(__file__).parent
SOURCES = ROOT / "sources"
URLS = [
    ("pnas-publisher-pdf", "https://www.pnas.org/doi/pdf/10.1073/pnas.2536008123"),
    ("pmc-html", "https://pmc.ncbi.nlm.nih.gov/articles/PMC13229272/"),
    ("pmc-oa-metadata", "https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id=PMC13229272"),
    ("europepmc-fulltext-xml", "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13229272/fullTextXML"),
]


def fetch(item):
    name, url = item
    try:
        request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(request, timeout=18) as response:
            data = response.read()
            content_type = response.headers.get("Content-Type", "")
        suffix = ".pdf" if data.startswith(b"%PDF") else (".xml" if "xml" in content_type else ".html")
        path = SOURCES / ("qin-2026-thermomagnetic-" + name + suffix)
        path.write_bytes(data)
        row = {"route": name, "url": url, "status": "response_received; contents require inspection",
               "content_type": content_type, "bytes": len(data), "path": str(path),
               "sha256": hashlib.sha256(data).hexdigest()}
        if name == "europepmc-fulltext-xml":
            xml = ET.fromstring(data)
            extracted = "\n".join(" ".join(element.itertext()) for element in xml.iter()
                                  if element.tag in ("article-title", "title", "p", "disp-formula", "caption"))
            path.with_suffix(".txt").write_text(extracted, encoding="utf-8")
            row["xml_root"] = xml.tag
            row["paragraphs"] = len(xml.findall(".//p"))
        return row
    except Exception as error:
        return {"route": name, "url": url, "status": "access_failed", "error": str(error)}


with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
    results = list(pool.map(fetch, URLS))
(ROOT / "source-access-pnas-thermomagnetic.json").write_text(
    json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(results, ensure_ascii=False, indent=2))
