"""Fetch only public research pages into this task's research directory."""
import concurrent.futures
import json
import urllib.request
from html.parser import HTMLParser
from pathlib import Path


class TextParser(HTMLParser):
    def __init__(self):
        super().__init__()
        self.parts = []
        self.skip = 0
    def handle_starttag(self, tag, attrs):
        if tag in ("script", "style"):
            self.skip += 1
        if tag in ("p", "div", "section", "h1", "h2", "h3", "tr"):
            self.parts.append("\n")
        if tag == "math":
            for key, value in attrs:
                if key == "alttext":
                    self.parts.append(" [MATH " + value + "] ")
    def handle_endtag(self, tag):
        if tag in ("script", "style") and self.skip:
            self.skip -= 1
    def handle_data(self, data):
        if not self.skip:
            self.parts.append(data)


pages = {
    "fang-defm-2011.07287": "https://arxiv.org/html/2011.07287",
    "nst-1511.04381": "https://arxiv.org/html/1511.04381",
    "nst-two-phase-1601.06824": "https://arxiv.org/html/1601.06824",
    "wu-xie-2208.05118": "https://arxiv.org/html/2208.05118",
    "shliomis-sisc-2023": "https://epubs.siam.org/doi/full/10.1137/22M1499376",
    "sharp-interface-2026": "https://www.sciencedirect.com/science/article/pii/S0021999125008241",
    "brownian-comparison-2015": "https://pmc.ncbi.nlm.nih.gov/articles/PMC4474943/",
    "brownian-experiment-2016": "https://pmc.ncbi.nlm.nih.gov/articles/PMC5148099/",
}
dest = Path(__file__).with_name("sources") / "2026-10-24-magnetic"
dest.mkdir(exist_ok=True)


def fetch(item):
    name, url = item
    try:
        request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 research-source-reader"})
        with urllib.request.urlopen(request, timeout=20) as response:
            raw = response.read()
            status, final_url = response.status, response.url
        html = raw.decode("utf-8", errors="replace")
        parser = TextParser()
        parser.feed(html)
        cleaned = "\n".join(line.strip() for line in "".join(parser.parts).splitlines() if line.strip())
        (dest / (name + ".html")).write_text(html, encoding="utf-8")
        (dest / (name + ".txt")).write_text(cleaned, encoding="utf-8")
        return {"name": name, "url": url, "final_url": final_url, "status": status,
                "characters": len(cleaned), "first_text": cleaned[:180]}
    except Exception as exc:
        return {"name": name, "url": url, "error": type(exc).__name__ + ": " + str(exc)}


with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
    results = list(pool.map(fetch, pages.items()))
(dest / "access-log.json").write_text(json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(results, ensure_ascii=False, indent=2))
