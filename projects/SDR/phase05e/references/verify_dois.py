"""核对 DOI 注册元数据，逐项保留可验证回执。"""
import csv
import json
from pathlib import Path
from time import sleep
from urllib.error import URLError
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen

folder = Path(__file__).resolve().parent
with (folder / "doi_sources.tsv").open(encoding="utf-8", newline="") as handle:
    sources = list(csv.DictReader(handle, delimiter="\t"))


def get(url):
    request = Request(url, headers={"User-Agent": "Mozilla/5.0 WheatFamily-Agent/05E-1"})
    with urlopen(request, timeout=12) as response:
        return json.load(response)


query = " OR ".join(f'DOI:"{row["doi"]}"' for row in sources)
europe_url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urlencode(
    {"query": query, "format": "json", "pageSize": 50}
)
try:
    hits = {r["doi"].lower(): r for r in get(europe_url)["resultList"]["result"] if r.get("doi")}
except URLError as error:
    print(error)
    hits = {}

records = []
for source in sources:
    doi = source["doi"]
    crossref_url = "https://api.crossref.org/works/" + quote(doi, safe="/")
    if doi in hits:
        result = hits[doi]
        records.append({
            **source, "title": result["title"], "authors": result.get("authorString", ""),
            "year": result["pubYear"], "journal": result["journalTitle"],
            "volume": result.get("journalVolume", ""), "pages": result.get("pageInfo", ""),
            "registry": f'https://europepmc.org/article/{result["source"]}/{result["id"]}',
            "state": "VERIFIED",
        })
        continue
    try:
        result = get(crossref_url)["message"]
        if result["DOI"].lower() != doi:
            raise ValueError(result["DOI"])
        authors = [
            ", ".join(filter(None, (a.get("family"), a.get("given")))) or a["name"]
            for a in result.get("author", [])
        ]
        records.append({
            **source, "title": result["title"][0], "authors": "; ".join(authors),
            "year": (result.get("published-print") or result["published"])["date-parts"][0][0],
            "journal": result["container-title"][0], "volume": result.get("volume", ""),
            "pages": result.get("page") or result.get("article-number", ""),
            "registry": crossref_url, "state": "VERIFIED",
        })
    except URLError as error:
        records.append({**source, "state": "REVIEW", "registry": crossref_url, "error": str(error)})
    sleep(0.5)

(folder / "doi_verification.json").write_text(
    json.dumps(records, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
)
for row in records:
    print(row["id"], row["state"], row.get("year"), row.get("title", row.get("error")))
