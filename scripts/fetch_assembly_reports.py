from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import logging
from urllib.parse import quote
from xml.etree import ElementTree

from common import atomic_bytes, configure, parser, read_tsv, request, write_tsv


ENA = "https://www.ebi.ac.uk/ena/browser/api/xml"
ENA_REPORTS = "https://ftp.ebi.ac.uk/pub/databases/ena/assembly"
NCBI = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession"
FIELDS = "species_id assembly_accession file_type status download_url local_path observed_size_bytes local_sha256 notes".split()


def fetch(root, settings, sid, accession, kind):
    report = {"species_id": sid, "assembly_accession": accession, "file_type": kind}
    ena_error = ""
    if kind == "sequence_report":
        ena_url = f"{ENA_REPORTS}/{accession[:7]}/{accession[:10]}/{accession}_sequence_report.txt"
        try:
            options = settings | {"request_timeout_seconds": max(120, settings["request_timeout_seconds"])}
            payload = request(options, ena_url, ("--max-filesize", str(100 * 1024 ** 2)))
            first_line, _, content = payload.partition(b"\n")
            if not first_line.startswith(b"accession\tsequence-name\tsequence-length\t") or not content.strip():
                raise ValueError("ENA 序列报告缺少表头或数据")
            return save_pages(root, report | {"download_url": ena_url}, sid, kind, ".txt", [payload])
        except (OSError, ValueError) as error:
            ena_error = f"ENA {ena_url}：{error}；"
    if kind == "assembly_report":
        url = f"{ENA}/{accession}"
        trailer = ".xml"
    else:
        url = f"{NCBI}/{accession}/sequence_reports?page_size=1000"
        trailer = ".json"
    report["download_url"] = url
    try:
        payload = request(settings, url)
        if kind == "assembly_report":
            document = ElementTree.fromstring(payload)
            if document.tag not in {"ASSEMBLY", "ASSEMBLY_SET"} or accession.encode() not in payload:
                raise ValueError("报告缺少预期组装号或 XML 元素")
            pages = [payload]
        else:
            pages = []
            visited = set()
            while True:
                document = json.loads(payload)
                if not isinstance(document.get("reports"), list) or not document["reports"]:
                    raise ValueError("NCBI 序列报告缺少记录")
                pages.append(payload)
                token = document.get("next_page_token")
                if not token:
                    break
                if token in visited:
                    raise ValueError("NCBI 序列报告重复返回相同页码")
                visited.add(token)
                payload = request(settings, f"{url}&page_token={quote(token, safe='')}")
        return save_pages(root, report, sid, kind, trailer, pages)
    except (OSError, ValueError, AttributeError, ElementTree.ParseError) as error:
        return [report | {"status": "unavailable", "notes": ena_error + str(error)}]


def save_pages(root, report, sid, kind, trailer, pages):
    results = []
    for i, page in enumerate(pages, start=1):
        suffix = f".page-{i:04d}" if len(pages) > 1 else ""
        relative = f"database/genomes/{sid}/metadata/{kind}{suffix}{trailer}"
        atomic_bytes(root / relative, page)
        results.append(report | {"status": "downloaded", "local_path": relative,
                                 "observed_size_bytes": len(page), "local_sha256": hashlib.sha256(page).hexdigest(),
                                 "notes": "官方元数据，已计算本地 SHA-256"})
    return results


def main():
    args = parser("获取同一组装号的 ENA 组装报告和 NCBI 序列报告").parse_args()
    root, settings, species = configure(args)
    table = root / "database/metadata/assembly_reports.tsv"
    rows = read_tsv(table)
    done = {(row["species_id"], row["file_type"]) for row in rows
            if row["status"] == "downloaded" and (root / row["local_path"]).is_file()}
    with ThreadPoolExecutor(max_workers=min(3, settings["parallel_downloads"])) as executor:
        tasks = {executor.submit(fetch, root, settings, sid, config["assembly_accession"], kind): (sid, kind)
                 for sid, config in species.items() for kind in ("assembly_report", "sequence_report")
                 if (sid, kind) not in done}
        for task in as_completed(tasks):
            sid, kind = tasks[task]
            records = task.result()
            if records[0]["status"] == "downloaded" or not any(row["species_id"] == sid and row["file_type"] == kind and row["status"] == "downloaded" for row in rows):
                rows = [row for row in rows if (row["species_id"], row["file_type"]) != (sid, kind)] + records
            write_tsv(table, FIELDS, rows)
            logging.info("%s %s 状态：%s", sid, kind, records[0]["status"])


if __name__ == "__main__":
    main()
