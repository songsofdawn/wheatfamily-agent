"""获取 Phase 02B 的蛋白档案、已发表结构和对照记录。"""
from concurrent.futures import ThreadPoolExecutor
import logging
import hashlib
import subprocess
from urllib.parse import urljoin

from common import read_tsv, write_tsv
from families.fetch_references import fetch_asset


def collect(root, project):
    raw = project / "reference/raw"
    raw.mkdir(parents=True, exist_ok=True)
    sources = read_tsv(project / "config/sources.tsv")
    for control in read_tsv(project / "config/controls.tsv"):
        acc = control["accession"]
        sources.append(dict(kind="uniprot", label=acc, version="2026_04", filename=acc + ".json",
                            url=f"https://rest.uniprot.org/uniprotkb/{acc}.json"))
    def download(row):
        try:
            if row["kind"] == "maize_pep":
                destination = raw / row["filename"]
                if not destination.is_file():
                    partial = destination.with_suffix(".gz.part")
                    subprocess.run(["curl.exe", "-fsSL", "--retry", "2", "-A", "Mozilla/5.0",
                                    "-C", "-", "-o", str(partial), row["url"]], check=True)
                    partial.replace(destination)
                checksum = raw / "B73_RefGen_v1.md5"
                if not checksum.is_file():
                    subprocess.run(["curl.exe", "-fsSL", "-A", "Mozilla/5.0", "-o", str(checksum),
                                    urljoin(row["url"], checksum.name)], check=True)
                expected = next(line.split()[0] for line in checksum.read_text().splitlines()
                                if line.endswith(row["filename"]))
                with destination.open("rb") as handle:
                    if hashlib.file_digest(handle, "md5").hexdigest() != expected:
                        raise ValueError("MaizeGDB MD5 校验失败")
            result = fetch_asset(root, raw, row["filename"], row["url"])
            if row["kind"] == "maize_pep":
                result.update(official_checksum="MD5:" + expected, status="official_verified")
            if row["kind"] == "pep":
                checksum_file = row["label"] + ".CHECKSUMS.txt"
                try:
                    checksum = fetch_asset(root, raw, checksum_file, urljoin(row["url"], "CHECKSUMS"))
                except OSError as error:
                    return row | result | {"error": "官方文件校验清单未取得：" + " ".join(str(error).split())}
                with (root / checksum["path"]).open() as handle:
                    expected = next((line.split()[:2] for line in handle
                                     if line.split() and line.split()[-1] == row["filename"]), None)
                if expected:
                    from download_genomes import bsd_sum
                    value = bsd_sum(root / result["path"], {"windows_bsd_sum": None})
                    if int(expected[0]) != int(value):
                        raise ValueError("官方 BSD 校验值不一致")
                    result.update(official_checksum="BSD:" + expected[0], status="official_verified")
            return row | result
        except (OSError, ValueError, EOFError, subprocess.SubprocessError, StopIteration) as error:
            logging.warning("来源 %s：%s", row["label"], error)
            return row | dict(status="unavailable", error=" ".join(str(error).split()))
    with ThreadPoolExecutor(max_workers=6) as pool:
        results = list(pool.map(download, sources))
    write_tsv(project / "reference/source_manifest.tsv",
              "kind label version filename url status path bytes local_sha256 official_checksum acquired_at error".split(),
              results)
    return results
