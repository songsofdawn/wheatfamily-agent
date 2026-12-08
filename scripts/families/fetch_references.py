"""下载并验证有明确来源的原始参考快照。"""

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
import gzip
import json
import logging
from xml.etree import ElementTree
import zipfile

import yaml

from common import atomic_bytes, curl, json_bytes, read_tsv, write_tsv
from .inputs import sha256

CST = timezone(timedelta(hours=8))
INTERPRO = "https://www.ebi.ac.uk/interpro/api/entry/pfam"
UNIPROT = "https://rest.uniprot.org/uniprotkb"
PDB = "https://files.rcsb.org/download"
MANIFEST_FIELDS = "asset status source path bytes local_sha256 official_checksum acquired_at error".split()
SETTINGS = dict(curl="curl", request_timeout_seconds=22, transfer_timeout_seconds=55, connect_timeout_seconds=12)


def timestamp():
    return datetime.now(CST).isoformat(timespec="seconds")


def config(project, name):
    return yaml.safe_load((project / "config" / name).read_text(encoding="utf-8"))


def validate_asset(path, name):
    if name.endswith(".json"):
        payload = json.loads(path.read_bytes())
        if not payload or not isinstance(payload, dict):
            raise ValueError("无效的 JSON 记录")
    elif name.endswith(".xml"):
        if ElementTree.parse(path).getroot().tag != "article":
            raise ValueError("XML 缺少 JATS article")
    elif name.endswith(".zip"):
        with zipfile.ZipFile(path) as archive:
            if not archive.namelist() or archive.testzip():
                raise ValueError("ZIP 读取校验失败")
    elif name.endswith(".gz"):
        with gzip.open(path, "rb") as handle:
            header = handle.readline()
            if name.endswith(".hmm.gz") and not header.startswith(b"HMMER3/"):
                raise ValueError("缺少 HMMER3 文件头")
            if ".pep." in name and not header.startswith(b">"):
                raise ValueError("缺少蛋白 FASTA 文件头")
            while handle.read(1024 * 1024):
                pass
    elif name.endswith(".cif") and not path.read_bytes().startswith(b"data_"):
        raise ValueError("缺少 mmCIF 文件头")


def fetch_asset(root, directory, name, url):
    path = directory / name
    receipt = path.with_name(path.name + ".receipt.json")
    row = dict(asset=name, source=url, path=path.relative_to(root).as_posix(), official_checksum="NA")
    if path.is_file() and receipt.is_file():
        saved = json.loads(receipt.read_bytes())
        if saved["source"] != url or saved["local_sha256"] != sha256(path):
            raise ValueError(f"参考快照的来源或哈希发生变化：{name}")
        return saved
    part = path.with_name(path.name + ".part")
    if not path.is_file():
        options = ("--retry", "1", "-C", "-", "-o", str(part))
        response = curl(SETTINGS, url, options, transfer=True)
        if response.returncode in (33, 36, 63):
            response = curl(SETTINGS, url, ("--retry", "1", "-o", str(part)), transfer=True)
        if response.returncode:
            raise OSError(response.stderr.decode(errors="replace").strip())
        try:
            validate_asset(part, name)
        except (ValueError, OSError, EOFError, ElementTree.ParseError, zipfile.BadZipFile):
            part.unlink(missing_ok=True)
            raise
        part.replace(path)
    else:
        validate_asset(path, name)
    row.update(status="local_verified", bytes=path.stat().st_size, local_sha256=sha256(path),
               acquired_at=timestamp())
    atomic_bytes(receipt, json_bytes(row))
    return row


def fetch_all(root, project):
    settings = config(project, "sdr_reference.yaml")
    sources = dict(settings["assets"])
    for accession in settings["models"]:
        sources[f"{accession}.json"] = f"{INTERPRO}/{accession}/"
        sources[f"{accession}.hmm.gz"] = f"{INTERPRO}/{accession}/?annotation=hmm"
    for row in read_tsv(project / "config/curated_references.tsv"):
        accession = row["accession"]
        sources[f"UniProt_{accession}.json"] = f"{UNIPROT}/{accession}.json"
    for accession in settings["structure_accessions"]:
        sources[f"{accession}.cif"] = f"{PDB}/{accession}.cif"

    directory = project / "reference/raw"
    directory.mkdir(parents=True, exist_ok=True)

    def download(pair):
        name, url = pair
        try:
            return fetch_asset(root, directory, name, url)
        except (ValueError, OSError, EOFError, ElementTree.ParseError, zipfile.BadZipFile) as error:
            message = " ".join(str(error).split())
            logging.warning("参考资料获取或校验失败 %s：%s", name, message)
            return dict(asset=name, source=url, status="unavailable", error=message)

    with ThreadPoolExecutor(max_workers=6) as executor:
        rows = list(executor.map(download, sources.items()))
    write_tsv(project / "reference/metadata/reference_manifest.tsv", MANIFEST_FIELDS, rows)
    return {row["asset"]: row for row in rows if row["status"] == "local_verified"}
