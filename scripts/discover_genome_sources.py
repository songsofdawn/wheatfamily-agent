import csv
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
from html.parser import HTMLParser
import logging
import os
from pathlib import PurePosixPath
import re
from urllib.parse import unquote, urljoin

from common import CORE, FILE_TYPES, FIELDS, MANIFEST, atomic_bytes, configure, parser, read_tsv, request, write_tsv


class DirectoryLinks(HTMLParser):
    def __init__(self, payload):
        super().__init__()
        self.files = set()
        self.feed(payload.decode("utf-8", errors="replace"))

    def handle_starttag(self, tag, attrs):
        if tag != "a":
            return
        href = unquote(dict(attrs).get("href", ""))
        if re.fullmatch(r"[A-Za-z0-9._-]+", href) and href not in {".", ".."}:
            self.files.add(href)


def official_index(root, settings):
    name = settings["species_index"]
    path = root / "database/metadata" / name
    if path.is_file():
        payload = path.read_bytes()
    else:
        payload = request(settings, f"{settings['base_url']}/{name}")
    reader = csv.DictReader(payload.decode().splitlines(), delimiter="\t")
    if not {"species", "assembly_accession", "genebuild", "taxonomy_id"} <= set(reader.fieldnames or []):
        raise ValueError("Ensembl 物种表缺少必需字段")
    entries = {entry["species"]: entry for entry in reader}
    if not path.exists():
        atomic_bytes(path, payload)
    return entries


def metadata_row(sid, config, entry, settings):
    if entry["assembly_accession"] != config["assembly_accession"]:
        raise ValueError(f"{sid} 组装号与锁定版本不同：{entry['assembly_accession']}")
    return {field: str(config[field]) for field in ("scientific_name", "common_name", "cultivar", "ploidy",
                                                   "genome_composition", "assembly_accession")} | {
        "species_id": sid, "taxonomy_id": entry["taxonomy_id"], "assembly_name": entry["assembly"],
        "annotation_version": entry["genebuild"] or "NA", "database": "Ensembl Plants",
        "database_release": str(settings["release"]),
        "source_page": f"{settings['archive_url']}/{config['source_id'].capitalize()}/Info/Annotation",
    }


def select_filename(kind, names, assembly, release):
    suffixes = {
        "genome": (".dna.toplevel.fa.gz", ".dna.primary_assembly.fa.gz"),
        "protein": (".pep.all.fa.gz",), "cds": (".cds.all.fa.gz",), "cdna": (".cdna.all.fa.gz",),
        "ncrna": (".ncrna.fa.gz", ".ncrna.all.fa.gz"),
        "gff3": (f".{release}.gff3.gz",),
    }[kind]
    for suffix in suffixes:
        candidates = sorted(name for name in names if name.casefold().endswith(f".{assembly.replace(' ', '_')}{suffix}".casefold()))
        if len(candidates) == 1:
            return candidates[0]
    raise ValueError(f"官方目录缺少与 {assembly} 匹配的单一 {kind} 文件")


def read_checksums(payload):
    entries = {}
    for line in payload.decode("utf-8", errors="replace").splitlines():
        parts = line.split(maxsplit=2)
        if len(parts) == 3 and parts[0].isdigit() and parts[1].isdigit():
            entries[parts[2]] = (str(int(parts[0])), str(int(parts[1])))
    if not entries:
        raise ValueError("官方 CHECKSUMS 格式无法解析")
    return entries


def discover_file(root, settings, row, config, kind):
    sid = row["species_id"]
    source_id = config["source_id"]
    location = f"gff3/{source_id}" if kind == "gff3" else f"fasta/{source_id}/{FILE_TYPES[kind]}"
    directory = f"{settings['base_url']}/{location}/"
    checksum_path = PurePosixPath("database/checksums", sid, kind, "CHECKSUMS")
    readme_path = PurePosixPath("database/genomes", sid, "metadata", kind, "README")
    checksums = {}
    auxiliary = []
    errors = []
    for name, path in (("CHECKSUMS", checksum_path), ("README", readme_path)):
        try:
            target = root / path
            data = target.read_bytes() if target.is_file() else request(settings, urljoin(directory, name))
            if not data.strip() or data.lstrip().lower().startswith((b"<!doctype html", b"<html")):
                raise ValueError("辅助文件为空或为 HTML")
            if name == "CHECKSUMS":
                checksums = read_checksums(data)
            if not target.exists():
                atomic_bytes(target, data)
            auxiliary.append(row | {"file_type": f"{kind}_{name.lower()}", "original_filename": name,
                                    "download_url": urljoin(directory, name), "local_path": path.as_posix(),
                                    "observed_size_bytes": str(len(data)), "local_sha256": hashlib.sha256(data).hexdigest(),
                                    "download_date": datetime.fromtimestamp(target.stat().st_mtime, timezone.utc).date().isoformat(),
                                    "validation_status": "file_verified_local", "notes": "官方辅助文件，无单独校验值",
                                    "download_status": "downloaded"})
        except (OSError, ValueError) as error:
            errors.append(str(error))
    assembly = config.get("file_assembly", row["assembly_name"])
    try:
        name = select_filename(kind, checksums, assembly, settings["release"])
    except ValueError:
        names = DirectoryLinks(request(settings, directory)).files
        name = select_filename(kind, names | checksums.keys(), assembly, settings["release"])
    checksum, blocks = checksums.get(name, ("NA", "NA"))
    local_path = PurePosixPath("database/genomes", sid, "raw", name).as_posix()
    url = urljoin(directory, name)
    notes = [] if checksum != "NA" else ["缺少该文件的官方校验值"]
    size = "NA"
    reachable = "planned"
    try:
        headers = request(settings, url, ("--head", "--output", os.devnull, "--write-out",
                                         "%{http_code}\n%header{content-length}"))
        status, _, content_length = headers.decode().partition("\n")
        if not status.startswith("2"):
            raise OSError(f"HTTP {status}")
        if content_length.strip().isdigit() and int(content_length) > 0:
            size = str(int(content_length))
            if blocks.isdecimal() and (int(size) + 1023) // 1024 != int(blocks):
                notes.append(f"HEAD 字节数 {size} 与官方块数不符")
                size = "NA"
    except OSError as error:
        reachable = "planned" if checksum != "NA" else "unreachable"
        notes.append(f"HEAD 未成功，依据官方校验表确认文件条目：{error}" if checksum != "NA" else str(error))
    if size == "NA":
        notes.append("远程未返回精确字节数，磁盘预检按官方 1024 字节块数的上限")
    notes.extend(errors)
    return [row | {"file_type": kind, "original_filename": name, "download_url": url,
                   "local_path": local_path, "official_checksum": checksum, "official_blocks": blocks,
                   "checksum_algorithm": "BSD sum" if checksum != "NA" else "NA",
                   "expected_size_bytes": size, "download_status": reachable,
                   "validation_status": "pending", "notes": "；".join(notes) or "NA"}, *auxiliary]


def discover(root, settings, species, kinds):
    index = official_index(root, settings)
    existing = {(row["species_id"], row["file_type"]): row for row in read_tsv(root / MANIFEST)}
    with ThreadPoolExecutor(max_workers=settings["parallel_downloads"]) as executor:
        tasks = {}
        for sid, config in species.items():
            entry = metadata_row(sid, config, index[config["source_id"]], settings)
            for kind in kinds:
                tasks[executor.submit(discover_file, root, settings, entry, config, kind)] = (entry, kind)
        for task in as_completed(tasks):
            entry, kind = tasks[task]
            sid = entry["species_id"]
            try:
                found = task.result()
            except (OSError, ValueError) as error:
                logging.warning("%s %s 检索失败：%s", sid, kind, error)
                found = [entry | {"file_type": kind, "download_status": "discovery_failed", "notes": str(error)}]
            for row in found:
                key = (sid, row["file_type"])
                previous = existing.get(key, {})
                if previous.get("download_status") == "downloaded" and row.get("download_url") == previous.get("download_url"):
                    for field in ("validation_status", "local_sha256", "observed_size_bytes", "download_date"):
                        row[field] = previous[field]
                    row["download_status"] = "downloaded"
                elif previous and row.get("download_status") == "discovery_failed":
                    continue
                existing[key] = row
            write_tsv(root / MANIFEST, FIELDS, existing.values())
            logging.info("%s %s 来源检索：%s", sid, kind, found[0]["download_status"])
    return list(existing.values())


def main():
    command = parser("从 Ensembl Plants 官方目录检索组装、注释和下载地址")
    command.add_argument("--types", choices=FILE_TYPES, nargs="+", default=list(CORE), help="计划检索的文件类型")
    args = command.parse_args()
    root, settings, species = configure(args)
    entries = discover(root, settings, species, args.types)
    ready = {(row["species_id"], row["file_type"]) for row in entries if row["download_status"] in {"planned", "downloaded"}}
    return int(any((sid, kind) not in ready for sid in species for kind in args.types))


if __name__ == "__main__":
    raise SystemExit(main())
