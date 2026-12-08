import argparse
import csv
import gzip
import json
import logging
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import NamedTemporaryFile, TemporaryFile
import time

import yaml


ROOT = Path(__file__).resolve().parents[1]
CORE = {"genome": "dna", "protein": "pep", "cds": "cds", "cdna": "cdna", "gff3": "gff3"}
FILE_TYPES = CORE | {"ncrna": "ncrna"}
MANIFEST = "database/metadata/genome_manifest.tsv"
FIELDS = """species_id scientific_name common_name taxonomy_id cultivar ploidy genome_composition
assembly_name assembly_accession annotation_version database database_release file_type original_filename
download_url expected_size_bytes local_path observed_size_bytes checksum_algorithm official_checksum
local_sha256 download_date download_status validation_status notes official_blocks source_page""".split()


def parser(description):
    command = argparse.ArgumentParser(description=description)
    command.add_argument("--root", type=Path, default=ROOT, help="项目根目录")
    command.add_argument("--species", nargs="+", help="物种缩写，默认全部")
    return command


def configure(args):
    root = args.root.resolve(strict=True)
    with (root / "config/species.yaml").open(encoding="utf-8") as handle:
        species = yaml.safe_load(handle)
    with (root / "config/download_settings.yaml").open(encoding="utf-8") as handle:
        settings = yaml.safe_load(handle)
    selected = args.species or list(species)
    unknown = set(selected) - species.keys()
    if unknown:
        raise SystemExit(f"未配置的物种：{', '.join(sorted(unknown))}")
    (root / "logs").mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.StreamHandler(), logging.FileHandler(
                            root / "logs/phase01.log", encoding="utf-8")])
    return root, settings, {sid: species[sid] for sid in selected}


def all_species(root):
    with (root / "config/species.yaml").open(encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def atomic_bytes(path, contents):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp", delete=False) as handle:
        temporary = Path(handle.name)
        handle.write(contents)
    try:
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def read_tsv(path):
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(mode="w", newline="", encoding="utf-8", dir=path.parent,
                            prefix=f".{path.name}.", suffix=".tmp", delete=False) as handle:
        temporary = Path(handle.name)
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows({key: row.get(key, "NA") for key in fields} for row in rows)
    try:
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def json_bytes(value):
    return (json.dumps(value, indent=2, ensure_ascii=False) + "\n").encode()


def compression_open(path):
    return gzip.open(path, "rb") if path.name.endswith((".gz", ".gz.part")) else path.open("rb")


def transfer_size(path):
    try:
        with path.open("rb", buffering=0) as handle:
            return os.fstat(handle.fileno()).st_size
    except FileNotFoundError:
        return 0


def curl(settings, url, options=(), *, transfer=False, monitor_path=None):
    executable = settings["curl"]
    if os.name == "nt" and executable == "curl":
        executable = "curl.exe"
    if shutil.which(executable) is None:
        raise OSError("找不到配置中的 curl 程序")
    duration = settings["transfer_timeout_seconds"] if transfer else settings["request_timeout_seconds"]
    hosts = settings.get("no_proxy_hosts")
    route_options = ["--noproxy", hosts] if hosts else []
    command = [executable, "-q", "--silent", "--show-error", "--fail", "--location",
               "--proto", "=https", "--connect-timeout", str(settings["connect_timeout_seconds"]),
               "--max-time", str(duration), *route_options, *options, url]
    if monitor_path is None:
        return subprocess.run(command, capture_output=True, check=False)
    deadline = settings["idle_timeout_seconds"] + settings["connect_timeout_seconds"] + 5
    size = transfer_size(monitor_path)
    last_progress = time.monotonic()
    cutoff = last_progress + duration + 5
    with TemporaryFile(dir=monitor_path.parent) as output, TemporaryFile(dir=monitor_path.parent) as error:
        with subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=output, stderr=error) as child:
            reason = b""
            while child.poll() is None:
                time.sleep(2)
                current = transfer_size(monitor_path)
                if current != size:
                    size = current
                    last_progress = time.monotonic()
                now = time.monotonic()
                if now - last_progress >= deadline or now >= cutoff:
                    child.kill()
                    child.wait(timeout=15)
                    reason = "下载连接到达续传时限，已保留收到的数据".encode()
                    break
            output.seek(0)
            error.seek(0)
            return subprocess.CompletedProcess(command, 28 if reason else child.returncode,
                                               output.read(), error.read() + reason)


def request(settings, url, options=()):
    attempts = settings.get("metadata_attempts", settings["attempts"])
    for attempt in range(attempts):
        response = curl(settings, url, options)
        if response.returncode == 0:
            return response.stdout
        error = response.stderr.decode(errors="replace").strip()
        if "404" in error or "410" in error:
            break
        if attempt < attempts - 1:
            time.sleep(min(2 ** attempt, 8))
    raise OSError(f"访问失败（curl {response.returncode}） {url} {error}")
