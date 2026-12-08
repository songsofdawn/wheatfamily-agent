from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, as_completed, wait
from datetime import datetime, timezone
import errno
import gzip
import hashlib
from http.client import HTTPException
import logging
import os
from pathlib import Path
import shutil
import subprocess
import time
from urllib.error import HTTPError
from urllib.parse import urlsplit
from urllib.request import ProxyHandler, Request, build_opener, getproxies
import uuid
import zlib

from common import CORE, FILE_TYPES, FIELDS, MANIFEST, compression_open, configure, curl, parser, read_tsv, write_tsv


VALIDATED = {"file_verified_official", "file_verified_local"}
SEGMENT_BYTES = 64 * 1024 * 1024


class TransferInProgress(OSError):
    pass


def size_upper_bound(row):
    value = row["expected_size_bytes"]
    blocks = row["official_blocks"]
    if value.isdecimal():
        return int(value)
    return int(blocks) * 1024 if blocks.isdecimal() else None


def complete_size(size, row):
    expected = row["expected_size_bytes"]
    blocks = row["official_blocks"]
    return (size > 0 and (not expected.isdecimal() or size == int(expected))
            and (not blocks.isdecimal() or (size + 1023) // 1024 == int(blocks)))


def partial_path(path):
    return path.with_name(path.name + ".part")


def bsd_sum(path, settings):
    executable = shutil.which("sum")
    if not executable:
        configured = settings.get("windows_bsd_sum")
        if configured and Path(configured).is_file():
            executable = configured
    if not executable and os.name == "nt":
        git = shutil.which("git")
        if git:
            bundled_sum = Path(git).resolve().parent.parent / "usr/bin/sum.exe"
            if bundled_sum.is_file():
                executable = bundled_sum
    if executable:
        result = subprocess.run([executable, "-r", str(path)], capture_output=True, check=True)
        return str(int(result.stdout.split()[0]))
    checksum = 0
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            for byte in chunk:
                checksum = (((checksum >> 1) | ((checksum & 1) << 15)) + byte) & 0xFFFF
    return str(checksum)


def verify_file(path, row, settings):
    size = path.stat().st_size
    if not complete_size(size, row):
        raise ValueError(f"文件字节数 {size} 与官方字节数或块数不符")
    with path.open("rb") as handle:
        sha256 = hashlib.file_digest(handle, "sha256").hexdigest()
    if row["file_type"] in FILE_TYPES:
        with path.open("rb") as handle:
            if handle.read(2) != b"\x1f\x8b":
                raise ValueError("缺少 gzip 文件头，可能下载了错误页面")
        with compression_open(path) as handle:
            head = handle.read(4096)
            if row["file_type"] == "gff3":
                if not head.lstrip().startswith(b"##gff-version 3"):
                    raise ValueError("缺少 GFF3 文件头")
            elif not head.startswith(b">"):
                raise ValueError("缺少 FASTA 文件头")
            while handle.read(4 * 1024 * 1024):
                pass
    elif row["file_type"].endswith(("_readme", "_checksums")):
        with path.open("rb") as handle:
            if handle.read(512).lstrip().lower().startswith((b"<!doctype html", b"<html")):
                raise ValueError("辅助文件为 HTML 错误页面")
    official = row["official_checksum"]
    if official != "NA" and bsd_sum(path, settings) != official:
        raise ValueError("与官方 BSD 校验和不符")
    return {"observed_size_bytes": str(size), "local_sha256": sha256,
            "validation_status": "file_verified_official" if official != "NA" else "file_verified_local"}


def quarantine(path):
    path.rename(path.with_name(f"{path.name}.{uuid.uuid4().hex[:8]}.invalid"))


def publish(part, target, verification):
    if target.exists():
        raise FileExistsError(f"目标文件已存在：{target}")
    part.rename(target)
    return verification | {"download_status": "downloaded",
                           "download_date": datetime.now(timezone.utc).date().isoformat()}


def stream_https(settings, row, part, start, stop=None, proxy=None):
    url = row["download_url"]
    origin = urlsplit(url)
    exact_size = int(row["expected_size_bytes"])
    allowed = settings.get("no_proxy_hosts", "").split(",")
    if origin.scheme != "https" or origin.hostname not in allowed:
        raise ValueError("备用 HTTPS 客户端仅允许配置中的直连主机")
    last = exact_size if stop is None else stop
    byte_range = f"bytes={start}-" if stop is None else f"bytes={start}-{last - 1}"
    request = Request(url, headers={"Range": byte_range, "Accept-Encoding": "identity"})
    deadline = time.monotonic() + settings["transfer_timeout_seconds"]
    timeout = max(settings["connect_timeout_seconds"], settings["idle_timeout_seconds"])
    status = b"000"
    remaining = last - start
    routes = {"https": proxy} if proxy else {}
    try:
        with build_opener(ProxyHandler(routes)).open(request, timeout=timeout) as response:
            status = str(response.status).encode()
            final_url = urlsplit(response.geturl())
            expected_range = f"bytes {start}-{last - 1}/{exact_size}"
            if final_url.scheme != "https" or final_url.hostname != origin.hostname or response.status != 206 or response.headers.get("Content-Range") != expected_range:
                raise ValueError("服务端未返回预期的文件字节范围")
            with part.open("ab") as output:
                while remaining and time.monotonic() < deadline:
                    block = response.read1(min(1024 * 1024, remaining))
                    if not block:
                        break
                    output.write(block)
                    remaining -= len(block)
    except HTTPError as error:
        return subprocess.CompletedProcess([], 22, str(error.code).encode(), str(error).encode())
    except (OSError, HTTPException, ValueError) as error:
        return subprocess.CompletedProcess([], 56, status, str(error).encode())
    return subprocess.CompletedProcess([], 18 if remaining else 0, status,
                                       b"HTTPS stream ended before the expected size" if remaining else b"")


def download_segment(settings, row, part, start, stop):
    segment = part.with_name(f"{part.name}.{start}-{stop}.part")
    received = segment.stat().st_size if segment.is_file() else 0
    if received > stop - start:
        quarantine(segment)
        received = 0
    failures = 0
    attempt = 0
    proxy = getproxies().get("https") if settings.get("https_fallback_proxy") else None
    while received < stop - start and failures < settings["attempts"]:
        route = proxy if attempt % 2 else None
        result = stream_https(settings, row, segment, start + received, stop, proxy=route)
        attempt += 1
        size = segment.stat().st_size if segment.is_file() else 0
        failures = 0 if size > received else failures + 1
        received = size
        if result.returncode and received < stop - start:
            logging.warning("%s 字节段 %d–%d 已写入 %d 字节（%s）：%s", row["species_id"], start, stop - 1, received,
                            "代理" if route else "直连", result.stderr.decode(errors="replace"))
            time.sleep(min(2 ** failures, 8))
    return segment if received == stop - start else None


def stream_segments(settings, row, part, position):
    exact_size = int(row["expected_size_bytes"])
    segment_count = settings["https_segments"]
    next_start = position
    pending = {}
    complete = {}
    with ThreadPoolExecutor(max_workers=segment_count) as executor:
        while position < exact_size:
            while next_start < exact_size and len(pending) < segment_count and next_start - position < 12 * SEGMENT_BYTES:
                stop = min(exact_size, ((next_start // SEGMENT_BYTES) + 1) * SEGMENT_BYTES)
                task = executor.submit(download_segment, settings, row, part, next_start, stop)
                pending[task] = next_start
                next_start = stop
            finished, _ = wait(pending, return_when=FIRST_COMPLETED)
            failed = False
            for task in finished:
                start = pending.pop(task)
                segment = task.result()
                if segment is None:
                    failed = True
                else:
                    complete[start] = segment
            while position in complete:
                segment = complete.pop(position)
                length = segment.stat().st_size
                with segment.open("rb") as source, part.open("ab") as target:
                    shutil.copyfileobj(source, target, 1024 * 1024)
                segment.unlink()
                position += length
                logging.info("%s 分段合并进度 %d / %d 字节", row["species_id"], position, exact_size)
            if failed:
                return subprocess.CompletedProcess([], 18, b"206", "分段连接失败，已保存续传片段".encode())
    return subprocess.CompletedProcess([], 0, b"206", b"")


def download_one(root, settings, row):
    target = root / row["local_path"]
    part = partial_path(target)
    if target.is_file():
        if row["validation_status"] in VALIDATED and target.stat().st_size == int(row["observed_size_bytes"]):
            return {}
        return verify_file(target, row, settings) | {"download_status": "downloaded"}
    target.parent.mkdir(parents=True, exist_ok=True)
    error = "NA"
    if part.is_file() and size_upper_bound(row) and complete_size(part.stat().st_size, row):
        try:
            return publish(part, target, verify_file(part, row, settings))
        except (gzip.BadGzipFile, EOFError, ValueError, zlib.error):
            quarantine(part)
    stagnant = 0
    attempt = 0
    while stagnant < settings["attempts"]:
        attempt += 1
        start = part.stat().st_size if part.is_file() else 0
        options = ["--continue-at", "-", "--speed-time", str(settings["idle_timeout_seconds"]),
                   "--speed-limit", "128", "--output", str(part), "--write-out", "%{http_code}"]
        if settings.get("https_segments") and row["expected_size_bytes"].isdecimal():
            result = stream_segments(settings, row, part, start)
        elif settings.get("python_https") and row["expected_size_bytes"].isdecimal():
            result = stream_https(settings, row, part, start)
        else:
            result = curl(settings, row["download_url"], options, transfer=True, monitor_path=part)
        size = part.stat().st_size if part.is_file() else 0
        if result.returncode == 0 or (size_upper_bound(row) and complete_size(size, row)):
            try:
                verified = verify_file(part, row, settings)
                return publish(part, target, verified)
            except (gzip.BadGzipFile, EOFError, ValueError, zlib.error) as failure:
                error = str(failure)
                if size_upper_bound(row) is None or size >= size_upper_bound(row) - 1023:
                    quarantine(part)
            except FileNotFoundError:
                error = "下载未生成临时文件"
        else:
            error = result.stderr.decode(errors="replace").strip()
            if result.returncode == 33 and start > 0 and size == start:
                quarantine(part)
            if result.returncode == 23 and shutil.disk_usage(target.parent).free < settings["minimum_free_bytes"]:
                raise OSError(errno.ENOSPC, "下载盘空间不足", str(target))
        progressed = part.is_file() and part.stat().st_size > start
        stagnant = 0 if progressed else stagnant + 1
        logging.warning("%s %s 第 %d 次下载尝试：%s，临时文件 %d 字节", row["species_id"],
                        row["file_type"], attempt, error, size)
        if result.stdout == b"404":
            break
        if stagnant < settings["attempts"]:
            time.sleep(min(2 ** stagnant, 8))
    raise OSError(error)


def exclusive_transfer(root, settings, row):
    locks = root / "logs/transfers"
    locks.mkdir(parents=True, exist_ok=True)
    lock_file = locks / f"{row['species_id']}_{row['file_type']}.lock"
    with lock_file.open("a+b") as lock:
        lock.seek(0)
        try:
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as error:
            raise TransferInProgress(f"{row['species_id']} {row['file_type']} 已由另一个进程续传") from error
        return download_one(root, settings, row)


def wait_and_transfer(root, settings, row):
    while True:
        try:
            return exclusive_transfer(root, settings, row)
        except TransferInProgress as error:
            if not settings.get("wait_for_active_downloads"):
                raise
            logging.info("%s，等待该文件完成", error)
            time.sleep(30)


def run(root, settings, species, kinds, dry_run=False):
    rows = read_tsv(root / MANIFEST)
    planned = [row for row in rows if row["species_id"] in species and row["file_type"] in kinds
               and row["download_url"].startswith("https://") and row["local_path"] != "NA"
               and row["download_status"] != "unreachable"]
    complete = {(row["species_id"], row["file_type"]) for row in planned}
    missing = [(sid, kind) for sid in species for kind in kinds if (sid, kind) not in complete]
    for sid, kind in missing:
        logging.warning("%s %s 缺少已检索的下载地址", sid, kind)
    needed = 0
    unknown = 0
    for row in planned:
        target = root / row["local_path"]
        if target.is_file():
            continue
        estimate = size_upper_bound(row)
        if estimate is None:
            unknown += 1
        else:
            part = partial_path(target)
            needed += max(0, estimate - (part.stat().st_size if part.is_file() else 0))
        logging.info("%s %s 预计 %s 字节 %s", row["species_id"], row["file_type"],
                     estimate if estimate is not None else "未知", row["download_url"])
    free = shutil.disk_usage(root).free
    logging.info("下载计划 %d 个文件，已知待写入数据上限 %.2f GiB，大小未知 %d 个，目标盘可用 %.2f GiB",
                 len(planned), needed / 2**30, unknown, free / 2**30)
    if dry_run:
        return int(bool(missing))
    if free < needed + settings["minimum_free_bytes"]:
        raise OSError("目标盘可用空间低于下载计划所需空间")
    failures = len(missing)
    with ThreadPoolExecutor(max_workers=settings["parallel_downloads"]) as executor:
        tasks = {executor.submit(wait_and_transfer, root, settings, row): row for row in planned}
        for task in as_completed(tasks):
            row = tasks[task]
            try:
                row.update(task.result())
            except (OSError, ValueError, EOFError, zlib.error, subprocess.SubprocessError) as error:
                failures += 1
                row.update(download_status="failed", validation_status="failed")
                row["notes"] = f"{row['notes']}；下载或校验失败：{error}"
                logging.error("%s %s 失败：%s", row["species_id"], row["file_type"], error)
            else:
                logging.info("%s %s %s", row["species_id"], row["file_type"], row["validation_status"])
            write_tsv(root / MANIFEST, FIELDS, rows)
    return int(bool(failures))


def main():
    command = parser("在项目所在磁盘下载和校验基因组文件")
    command.add_argument("mode", choices=("dry-run", "download", "resume"))
    command.add_argument("--types", choices=FILE_TYPES, nargs="+", default=list(CORE))
    args = command.parse_args()
    root, settings, species = configure(args)
    return run(root, settings, species, args.types, dry_run=args.mode == "dry-run")


if __name__ == "__main__":
    raise SystemExit(main())
