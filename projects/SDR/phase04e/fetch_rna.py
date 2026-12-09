"""断点续传 ENA 完整双端 FASTQ，仅发布大小和 MD5 同时吻合的文件。"""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
from pathlib import Path
import re
import sys
import time
from urllib.request import Request, urlopen

OUT = Path("projects/SDR/phase04e")
DEST = OUT / "runs/rna"
CHUNK = 16 * 1024 * 1024
RUNS = {"SRR15048201": ("Td", "Svevo"), "SRR11514769": ("Tdic", "Zavitan")}


def digest(path, algorithm):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, algorithm).hexdigest()


def fetch(row):
    url = row["url"]
    destination = DEST / url.rsplit("/", 1)[-1]
    partial = destination.with_suffix(".gz.part")
    total = row["expected_bytes"]
    attempts = 0
    codes = set()
    last_error = ""
    start_time = time.monotonic()
    while not destination.exists():
        position = partial.stat().st_size if partial.exists() else 0
        if position == total:
            if digest(partial, "md5") != row["expected_md5"]:
                last_error = "完整字节的 MD5 与 ENA 不一致"
                break
            partial.replace(destination)
            break
        if position > total or attempts >= 4:
            break
        until = min(position+CHUNK, total)-1
        request = Request(f"{url}?wheatfamily_range={position}-{until}",
                          headers={"Range":f"bytes={position}-{until}", "User-Agent":"WheatFamily/1.0",
                                   "Accept-Encoding":"identity"})
        try:
            with urlopen(request, timeout=14) as response:
                codes.add(str(response.status))
                actual_range = response.headers.get("Content-Range", "")
                if response.status == 206 and actual_range != f"bytes {position}-{until}/{total}":
                    raise OSError(f"HTTP 范围异常 {actual_range}")
                is_full_response = response.status == 200 and position == 0 and int(response.headers.get("Content-Length",0)) == total
                if response.status != 206 and not is_full_response:
                    raise OSError(f"HTTP 未确认数据位置 {response.status}, {actual_range}")
                with partial.open("ab") as handle:
                    while chunk := response.read(256 * 1024):
                        handle.write(chunk)
                received = partial.stat().st_size
                if received != (total if is_full_response else until+1):
                    raise OSError(f"响应提前停止 {received}/{until+1}")
                attempts = 0
                last_error = ""
                if (received//(256*1024*1024) > position//(256*1024*1024)):
                    print(destination.name, received, total, flush=True)
        except (OSError, ValueError) as exc:
            attempts += 1
            last_error = str(exc)
            time.sleep(attempts)
    valid = destination.is_file() and destination.stat().st_size == total and digest(destination,"md5") == row["expected_md5"]
    return row | dict(status="complete_verified" if valid else "incomplete_unusable",
                      bytes_on_disk=destination.stat().st_size if valid else (partial.stat().st_size if partial.exists() else 0),
                      sha256=digest(destination, "sha256") if valid else "NA", status_codes=";".join(sorted(codes)) or "NA",
                      last_error=last_error or "NA", elapsed_s=round(time.monotonic()-start_time,2),
                      local_path=destination.as_posix() if valid else "NA")


def main():
    DEST.mkdir(exist_ok=True, parents=True)
    source = OUT / "input_metadata/ENA_root.txt"
    with source.open(encoding="utf-8", newline="") as handle:
        source_rows = list(csv.DictReader(handle, delimiter="\t"))
    rows = []
    for row in source_rows:
        run = row["run_accession"]
        if run not in RUNS or row["library_layout"] != "PAIRED":
            continue
        species, cultivar = RUNS[run]
        members = zip(row["fastq_ftp"].split(";"), row["fastq_bytes"].split(";"), row["fastq_md5"].split(";"), strict=True)
        for path, expected_bytes, md5 in members:
            mate = re.search(r"_([12])\.fastq\.gz$", path)[1]
            rows.append(dict(species=species,cultivar=cultivar,run=run,BioSample=row["sample_accession"],
                             tissue="unknown_in_ENA_run_table",mate=mate,url="https://"+path,
                             expected_bytes=int(expected_bytes),expected_md5=md5))
    if len(rows) != 4:
        raise ValueError("缺少双端 ENA 文件登记")
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(fetch, rows))
    with (OUT/"full_rna_transfer_status.tsv").open("w",encoding="utf-8",newline="") as handle:
        writer=csv.DictWriter(handle,list(results[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print([(r["run"],r["mate"],r["status"],r["bytes_on_disk"]) for r in results],flush=True)
    return int(any(r["status"] != "complete_verified" for r in results))


if __name__ == "__main__":
    sys.exit(main())
