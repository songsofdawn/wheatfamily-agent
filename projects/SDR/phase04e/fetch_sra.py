"""逐段获取 NCBI 公开 SRA 标准归档作为 ENA 完整传输的备选。"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import sys
from time import monotonic,sleep
from urllib.request import Request,urlopen

ROOT=Path("projects/SDR/phase04e/runs/sra")
ACCOUNTS=("SRR15048201","SRR11514769","SRR37105041")
BLOCK=32*1024*1024


def download(accession):
    dest=ROOT/accession
    dest.mkdir(exist_ok=True,parents=True)
    url=f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{accession}/{accession}"
    for attempt in range(4):
        try:
            with urlopen(Request(url,method="HEAD"),timeout=16) as response:
                size=int(response.headers["Content-Length"])
                tag=response.headers["ETag"].strip('"')
            break
        except OSError:
            if attempt==3:
                raise
            sleep(attempt+1)
    final=dest/(accession+".sra")
    if final.exists() and final.stat().st_size==size:
        return final
    def fetch(start):
        end=min(start+BLOCK,size)-1
        target=dest/f"{start:012d}.bin"
        part=target.with_suffix(".part")
        if target.exists() and target.stat().st_size==end-start+1:
            return target
        for n in range(4):
            try:
                request=Request(url, headers={"Range":f"bytes={start}-{end}","If-Match":f'"{tag}"'})
                with urlopen(request,timeout=18) as handle, part.open("wb") as out:
                    if handle.headers.get("Content-Range")!=f"bytes {start}-{end}/{size}":
                        raise OSError(f"SRA range unverified: {handle.headers.get('Content-Range')}")
                    shutil.copyfileobj(handle,out,1024*1024)
                if part.stat().st_size!=end-start+1:
                    raise OSError("SRA partial range")
                part.replace(target)
                return target
            except OSError:
                if n==3:
                    raise
                sleep(n+1)
    ranges=list(range(0,size,BLOCK))
    print(accession,size,tag,len(ranges),flush=True)
    started=monotonic()
    with ThreadPoolExecutor(max_workers=10) as workers, final.with_suffix(".sra.part").open("wb") as output:
        for i,source in enumerate(workers.map(fetch,ranges),start=1):
            with source.open("rb") as handle:
                shutil.copyfileobj(handle,output,1024*1024)
            if i%10==0:
                print(accession,i,len(ranges),round(monotonic()-started,1),flush=True)
    partial=final.with_suffix(".sra.part")
    assert partial.stat().st_size==size
    partial.replace(final)
    print("ARCHIVE_BYTES_COMPLETE_AWAITING_VDB_VALIDATION",final,flush=True)
    return final


if __name__=="__main__":
    for accession in (sys.argv[1:] or ACCOUNTS[:2]):
        if accession not in ACCOUNTS:
            raise ValueError(accession)
        download(accession)
