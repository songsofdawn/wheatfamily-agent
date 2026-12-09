"""复用 ENA 元数据和归档读段，追加可复现的压缩前缀样本。"""
import csv
from concurrent.futures import ThreadPoolExecutor
import io
import subprocess
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from base import OUT, P, R, RUN, emit, sha, tsv

DIR=RUN/"rna"
API="https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS="run_accession,experiment_accession,experiment_title,sample_title,scientific_name,library_strategy,library_layout,instrument_platform,fastq_ftp,fastq_bytes,fastq_md5"


def ena(accession):
    path=DIR/f"{accession}.tsv"
    if not path.exists():
        url=API+"?"+urlencode(dict(accession=accession,result="read_run",fields=FIELDS))
        for attempt in range(2):
            try:
                with urlopen(url,timeout=18) as response:
                    blob=response.read()
                break
            except OSError:
                if attempt==1:
                    raise
        if not blob.startswith(b"run_accession\t"):
            raise ValueError(accession)
        path.write_bytes(blob)
    return list(csv.DictReader(io.StringIO(path.read_text(encoding="utf-8")),delimiter="\t"))


def download_prefix(url,path,n):
    """请求确定长度前缀；已有压缩字节可按原 URL 续传。"""
    offset=path.stat().st_size if path.exists() else 0
    if offset>=n:
        return "cached_prefix", "NA"
    for attempt in range(3):
        offset=path.stat().st_size if path.exists() else 0
        if offset>=n:
            break
        try:
            header=path.with_suffix(".headers")
            temporary=path.with_suffix(".transfer")
            result=subprocess.run(["curl.exe","-fsSL","--connect-timeout","12","--max-time","90",
                                  "--range",f"{offset}-{n-1}","-D",str(header),"-o",str(temporary),url],
                                  capture_output=True,check=False)
            lines=header.read_text(encoding="latin-1").splitlines() if header.exists() else []
            content=next((c.split(":",1)[1].strip() for c in reversed(lines) if c.lower().startswith("content-range:")),"NA")
            if not content.startswith(f"bytes {offset}-") or not temporary.exists():
                raise OSError(f"服务器未确认区间 {offset}：{content}；curl={result.returncode}")
            with path.open("ab") as out,temporary.open("rb") as chunk:
                while offset<n and (data:=chunk.read(min(1024*1024,n-offset))):
                    out.write(data)
                    offset+=len(data)
            temporary.unlink()
            if offset>=n:
                return "HTTP_206",content
        except (OSError,ValueError) as exc:
            problem=str(exc)
            continue
        problem="服务器响应提前结束"
    return "partial_or_error",problem


def stage():
    DIR.mkdir(exist_ok=True)
    samples=[]
    studies=("PRJNA624178","PRJEB35461","SRR13762857","SRR31746182")
    archived={r["run"]:r for r in tsv(P/"04C/expression_source_manifest.tsv")}
    def safe_ena(a):
        try:
            res=ena(a)
            if res:
                return a,res,"ENA",len(res)
        except OSError as exc:
            print(f"{a}：元数据暂不可用 {exc}",flush=True)
        if a in archived:
            row=archived[a]
            mate1=row["fastq_source"].removeprefix("https://")
            fields=dict(run_accession=a,experiment_accession=row["experiment"],sample_title=row["sample"],
                        experiment_title=row["sample"],fastq_ftp=mate1+";"+mate1.replace("_1.fastq","_2.fastq"),
                        fastq_bytes=row["full_archive_bytes"]+";NA",fastq_md5=row["full_archive_md5"]+";NA")
            return a,[fields],"Phase04_receipt_mate1_only",1
        return a,[],"not_retrieved",0
    with ThreadPoolExecutor(max_workers=4) as pool:
        statuses=list(pool.map(safe_ena,studies))
    listings={a:res for a,res,_,_ in statuses}
    emit(OUT/"rna_metadata_status.tsv",[dict(accession=a,source=s,n_rows=n) for a,_,s,n in statuses])
    def tabletext(r):
        return (r["sample_title"]+" "+r["experiment_title"]+" "+r["scientific_name"]).casefold()
    for sp,accession,needle in (("Ta","PRJNA624178","chinese spring"),("Td","PRJNA624178","svevo"),
                                ("Tdic","PRJNA624178","zavitan"),("Sc","PRJEB35461","")):
        options=[r for r in listings[accession] if needle in tabletext(r) and r["instrument_platform"]=="ILLUMINA"
                 and r["library_strategy"]=="RNA-Seq" and r["fastq_bytes"]]
        if sp=="Sc":
            leafy=[r for r in options if "leaf" in tabletext(r)]
            options=leafy or options
        if not options:
            print(sp, [(r["sample_title"],r["experiment_title"],r["library_strategy"]) for r in listings[accession]][:20],flush=True)
            continue
        chosen=min(options,key=lambda r:int(r["fastq_bytes"].split(";")[0]))
        samples.append((sp,accession,chosen,(1,),48*1024*1024))
    for sp,rid in (("Aet","SRR31746182"),("Tu","SRR13762857")):
        samples.append((sp,rid,listings[rid][0],(1,2),96*1024*1024))
    def one(job):
        sp,accession,r,mate,cap=job
        rid=r["run_accession"]
        url="https://"+r["fastq_ftp"].split(";")[mate-1]
        raw_expected=r["fastq_bytes"].split(";")[mate-1]
        expected=int(raw_expected) if raw_expected!="NA" else cap
        path=DIR/f"{rid}_{mate}.sampled.fastq.gz"
        archived=R/"rna"/f"{rid}_{mate}.sampled.fastq.gz"
        cap=min(cap,expected)
        if archived.exists() and not path.exists():
            import shutil
            shutil.copyfile(archived,path)
        status, evidence=download_prefix(url,path,cap)
        return dict(species=sp,study_lookup=accession,run=rid,experiment=r["experiment_accession"],
                    sample_title=r["sample_title"],experiment_title=r["experiment_title"],mate=mate,
                    url=url,expected_full_bytes=raw_expected,expected_full_md5=r["fastq_md5"].split(";")[mate-1],
                    prefix_source=archived.as_posix() if archived.exists() else "ENA",
                    downloaded_bytes=path.stat().st_size if path.exists() else 0,
                    prefix_sha256=sha(path) if path.exists() else "NA",transfer_status=status,transfer_detail=evidence,
                    path=path.as_posix())
    work=[(s,a,r,m,cap) for s,a,r,ms,cap in samples for m in ms]
    with ThreadPoolExecutor(max_workers=8) as pool:
        rows=list(pool.map(one,work))
    emit(OUT/"rna_input_sources.tsv",rows)


if __name__=="__main__":
    stage()
