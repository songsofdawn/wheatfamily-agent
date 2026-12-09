"""验证完整标准 SRA 归档，流式写出完整两份生物 FASTQ。"""
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
from pathlib import Path
import subprocess
import sys

OUT=Path("projects/SDR/phase04e")
RUNS={"SRR15048201":"Td","SRR11514769":"Tdic","SRR37105041":"Td"}
DEST=OUT/"runs/rna"


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def convert(accession, n_expected):
    tools=next((OUT/"runs/bin/sratoolkit").rglob("vdb-validate.exe")).parent
    source=OUT/"runs/sra"/accession/(accession+".sra")
    logdir=source.parent
    with (logdir/"validation.log").open("wb") as log:
        subprocess.run([str(tools/"vdb-validate.exe"),str(source)],stdout=log,stderr=subprocess.STDOUT,
                       timeout=900,check=True)
    DEST.mkdir(exist_ok=True,parents=True)
    paths=[DEST/f"{accession}.sra_{i}.fastq.gz" for i in (1,2)]
    parts=[path.with_suffix(".gz.part") for path in paths]
    cmd=[str(tools/"fastq-dump.exe"),"--stdout","--split-spot","--skip-technical",
         "--defline-seq","@$ac.$si/$ri","--defline-qual","+",str(source)]
    counts=[0,0]
    previous=""
    with ((logdir/"conversion.log").open("wb") as log,
          gzip.open(parts[0],"wb",compresslevel=2) as mate1,
          gzip.open(parts[1],"wb",compresslevel=2) as mate2,
          subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=log) as proc):
        try:
            while header:=proc.stdout.readline():
                bases,plus,qualities=(proc.stdout.readline() for _ in range(3))
                if not header.startswith(b"@") or plus.rstrip()!=b"+" or len(bases.rstrip())!=len(qualities.rstrip()):
                    raise RuntimeError(f"SRA FASTQ 格式异常 {accession}")
                name,mate_index=header.rstrip().rsplit(b"/",1)
                i=int(mate_index)-1
                if i==0:
                    if counts[0]!=counts[1]:
                        raise RuntimeError("配对顺序异常，缺少第二端")
                    previous=name
                elif i!=1 or previous!=name or counts[0]!=counts[1]+1:
                    raise RuntimeError("第二端不匹配第一端读名或顺序")
                counts[i]+=1
                (mate1,mate2)[i].write(header+bases+plus+qualities)
                if i==1 and counts[1]%2_000_000==0:
                    print(accession,"pairs",counts[1],flush=True)
            if proc.wait(timeout=30)!=0 or counts!=[n_expected,n_expected]:
                raise RuntimeError(f"SRA 双端 FASTQ 计数不符 {accession} {counts} / {n_expected}")
        except BaseException:
            proc.kill()
            raise
    for part,path in zip(parts,paths,strict=True):
        part.replace(path)
    with ThreadPoolExecutor(max_workers=2) as pool:
        s1,s2=pool.map(sha,paths)
    return dict(species=RUNS[accession],run=accession,status="full_paired_verified",sra_bytes=source.stat().st_size,
                sra_sha256=sha(source),bio_pairs=n_expected,mate1=paths[0].as_posix(),mate2=paths[1].as_posix(),
                sha256_1=s1,sha256_2=s2,source=f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{accession}/{accession}")


def main():
    sizes={}
    for name in ("ENA_root.txt","PRJNA1418600.tsv"):
        with (OUT/"input_metadata"/name).open(encoding="utf-8",newline="") as handle:
            sizes.update({r["run_accession"]:int(r["read_count"]) for r in csv.DictReader(handle,delimiter="\t")
                          if r["read_count"]})
    receipt=OUT/"sra_fastq_conversion.tsv"
    current={}
    if receipt.is_file():
        with receipt.open(encoding="utf-8",newline="") as handle:
            current={r["run"]:r for r in csv.DictReader(handle,delimiter="\t")}
    for run in sys.argv[1:] or ("SRR15048201","SRR11514769"):
        current[run]=convert(run,sizes[run])
        with receipt.open("w",encoding="utf-8",newline="") as handle:
            writer=csv.DictWriter(handle,list(current[run]),delimiter="\t",lineterminator="\n")
            writer.writeheader()
            writer.writerows(current.values())


if __name__=="__main__":
    main()
