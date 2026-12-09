"""Phase 04D 输入、运行产物和交付文件的 SHA-256。"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

from base import BASE, C, CORE, OUT, P, R, RUN, SPECIES, emit, git, sha, tsv


def save():
    upstream=[P/"prepare.py",P/"sha256_manifest.tsv",P/"04A/copy_slot_audit.tsv",P/"04A/copy_slot_genomic_HSPs.tsv",
              P/"04B/SDR460A_member_audit.tsv",P/"04C/expression_source_manifest.tsv",
              R/"coordinates.tsv",R/"focal.faa",OUT.parent/"phase03b2/config/v03_execution_snapshot.yaml"]
    upstream.extend(P/"04A"/name for name in ("seven_species_collinearity.tsv","pairwise_evolutionary_evidence.tsv",
                                             "orthology_groups.tsv","ABD_homeolog_groups.tsv"))
    upstream.extend(R/f"{s}.{suffix}" for s in (*SPECIES,"focal") for suffix in ("dmnd","hits.tsv"))
    upstream.extend(C/f/c/n for f in (*CORE,"SDR460A") for c in (("strict","provisional") if f in CORE else ("provisional",))
                    for n in ("members.tsv","alignment.fasta","ml.treefile","branch_support.tsv"))
    for name in ("Ta","Td","Tdic","Sc"):
        upstream.append(R/f"{name}.slots.fna")
    upstream.extend(OUT.parent/"phase03b23/splice"/n for n in
                    ("junctions.tsv","transcript_reconstruction.tsv","Aet_genomic_interval.fasta","Tu_genomic_interval.fasta"))
    selected_runtime=sorted(p for p in RUN.rglob("*") if p.is_file() and
                            (p.name.endswith((".uncapped.tsv",".saturated.faa",".sampled.fastq.gz")) or
                             p.name in {"gth.zip","hisat.zip","mapped.sam"}))
    checks=OUT/"sha256_manifest.tsv"
    payload=sorted(p for p in OUT.rglob("*") if p.is_file() and RUN not in p.parents and "__pycache__" not in p.parts
                   and p!=checks)
    artifacts=[(p,role) for role,things in (("phase04_or_earlier_input",sorted(set(upstream))),
                         ("intermediate_or_download",selected_runtime),("phase04d_delivery",payload)) for p in things]
    def hashed(item):
        p,role=item
        return dict(path=p.as_posix(),role=role,bytes=p.stat().st_size,sha256=sha(p))
    with ThreadPoolExecutor(max_workers=4) as pool:
        emit(checks,list(pool.map(hashed,artifacts)))
    check()


def check():
    rows=list(tsv(OUT/"sha256_manifest.tsv"))
    def verify(r):
        p=Path(r["path"])
        if p.stat().st_size!=int(r["bytes"]) or sha(p)!=r["sha256"]:
            raise RuntimeError(r["path"])
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(verify,rows))
    if git("rev-parse","HEAD").decode().strip()!=BASE or git("diff","--name-only",BASE,"--"):
        raise RuntimeError("历史文件状态与第 14 次提交不一致")
    print(f"通过 {len(rows)} 个文件的大小和 SHA-256 核验，已跟踪历史文件与第 14 次提交一致。")


if __name__=="__main__":
    (check if "--check" in sys.argv else save)()
