"""Phase 04D 输入、运行产物和交付文件的 SHA-256。"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json

from base import BASE, C, CORE, OUT, P, R, RUN, SPECIES, check_history, emit, git, manifest_scopes, sha, tsv, verify_entry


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


def check(repository_only=False):
    check_history()
    receipt=json.loads((OUT/"baseline.json").read_text(encoding="utf-8"))
    if receipt["base_commit"]!=BASE or receipt["parent"]!=git("rev-parse",BASE+"^").decode().strip():
        raise RuntimeError("baseline.json 的历史提交来源与 Git 不一致")
    rows=list(tsv(OUT/"sha256_manifest.tsv"))
    if not rows or len(rows)!=len({r["path"] for r in rows}):
        raise RuntimeError("SHA-256 清单为空或含重复路径")
    index,scope=manifest_scopes(rows)
    counts=Counter(scope.values())
    selected=[r for r in rows if not repository_only or scope[r["path"]]!="ignored_local"]
    with ThreadPoolExecutor(max_workers=4) as pool:
        normalized=sum(pool.map(lambda row: verify_entry(row,index,scope),selected))
    print(f"通过 {len(selected)} 个文件的大小和 SHA-256 核验。"
          f"已跟踪历史输入 {counts['tracked_historical_input']}，已跟踪交付 {counts['tracked_delivery']}，"
          f"本地 ignored 证据 {'跳过' if repository_only else '核验'} {counts['ignored_local']}，"
          f"Git 换行等价核验 {normalized}。第 14 次提交为 HEAD 的祖先，受保护 Phase 04 文件一致。")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument("--repository",action="store_true",help="检查历史和 Git 已跟踪清单文件")
    modes.add_argument("--local","--check",action="store_true",help="同时逐字节核验 ignored 本地证据")
    args=parser.parse_args()
    if args.repository or args.local:
        check(repository_only=args.repository)
    else:
        save()
