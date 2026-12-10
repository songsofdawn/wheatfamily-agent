"""串行编排、记录实际命令，并封存或复核 Phase 05B-2。"""

import argparse
import json
from pathlib import Path
import re
import subprocess
import sys
from time import perf_counter

import matplotlib
import psutil
import yaml

from shared import BASE, OUT, PILOT, ROOT, archive_receipt, dump, rel, rows, sha_file, write_table

MANIFEST = OUT/"sha256_manifest.tsv"
RUN = OUT/"run_manifest.json"


def compute():
    steps = (OUT/"prepare_inputs.py",OUT/"run_expansion.py",OUT/"plot_results.py",
             OUT/"test_expansion.py",PILOT/"test_phase05b.py")
    results = []
    with (OUT/"run.log").open("w",encoding="utf8",newline="\n") as log:
        for path in steps:
            if path.name=="plot_results.py" and json.loads(RUN.read_text(encoding="utf8"))["blocked_species"]:
                log.write("输入受阻，未生成全量图表。\n")
                break
            command = [sys.executable,"-B","-X","utf8",rel(path)]
            start = perf_counter()
            log.write(f"开始 {command[-1]}\n")
            log.flush()
            with subprocess.Popen(command,cwd=ROOT,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                                  text=True,encoding="utf8") as proc:
                for line in proc.stdout:
                    print(line,end="",flush=True)
                    log.write(line)
                code=proc.wait()
            elapsed=round(perf_counter()-start,3)
            log.write(f"结束 {command[-1]}，退出码 {code}，用时 {elapsed} 秒。\n")
            results.append(dict(script=command[-1],exit_code=code,elapsed_seconds=elapsed))
            if code:
                break
    run=json.loads(RUN.read_text(encoding="utf8")) if RUN.exists() else {}
    run.update(pipeline_commands=results,matplotlib=matplotlib.__version__,pyyaml=yaml.__version__,
               psutil=psutil.__version__,installed_memory_bytes=psutil.virtual_memory().total,
               cpu_logical=psutil.cpu_count(),code_sha256={p.name:sha_file(p) for p in sorted(OUT.glob("*.py"))})
    dump(RUN,run)
    if len(results)!=len(steps) or any(r["exit_code"] for r in results):
        raise SystemExit("计算或测试未达到封存条件，详见运行日志。")


def allowed():
    return {rel(p) for p in OUT.rglob("*") if p.is_file() and p!=MANIFEST and p.suffix!=".tmp"
            and not {"cache","__pycache__"}.intersection(p.relative_to(OUT).parts)}


def seal():
    run=json.loads(RUN.read_text(encoding="utf8"))
    if len(run.get("pipeline_commands",[]))!=5 or any(r["exit_code"] for r in run["pipeline_commands"]):
        raise ValueError("完整测试回执缺失")
    changed=subprocess.check_output(["git","diff","--name-only",BASE,"--"],text=True,cwd=ROOT).splitlines()
    if [p for p in changed if not p.startswith(rel(OUT)+"/")]:
        raise ValueError("发现基准之外的历史文件变动")
    archive_receipt()
    missing=[name for name in ("Phase05B_2A_Report.md","Phase05B_2B_Report.md","Phase05B_2C_Report.md",
              "Phase05B_Expansion_Report.md","Phase05B_Handoff.md","Validation_Report.md") if not (OUT/name).is_file()]
    if missing:
        raise ValueError(f"缺阶段报告 {missing}")
    for doc in OUT.glob("*.md"):
        for target in re.findall(r"\]\(([^ )]+)\)",doc.read_text(encoding="utf8")):
            if "://" not in target and target!="sha256_manifest.tsv" and not (doc.parent/target).exists():
                raise ValueError(f"文档引用缺失 {doc.name} {target}")
    run["status"]="COMPLETE"
    dump(RUN,run)
    write_table("sha256_manifest.tsv",(dict(path=p,role="phase05b_2_delivery",bytes=(ROOT/p).stat().st_size,
                                            sha256=sha_file(ROOT/p)) for p in sorted(allowed())))
    verify()


def verify():
    items=list(rows(MANIFEST))
    paths={r["path"] for r in items}
    if len(items)!=len(paths) or paths!=allowed():
        raise ValueError("交付清单和文件集合不一致")
    for r in items:
        p=ROOT/r["path"]
        if p.stat().st_size!=int(r["bytes"]) or sha_file(p)!=r["sha256"]:
            raise ValueError(f"交付指纹冲突 {r['path']}")
    print(f"已核验 {len(items)} 件 Phase 05B-2 文件的 SHA-256。")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["compute","seal","verify"])
    args=parser.parse_args()
    {"compute":compute,"seal":seal,"verify":verify}[args.mode]()
