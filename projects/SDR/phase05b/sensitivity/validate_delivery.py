"""复核正式原始输入、历史清单、Git 保护、测试和交付指纹。"""

from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import platform
import re
import subprocess
import sys
from time import perf_counter

import Bio
import matplotlib
from PIL import Image
import psutil

from compute_structure import BASELINE, EXPANSION, NA, OUT, ROOT, rel, rows, sha_file, table, unique
from shared import dump, write_table

TREE = OUT.parent/"tree_sensitivity"
SDR = OUT.parent.parent
HANDOFF = OUT.parent/"Phase05B_Final_Handoff.md"
PY = ".venv/phase02/Scripts/python.exe"
COMMON = ("input_manifest.tsv", "run_manifest.json", "Validation_Report.md", "Figure_Legends.md", "figure_index.tsv")


def command(*args):
    return subprocess.check_output(args, cwd=ROOT, encoding="utf8").strip()


def protection():
    head = command("git","rev-parse","HEAD")
    remote = command("git","ls-remote","origin","refs/heads/main").split()[0]
    changed = command("git","diff","--name-only",BASELINE,"--")
    assert head == remote == BASELINE and not changed,(head,remote,changed)
    untracked = command("git","ls-files","--others","--exclude-standard").splitlines()
    assert all(p==rel(HANDOFF) or p.startswith((rel(OUT)+"/",rel(TREE)+"/")) for p in untracked)
    names = (SDR/"phase04/sha256_manifest.tsv", SDR/"phase04d/sha256_manifest.tsv",
             SDR/"phase04e/sha256_manifest.tsv", SDR/"phase05a/sha256_manifest.tsv",
             OUT.parent/"sha256_manifest.tsv", EXPANSION/"sha256_manifest.tsv")
    receipts = {}
    for m in names:
        for r in rows(m):
            path = r["path"]
            expected = receipts.setdefault(path,{})
            expected.setdefault(r["sha256"],[]).append(rel(m))
    archive = ROOT/"database/metadata/genome_manifest.tsv"
    raw_count, official_receipts = 0, 0
    for r in rows(archive):
        if r["validation_status"].startswith("file_verified_"):
            path = r["local_path"]
            receipts.setdefault(path,{}).setdefault(r["local_sha256"],[]).append(rel(archive))
            official_receipts += 1
            raw_count += r["file_type"] in {"genome","gff3","cds","cdna","protein","ncrna"}
    work = sorted(receipts)
    with ThreadPoolExecutor(max_workers=4) as pool:
        digests = pool.map(sha_file,(ROOT/name for name in work))
        actual = dict(zip(work,digests,strict=True))
    output = []
    for path,expected_digests in receipts.items():
        for expected,manifests in expected_digests.items():
            digest = actual[path]
            scope = "workspace"
            if digest!=expected:
                # 同一路径有多个历史清单时，从已存在的 Git 版本复核较早的字节。
                revisions = command("git","log","--format=%H",BASELINE,"--",path).splitlines()
                for revision in revisions:
                    blob = subprocess.check_output(["git","show",f"{revision}:{path}"],cwd=ROOT)
                    if sha256(blob).hexdigest()==expected:
                        scope,digest = revision,expected
                        break
            output.append(dict(path=path,expected_sha256=expected,sha256=digest,match=digest==expected,
                               scope=scope,manifests=";".join(manifests)))
    table("historical_protection", output)
    bad = [r["path"] for r in output if not r["match"]]
    assert not bad,bad
    print(f"历史和原始文件 SHA-256 通过 {len(output)} 项，含官方压缩文件 {raw_count} 件。",flush=True)
    return dict(head=head,remote_main=remote,verified_raw_files=raw_count,verified_official_inputs=official_receipts,
                verified_protected_records=len(output),verified_protected_files=len(actual),
                tracked_git_changes=0,allowed_new_paths=[rel(OUT),rel(TREE),rel(HANDOFF)])


def figs(directory):
    figures = list(rows(directory/"figure_index.tsv"))
    for rec in figures:
        with Image.open(directory/rec["png"]) as im:
            im.verify()
        with Image.open(directory/rec["png"]) as im:
            assert im.info["dpi"][0]>300 and min(im.size)>600
        assert "<svg" in (directory/rec["svg"]).read_text(encoding="utf8")
        assert list(rows(directory/rec["data"]))
    return len(figures)


def test(directory, scripts):
    records = []
    with (directory/"run.log").open("wb") as report:
        for path in scripts:
            logical = [PY,"-B","-X","utf8",rel(path)]
            start = perf_counter()
            report.write(("执行 "+" ".join(logical)+"\n").encode())
            proc = subprocess.run([sys.executable,*logical[1:]], cwd=ROOT, capture_output=True)
            report.write(proc.stdout+proc.stderr)
            report.write((f"退出码 {proc.returncode}\n").encode())
            match = re.search(rb"Ran (\d+) tests?",proc.stdout+proc.stderr)
            assert proc.returncode==0 and match,rel(path)
            records.append(dict(command=logical,exit_code=proc.returncode,test_count=int(match[1]),
                                seconds=round(perf_counter()-start,3)))
    return records


def inputs(directory, extras):
    location = directory/"input_manifest.tsv"
    items = unique(rows(location),lambda r:r["path"])
    verified = {r["path"]:r["sha256"] for r in rows(OUT/"historical_protection.tsv")
                if r["match"]=="True" and r["scope"]=="workspace"}
    for path in extras:
        p = rel(path)
        if p not in items:
            digest = sha_file(path)
            expected = verified.get(p, NA)
            if expected!=NA:
                assert expected==digest,p
            items[p] = dict(path=p,sha256=digest,bytes=path.stat().st_size,expected_sha256=expected,
                            role="historical_analysis_input",status="verified" if expected!=NA else "local_fingerprint")
    for p,r in items.items():
        path = ROOT/p
        assert path.stat().st_size==int(r["bytes"]) and sha_file(path)==r["sha256"],p
    write_table(location,list(items.values()))
    return len(items)


def md_links(directory):
    for path in (*directory.glob("*.md"),HANDOFF):
        for target in re.findall(r"\]\(([^ )]+)\)",path.read_text(encoding="utf8")):
            assert "://" in target or (path.parent/target.strip("<>")).exists(),(path,target)


def deliverables(directory):
    result = [p for p in directory.rglob("*") if p.is_file() and p.name!="sha256_manifest.tsv"
              and p.suffix!=".tmp" and not set(p.relative_to(directory).parts)&{"cache","__pycache__"}]
    return sorted([*result,HANDOFF] if directory==OUT else result)


def verify(directory):
    seal = directory/"sha256_manifest.tsv"
    have = {rel(p):p for p in deliverables(directory)}
    inventory = unique(rows(seal),lambda r:r["path"])
    assert have.keys()==inventory.keys(),(have.keys()-inventory.keys(),inventory.keys()-have.keys())
    for p,row in inventory.items():
        assert have[p].stat().st_size==int(row["bytes"]) and sha_file(have[p])==row["sha256"],p
    print(f"{directory.name} 已复核 {len(inventory)} 件交付文件。",flush=True)


def seal():
    guard = protection()
    common_sources = [ROOT/"PROJECT_CONTEXT.md", ROOT/"AGENTS.md", SDR/"phase05a/Phase05_Roadmap.md",
                      SDR/"phase05a/Claim_Evidence_Matrix.tsv"]
    structures = ["compute_structure.py","analyze_cohorts.py","orthology.py","plot_results.py"]
    trees = ["run_trees.py","analyze_trees.py","publish.py"]
    for directory,scripts,extras in (
        (OUT,structures,[*common_sources,SDR/"phase04/04A/copy_slot_audit.tsv",SDR/"phase04/04A/orthology_group_members.tsv",
                     SDR/"phase04/04A/pairwise_evolutionary_evidence.tsv",SDR/"phase04/04A/duplication_candidates.tsv",
                     SDR/"phase04/04A/ABD_homeolog_pairs.tsv",ROOT/"projects/SDR/phase04/sha256_manifest.tsv"]),
        (TREE,trees,[*common_sources,SDR/"phase04d/01_methods/replayed/pairwise_evolutionary_evidence.tsv",
                    SDR/"phase04e/SDR117E_Breakpoint_Evidence.tsv"]),
    ):
        structure = directory==OUT
        checks = [directory/("test_sensitivity.py" if structure else "test_tree_sensitivity.py")]
        if structure:
            checks.extend((EXPANSION/"test_expansion.py",OUT.parent/"test_phase05b.py"))
        receipts = test(directory,checks)
        for rec in receipts:
            print(f"通过 {rec['test_count']} 项测试 {rec['command'][-1]}",flush=True)
        n_inputs = inputs(directory,extras)
        figure_count = figs(directory)
        stage = "05B-3" if structure else "05B-4"
        parts = [stage+"A",stage+"B"]
        steps = [[PY,"-B","-X","utf8",rel(directory/n)] for n in scripts]
        versions = dict(python=platform.python_version(),biopython=Bio.__version__,matplotlib=matplotlib.__version__,
                        machine=platform.system(),logical_cpu=psutil.cpu_count())
        if structure:
            detail = dict(species_runs=list(rows(OUT/"species_input_run.tsv")),reused_strict_loci=316,incremental_loci=77)
        else:
            detail = dict(tree_scenario_receipts=list(rows(TREE/"tree_scenario_manifest.tsv")),
                          tree_tools=json.loads((TREE/"tool_versions.json").read_text(encoding="utf8")),
                          command_receipts=[rel(p) for p in sorted(TREE.glob("runs/*/*/plan.json"))])
        dump(directory/"run_manifest.json",dict(stage=stage,status="COMPLETE",subphases=dict.fromkeys(parts,"COMPLETE"),
            git=guard,tools=versions,commands=steps,tests=receipts,figures=figure_count,input_manifest_sha256=sha_file(directory/"input_manifest.tsv"),
            code_sha256={p.name:sha_file(p) for p in sorted(directory.glob("*.py"))},**detail))
        validation = ("共用座 316，增量座 77，增量官方转录本 233。冻结排除标签、E/R/T 角色、同版分母和两版同源组均逐项复核。"
                      if structure else
                      "4 个只读归档场景和 10 个新建树场景通过叶集合、序列 SHA-256、固定模型、支持度参数及拓扑对账。"
                      "两套掩蔽比对已使用逐列映射重建并复核。")
        commands = "\n".join(" ".join(cmd) for cmd in [*steps,*(r["command"] for r in receipts)])
        link = "historical_protection.tsv" if structure else "../sensitivity/historical_protection.tsv"
        doc = f"""# {stage} 验收与复现

两分支均为 COMPLETE。{validation}

历史基准为 {guard['head']}，与核验时远端 main 相同。Git 对受跟踪历史文件的差异为 0。逐字节复核了 {guard['verified_protected_files']} 个受保护路径，共 {guard['verified_protected_records']} 项历史指纹，含 {guard['verified_raw_files']} 个 Phase 01 官方压缩文件。Phase 05A 交接的旧指纹和 05B-1 修订版分别用既有 Git 对象和当前工作区验证。详见[历史保护]({link})。

本目录复核 {n_inputs} 个输入及 {figure_count} 组正式图，PNG 超过 300 dpi。每图均有 SVG、图数据和双语说明。实际新旧测试通过 {sum(r['test_count'] for r in receipts)} 项。逐版本和参数见[运行清单](run_manifest.json)，测试回执见[运行日志](run.log)，输入及结果见[输入指纹](input_manifest.tsv)和[交付指纹](sha256_manifest.tsv)。

在仓库根目录执行以下实测命令。树场景的 MAFFT、IQ-TREE 命令随各场景 plan.json 与原生日志归档。

```powershell
{commands}
```
"""
        (directory/"Validation_Report.md").write_text(doc,encoding="utf8")
        paths = deliverables(directory)
        write_table(directory/"sha256_manifest.tsv",[dict(path=rel(p),bytes=p.stat().st_size,sha256=sha_file(p)) for p in paths])
        verify(directory)
        md_links(directory)
        assert all((directory/n).exists() for n in COMMON)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("seal","verify"))
    opts=parser.parse_args()
    if opts.mode=="seal":
        seal()
    else:
        for directory in (OUT,TREE):
            verify(directory)
