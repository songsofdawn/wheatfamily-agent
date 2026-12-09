"""在 Phase 02C 目录内重演、测试并生成交接记录。"""
from datetime import datetime, timedelta, timezone
import json
import platform
import re
import subprocess
import sys

import Bio
import pyhmmer
import yaml

from common_c import OUT, ROOT, flag, read_tsv, report, sha256
from families.run_blast_search import executable


def local_time():
    return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")


def relative(path):
    return path.relative_to(ROOT).as_posix()


def execute(name, args, records):
    destination = OUT / f"runs/{name}.log"
    start = local_time()
    with destination.open("wb") as handle:
        result = subprocess.run([sys.executable,"-X","utf8",*args],cwd=ROOT,stdout=handle,stderr=subprocess.STDOUT)
    records.append(dict(step=name,command=["python","-X","utf8",*args],log=relative(destination),
                        started=start,ended=local_time(),returncode=result.returncode))
    if result.returncode:
        raise SystemExit(f"{name} 失败，检查 {relative(destination)}")
    print(name,flush=True)
    return destination


def summarize():
    method = read_tsv(OUT / "benchmark/method_metrics.tsv")
    verdict = [r for r in method if r["scope"] in ("At","Os") and r["method"]=="method_D"]
    union = [r for r in method if r["scope"] in ("At","Os") and r["method"]=="method_union"]
    strict, = [r for r in read_tsv(OUT / "benchmark/panel_metrics.tsv")
               if r["scope"]=="panel_strict" and r["method"]=="method_D"]
    cases = read_tsv(OUT / "benchmark/member_case_resolution.tsv")
    calibration = read_tsv(OUT / "benchmark/hmm_family_calibration.tsv")
    names = "、".join(r["family"] for r in calibration if r["origin"]=="Phase02B" and
                    r["phase02c_status"]=="separated_in_development")
    transfer = read_tsv(OUT / "benchmark/external_grass_validation.tsv")
    vitis = read_tsv(OUT / "benchmark/vitis_historical_mapping.tsv")
    v1 = sum(r["phase02c_mapping_status"]=="single_v1_coordinate_candidate" for r in vitis)
    report("SDR_Identification_Protocol_v0.3.md",f"""
# SDR 鉴定规程 v0.3

**暂定规程，Phase 02C 状态 PARTIAL。**

1. 读取通过 Phase 01 验收的蛋白、注释版本、ID 映射。先保留并搜索所有异构体。用多 Pfam GA、跨物种扩库 BLASTP、已校准家族 HMM 和 FAR 成对架构发现候选。将候选并集用于复核排队，命中仅有广域或近似结构域时继续核查。宽域候选并集在 At 和 Os 分别得到 {union[0]['historical_hit']}/{union[0]['historical_total']}、{union[1]['historical_hit']}/{union[1]['historical_total']} 的历史回顾覆盖，拟南芥纳入 {union[0]['FP']}/{union[0]['negative_total']} 个开发阴性。
2. 按 C 使用与候选域位置相合的家族与同源证据。联合覆盖、整序列与域分数、竞争性非 SDR 同源和竞争结构域；保守基序进入催化观察，阳性功能仍需要实验。FAR 检查 PF07993 与 PF03015 成对且区域相容。跨物种 BLAST 同源条件为身份 ≥40%、双向覆盖 ≥60%，负同源相对正同源优势至少 12 bits 才进入主导判断。数值及家族专用阈值参见已记录 Phase 02B 配置和模型登记。
3. 仅对能提供两个可比较家族锚点组的争议蛋白构建局部树。Phase 02B 重演用 MAFFT、邻接树和 40 次重采样。支持度 ≥0.70、家族结果相容、候选已有 Pfam 域且无竞争 Pfam 时允许升级为 probable。重点定位映射歧义、部分翻译及相互矛盾的注释，查同链 GFF3、基因组、CDS、现有实验结构和公开注释。局部树归类是辅助证据。
4. 使用兼容状态 `high_confidence`、`probable`、`ambiguous`、`rejected`。先保留异构体证据，按基因座汇总，已接纳异构体家族相互冲突时留 NA。序列状态独立记录为无明显异常、内部终止、部分翻译或模糊残基。带短模型或映射疑问的记录保留人工复核状态。脚本 [review.py](../scripts/review.py) 可独立重放带局部树的证据判定。

当前 HMM 可在开发留出组中分开目标和非目标的家族为 {names}，作为家族复核证据。SDR108E、SDR110C、SDR65C、SDR7C、SDR1E、SDR50E、SDR12C、SDR93E 只做初筛或结合结构域和序列证据复核。其他家族见[模型审计](../benchmark/hmm_family_calibration.tsv)。

D 对 At 和 Os 回顾覆盖为 {verdict[0]['historical_hit']}/{verdict[0]['historical_total']}、{verdict[1]['historical_hit']}/{verdict[1]['historical_total']}。严格实验对照为 {strict['TP']}/{strict['positive_total']} 阳性和 {strict['FP']}/{strict['negative_total']} 阴性误纳入。历史覆盖、实验基准与真实数据表现是不同指标。局部树没有提升这组严格面板的召回，优先用于解释冲突。少量严格对照和重点家族阈值不足，暂定结果可用于组织后续复核，家族和功能分配不能直接作为论文确定性结论。
""")
    input_count = len(read_tsv(OUT / "input_manifest.tsv"))
    report("Phase02C_Handoff.md",f"""
# Phase 02C 交接

**PARTIAL，继续使用暂定规程 v0.3。**

主结果

- [方法审计](Phase02C_Audit_Report.md)记录 A–F 及旧方法的基因座结果和分母。历史差异可回查到所有相关转录本。
- [独立验证](Phase02C_Validation_Report.md)和[全指标](../benchmark/panel_metrics.tsv)记录严格组 {strict['TP']}/{strict['positive_total']} 阳性获准、{strict['FP']}/{strict['negative_total']} 阴性误纳入及置信区间。
- [HMM 审计](HMM_Calibration_Report.md)保留原 HMM、重建候选的分数及阈值比较。探索性模型没有进入暂定规程。
- [历史病例](Historical_Member_Audit.md)登记 {len(cases)} 例，另有 {v1} 条葡萄历史记录定位到有可用蛋白的 v1 单座候选。历史原序列仍需验证。
- [大麦迁移](External_Grass_Transfer.md)复核 {len(transfer)} 个选定位点。训练参考有大麦蛋白且近邻广泛，结果定位为外部迁移测试。

工作从项目根目录运行。保留已验收的本地 Phase 01 数据及 Phase 02、02B 完整运行目录。复现依赖已有 Windows Phase 02 虚拟环境，新增参考来源已存档。

```powershell
& .venv/phase02/Scripts/python.exe -X utf8 projects/SDR/phase02c/scripts/run.py
```

单独从已保存异构体表执行规程判定

```powershell
& .venv/phase02/Scripts/python.exe -X utf8 projects/SDR/phase02c/scripts/review.py
```

原阶段与本阶段测试、{input_count} 个历史输入完整性核对、命令、软件版本和结果 SHA-256 见[运行清单](../run_manifest.json)。[字段说明](TSV_Data_Dictionary.md)包含各 TSV 的主键和分母。

冻结前需要扩大去泄漏的独立阳性、困难阴性和主要家族样本，核查大麦多座映射及水稻短模型的转录支持。原始家族 HMM 未归档可取得，尤其 SDR93E 有实验身份锚点但种子不足。继续保持原注释和分类证据，等待新的独立数据后再验证阈值或亚家族模型。
""")


def main():
    (OUT / "runs").mkdir(exist_ok=True)
    log = []
    script = ROOT / relative(OUT) / "scripts"
    if not (OUT / "input_manifest.tsv").exists():
        execute("initial_audit",[relative(script/"audit_inputs.py")],log)
    for stage in ("methods","panel_sources","panel","calibration","cases","transfer","review"):
        execute(stage,[relative(script/f"{stage}.py")],log)
    old_tests = execute("regression_tests",["-m","unittest","discover","-s","tests","-v"],log)
    new_tests = execute("phase02c_tests",["-m","unittest","discover","-s",relative(OUT/"tests"),"-v"],log)
    execute("history_integrity",[relative(script/"audit_inputs.py"),"--verify"],log)
    summarize()
    output = {}
    for path in sorted(OUT.rglob("*")):
        if (path.is_file() and "__pycache__" not in path.parts and path.name!="run_manifest.json"
                and not path.name.startswith("protein_db.") and path.suffix!=".part"):
            output[relative(path)] = dict(bytes=path.stat().st_size,sha256=sha256(path))
    versions = dict(python=platform.python_version(),platform=platform.platform(),biopython=Bio.__version__,
                    pyhmmer=pyhmmer.__version__,pyyaml=yaml.__version__)
    for name,arg in (("blastp","-version"),("tblastn","-version"),("mafft","--version")):
        r = subprocess.run([str(executable(ROOT,name)),arg],capture_output=True,check=True)
        stream = (r.stdout+r.stderr).decode("utf-8",errors="replace").splitlines()
        versions[name] = next(line.strip() for line in stream if line.startswith(("v","blastp:","tblastn:")))
    manifest = dict(status="PARTIAL",rule_status="provisional",generated_at=local_time(),
                    git_head=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                    input_manifest_sha256=sha256(OUT/"input_manifest.tsv"),versions=versions,steps=log,
                    tests={p.stem:int(re.search(r"Ran (\d+) tests?",p.read_text(encoding="utf-8"))[1])
                           for p in (old_tests,new_tests)},
                    settings=dict(phase02c_config=relative(OUT/"config/phase02c_rules.yaml"),
                                  inherited_config="projects/SDR/phase02b/config/rules.yaml",
                                  build_seed=42,mafft=["--auto","--thread","1"],
                                  hmm_calibration=dict(F1=1,F2=1,F3=1,T=0,domT=0),
                                  tblastn_evalue=1e-5,blastp_task="blastp"),
                    source_manifests=[relative(OUT/"runs"/n) for n in
                                      ("panel_download_manifest.tsv","grass_download_manifest.tsv","vitis_download_manifest.tsv")],
                    outputs=output)
    (OUT / "run_manifest.json").write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
