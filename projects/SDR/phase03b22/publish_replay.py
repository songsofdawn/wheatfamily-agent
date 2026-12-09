"""发布面板敏感性验证结果、摘要和可复验交接。"""
from collections import Counter
from datetime import datetime, timedelta, timezone
from pathlib import Path
import re

from compare_panels import COMPARISON
from replay_panels import OUT, REPLAY, ROOT, dump, read_json, relative, require, sha256, tsv
from report_search import table, write
from evidence import yes


def summarize():
    run=read_json(REPLAY/"replay_receipt.json")
    comparison=read_json(COMPARISON/"comparison_receipt.json")
    checks=OUT/"runs/panel_replay_tests.log"
    tests=checks.read_text(encoding="utf-8-sig")
    n_test=re.search(r"Ran (\d+) tests? in",tests)
    require(n_test and re.search(r"^OK\s*$",tests,re.M),"缺少完整测试通过回执")
    inputs=list(tsv(REPLAY/"input_manifest.tsv"))
    for r in inputs:
        f=ROOT/r["path"]
        require(f.stat().st_size==int(r["bytes"]) and sha256(f)==r["sha256"],f"历史输入变化：{r['path']}")
    require(run["native_control_differences"]==0 and comparison["historical_cases"]==comparison["historical_reproduced"],
            "原口径或历史变化座复核存在未解释差异")
    gene_rows=list(tsv(REPLAY/"locus_panel_evidence.tsv"))
    scope=list(tsv(REPLAY/"review_scope.tsv"))
    hist=list(tsv(COMPARISON/"historical_17_locus_review.tsv"))
    phases={"baseline":"共有 291 条","primary":"主面板 291 + Q42850","control":"独立对照 291 + historical:783"}
    hist_counts=Counter(tuple(r[f"{m}_audited_identity"] for m in phases) for r in hist)
    counts=Counter((r["panel"],r["audited_identity"]) for r in gene_rows)
    statuses=("high_confidence","probable","ambiguous","rejected","not_candidate")
    counts_table=table(("面板","高置信","可能","争议","排除","无候选"),
                       [(name,*(counts[mode,s] for s in statuses)) for mode,name in phases.items()])
    comparison_table=table(("对比","身份变化座","正式家族变化座","接纳增／减","任一异构体最佳阳性变化座",
                            "困难阴性证据变化座","异构体家族冲突变化座"),
        [(phases[r["reference"]]+" → "+phases[r["test"]],r["audited_identity_changed"],r["formal_family_changed"],
          f"{r['admission_gain']}／{r['admission_loss']}",r["any_isoform_best_positive_changed"],
          r["any_isoform_hard_negative_evidence_changed"],r["isoform_family_conflict_changed"]) for r in comparison["pairs"]])
    hist_table=table(("291 条身份","主面板身份","独立对照身份","历史复核座"),
                     [(*k,v) for k,v in sorted(hist_counts.items())])
    locus_comp=list(tsv(COMPARISON/"three_panel_locus_comparison.tsv"))
    main_delta=[r for r in locus_comp if (r["reference"],r["test"])==("baseline","primary")]
    ctrl_delta=[r for r in locus_comp if (r["reference"],r["test"])==("baseline","control")]
    origin=(tuple(Counter((r["before_formal_family"],r["after_formal_family"]) for r in part
                          if yes(r["formal_family_changed"])) for part in (main_delta,ctrl_delta)))
    switches=[r for r in main_delta if r["before_formal_family"] not in {"NA",""} and yes(r["formal_family_changed"])]
    switch_labels="、".join(f"{r['species']} {r['gene_id']}" for r in switches)
    gain=[r for r in locus_comp if (r["reference"],r["test"])==("primary","control") and yes(r["audited_identity_changed"])]
    scope_hits=sum(yes(r["new_query_hit"]) for r in scope)
    overlap=sum(yes(r["new_query_hit"]) and yes(r["historical_03b21_change"]) for r in scope)
    exact=next(tsv(COMPARISON/"hv_exact_match_replay_check.tsv"))
    require(len(gain)==1 and gain[0]["gene_id"]==exact["gene_id"],"主面板和独立对照身份差异需重新解释")
    write("Phase03B22_Evidence_Replay_Report",f"""# Phase 03B-2.2 三面板证据重放

**指定范围内的敏感性验证完成，等待人工结项审核。** 206 个补跑命中座与 17 个历史变化座重叠 {overlap} 座，去重后实际评估 **{len(scope)} 座**。三种面板合计 {run['cases']} 条基因座评估、{run['isoform_cases']} 条异构体评估。原七物种基因座名录继续作为来源。

## 三套面板的身份结果

{counts_table}

{comparison_table}

两个扩展面板相对 291 条基准的身份变化均为 probable 升至 high confidence。主面板使 {origin[0]['NA','SDR73C']} 座从家族未定变为 SDR73C，独立对照使 {origin[1]['NA','SDR73C']} 座发生该变化。两套扩展面板均使 {len(switches)} 座从 SDR7C 改为 SDR73C，分别为 {switch_labels}。家族重分配还需人工审看其异构体与同源证据。

## 17 个历史变化座

{hist_table}

独立对照重现 Phase 03B-2.1 的全部 17 座结果，包括座级身份、正式家族、异构体身份与家族、最佳阳性及最佳困难阴性参考。历史 7 座最佳阳性变化和 10 座最佳困难阴性变化均可回查。三套本阶段面板使用同一归档困难阴性范围，普通小麦使用 Phase 03B-2.1 核验过的全蛋白组统计空间。

## 需要人工复核的证据

- 两套 292 条面板在大麦 **{exact['gene_id']}** 有一处座级身份与家族差异。Q42850 的精确自匹配已从主面板的判定输入排除。该座在主面板为 probable、家族未定，在独立对照由 historical:783 支持 high confidence 与 SDR73C。
- {switch_labels} 的家族标签随参考覆盖从 SDR7C 改为 SDR73C。这些是已有接纳座，宜核对原 SDR7C 证据及各异构体覆盖后再决定是否更新标签。
- 3 条弱同源蛋白的原始 HSP 均保留。加入 Q42850 后按原候选并集进入 ambiguous，均无合格阳性同源，也无接纳晋级。人工队列共 {comparison['manual_review_loci']} 座，其中包含仅异构体证据变化的座。

按原归档 v0.3 分类器及统一困难阴性叠加逻辑重放。局部树保留按物种的有界预算，并用固定的历史候选优先级和共享参考命中提供范围外上下文。本轮局部树只为纳入范围的蛋白评估，范围外蛋白只占位。旧物种原使用的面板对照中，受检座与异构体的历史身份及家族字段差异为 {run['native_control_differences']}。测试覆盖精确自匹配、弱同源证据、历史重现和三面板复算。

## 结项判断

在约定的 {len(scope)} 座范围内，两套扩展面板的候选与暂定接纳集合稳定。现有证据足以结束这轮计算验证，转交人工审核。参考依赖的身份等级和家族解释已单列，正式数据库更新需另行决定。

{int(n_test.group(1))} 项自动化测试通过，{len(inputs)} 个输入文件的 SHA-256 复验一致。

[逐座三面板比较](../replay/comparison/three_panel_locus_comparison.tsv) · [面板统计](../replay/comparison/panel_change_summary.tsv) · [17 座复核结果](../replay/comparison/historical_17_locus_review.tsv) · [人工复核队列](../replay/comparison/manual_review_queue.tsv) · [复现与交接](Phase03B22_Replay_Handoff.md)
""")
    write("Phase03B22_Replay_Handoff",f"""# Phase 03B-2.2 证据重放交接

范围为 {scope_hits} 个补跑命中座与 17 个历史变化座的去重并集。原名录、旧三套项目结果和搜索检查点保持只读。此交接仅分发定向重放产物，待人工决定是否采纳。

- [复核范围](../replay/review_scope.tsv) · [逐座面板证据](../replay/locus_panel_evidence.tsv) · [逐异构体证据](../replay/isoform_panel_evidence.tsv)
- [正式家族与身份变化](../replay/comparison/three_panel_locus_comparison.tsv) · [三条弱同源](../replay/comparison/three_unqualified_hits_review.tsv) · [精确自匹配](../replay/comparison/hv_exact_match_replay_check.tsv)
- [17 个历史座](../replay/comparison/historical_17_locus_review.tsv) · [人工队列](../replay/comparison/manual_review_queue.tsv)
- [输入 SHA-256](../replay/input_manifest.tsv) · [运行与输出校验](../replay/run_manifest.json)

从项目根目录使用 Phase 02 独立环境，在补跑产物已存在时执行以下定向流程。

```powershell
$py='.venv/phase02/Scripts/python.exe'
$stage='projects/SDR/phase03b22'
& $py -B -X utf8 "$stage/replay_panels.py"
& $py -B -X utf8 "$stage/compare_panels.py"
& $py -B -X utf8 -m unittest discover -s "$stage/tests" -v 2>&1 | Tee-Object -FilePath "$stage/runs/panel_replay_tests.log"
& $py -B -X utf8 "$stage/publish_replay.py"
```

优先核查两个 SDR7C／SDR73C 重分配座、大麦需要排除自匹配的座，以及人工队列中出现置信升级或异构体判定变化的座。此检查点等待人工审核。
""")
    paths={p for p in REPLAY.rglob("*") if p.is_file() and p.name!="run_manifest.json"}
    paths.update(p for p in (OUT/"tests").glob("*.py"))
    paths.update(OUT/p for p in ("replay_panels.py","compare_panels.py","publish_replay.py",
                 "reports/Phase03B22_Evidence_Replay_Report.md","reports/Phase03B22_Replay_Handoff.md"))
    paths.add(checks)
    dump(REPLAY/"run_manifest.json",dict(status="COMPLETE",scope="specified_216_loci",
         next_action="awaiting_manual_review",official_database_update_authorized=False,
         generated_at=datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
         replay=run,comparison=comparison,tests_passed=int(n_test.group(1)),tests_failed=0,verified_input_files=len(inputs),
         archived_input_sha256=sha256(REPLAY/"input_manifest.tsv"),
         artifacts={relative(p):dict(bytes=p.stat().st_size,sha256=sha256(p)) for p in sorted(paths)}))
    print(f"重放报告与交接已归档，{len(scope)} 座、{int(n_test.group(1))} 项测试、{len(inputs)} 个输入摘要",flush=True)


if __name__=="__main__":
    summarize()
