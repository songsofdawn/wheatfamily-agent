"""由实际检索、复核和测试记录生成阶段总结与交接。"""
from datetime import datetime, timedelta, timezone
import re

from audit_inputs import OUT, PANEL, PREVIOUS, dump, indexed, read_json, relative, require, sha256, tsv, verify, write_report
from reassess import COMPARISON, OUTPUT
from evidence import yes


def table(headers,rows):
    return "\n".join("| "+" | ".join(map(str,row))+" |" for row in (headers,["---"]*len(headers),*rows))


def publish():
    execution=read_json(OUT/"execution_snapshot.json")
    search=read_json(OUT/"targeted_blast_receipt.json")
    replay=read_json(OUT/"reassessment_receipt.json")
    tests_file=OUT/"runs/test_results.log"
    log=tests_file.read_text(encoding="utf-8-sig")
    n=re.search(r"Ran (\d+) tests? in",log)
    ok=re.search(r"^OK\s*$",log,re.M)
    require(n and ok,"阶段测试未取得通过回执")
    tests=int(n.group(1))
    files=verify()
    scope=list(tsv(OUT/"reference_scope_audit.tsv"))
    rows=list(tsv(COMPARISON/"species_change_summary.tsv"))
    ti=next(r for r in rows if r["species"]=="Ta")
    changes=list(tsv(COMPARISON/"changed_loci.tsv"))
    blast_check=indexed(tsv(OUT/"search_statistical_scope_comparison.tsv"),"comparison")
    neg=blast_check["supplemental_old_native_vs_full_stats"]
    positive=blast_check["old_positive_archived_vs_full_stats"]
    iso=list(tsv(OUTPUT/"ta_unified_isoform_comparison.tsv"))
    positive_changes=sum(r["before_best_positive_query_id"]!=r["after_best_positive_query_id"] for r in iso)
    negative_changes=sum(r["before_best_hard_negative_query_id"]!=r["after_best_hard_negative_query_id"] for r in iso)
    tested_scope_complete=replay["historical_replay_exact"] and search["controls_all_exact"]
    candidate_state="COMPLETE" if tested_scope_complete else "PARTIAL"
    status="PARTIAL"
    data_t=table(("物种","原阳性查询数","困难阴性查询数","阳性目标蛋白","原困难阴性目标蛋白","本轮复核座"),
                 [(line["species"],next(r["query_count"] for r in scope if r["species"]==line["species"] and
                    r["cohort"]=="expanded_positive"),line["query_count"],
                    f"{int(next(r['target_sequences'] for r in scope if r['species']==line['species'] and r['cohort']=='expanded_positive')):,}",
                    f"{int(line['target_sequences']):,}",next(r["reassessed_loci"] for r in rows if r["species"]==line["species"]))
                    for line in scope if line["cohort"]=="supplemental_negative"])
    results=table(("物种","原候选座","候选状态变化","审计身份变化","原始家族变化","正式家族变化","异构体最佳阳性变化座","异构体最佳困难阴性变化座"),
                [(r["species"],*(r[k] for k in ("catalog_loci","candidate_membership_changed","audited_status_changed",
                  "raw_family_changed","formal_family_changed","any_isoform_best_positive_changed",
                  "any_isoform_best_hard_negative_changed"))) for r in rows])
    expr=table(("统计项","原历史候选库口径","换算到全蛋白组报告口径"),
               [("数据库序列数",f"{search['physical_targets']:,}",f"{search['runs']['supplemental_candidate_full_stats']['statistical_sequences']:,}"),
                ("数据库总残基数",f"{search['runs']['supplemental_native_control']['statistical_residues']:,}",
                 f"{search['runs']['supplemental_candidate_full_stats']['statistical_residues']:,}"),
                ("报告的困难阴性 HSP",neg["a_hits"],neg["b_hits"])])
    factorial=list(tsv(COMPARISON/"ta_factorial_classification.tsv"))
    factors=[(mode,sum(r[f"{mode}_audited_identity_status"]!=r["before_audited_identity_status"] for r in factorial),
              sum(r[f"{mode}_formal_family"]!=r["before_formal_family"] for r in factorial))
             for mode in ("positive_only","negative_scope_only","unified")]
    effects=table(("条件","审计身份变化","正式家族变化"),
                  [(label,a,b) for label,(_,a,b) in zip(("只换阳性查询","只调整困难阴性统计空间","两项同时统一"),factors,strict=True)])

    write_report("Phase03B21_Report",f"""# Phase 03B-2.1 七物种参考库口径统一审计

**阶段状态 {status}。既有候选集合的统一比较 {candidate_state}，统一发现范围仍为 PARTIAL。** 普通小麦重新评估 {search['target_loci']:,} 个既有候选座、{search['physical_targets']:,} 条原始蛋白。其余六种的参考序列与执行范围已经一致，复用归档搜索。全目录 {sum(int(r['catalog_loci']) for r in rows):,} 个既有候选座保留可回溯的前后比较。

## 实际参考与目标库差异

{data_t}

七种材料的原阳性队列都是 292 条。其中 291 条在 ID 与序列上完全一致。统一采用已用于其余六种的冻结队列，将普通小麦历史使用的大麦 SDR73C 参考 Q42850 替换为大豆 SDR73C 参考 historical:783。两条序列均有独立来源与 SHA-256。原 v0.3 的单条阴性及 19 条困难阴性查询在全部七种材料中逐序列一致。困难阴性差异来自普通小麦的历史目标库范围。

[统一参考序列与版本](../reference_panel/reference_metadata.tsv) · [参考库 SHA-256](../reference_panel/sha256_manifest.tsv) · [21 个实际运行队列](../reference_scope_audit.tsv) · [逐查询清单](../original_query_manifest.tsv)

## 只在历史候选范围重跑

{expr}

从普通小麦已有候选座取回全部异构体，建立只含这 {search['physical_targets']:,} 条蛋白的物理数据库。用 BLAST 蛋白数据库别名声明原全蛋白组的记录数及残基数，通过逐查询输出核对统计空间。搜索维持 v0.3 的 BLASTP 参数、E-value 报告阈值和目标命中上限策略。历史正参考的 {int(positive['a_hits']):,} 条候选范围 HSP 在这个设置下逐项重现；原 v0.3 阴性对照的报告均为空，原生候选库困难阴性对照重现 {neg['a_hits']} 条 HSP。原生命中随后与全库统计量下的同批物理目标比较。 [BLAST+ 参数说明](https://www.ncbi.nlm.nih.gov/sites/books/NBK279684/table/appendices.T.options_common_to_all_blast/)

共享阳性查询保留历史原始 HSP，删除 Q42850 的报告，加入 historical:783 的实测命中。困难阴性按全库统计空间重放后有 {neg['missing_hits']} 条 HSP 退出报告，保留命中中有 {neg['evalue_different']} 条 E-value 变化且成对分数保持一致。Pfam、家族 HMM、FAR 和原 v0.3 单条阴性证据来自归档。用原小麦分类器及同一局部树判定流程重放，随后应用 Phase 03B-2 原困难阴性叠加规则。历史重放的基因座字段和异构体字段差异分别为 {replay['historical_gene_replay_discrepancies']}、{replay['historical_isoform_replay_discrepancies']}。

[逐查询有效搜索空间](../effective_search_space.tsv) · [命中对照](../search_statistical_scope_comparison.tsv) · [逐条 HSP 差异](../search_hit_discrepancies.tsv) · [被检索的候选异构体](../targeted_candidate_scope.tsv)

## 分类、家族和最佳参考

{results}

普通小麦有 {ti['any_isoform_best_positive_changed']} 座共 {positive_changes} 条异构体的最佳阳性参考由 Q42850 改为 historical:783。另有 {ti['any_isoform_best_hard_negative_changed']} 座共 {negative_changes} 条异构体失去原报告范围内的最佳困难阴性命中。合计 {len(changes)} 座有记录的判定或命中差异。普通小麦审计后数量为高置信 {ti['after_high_confidence']}、可能 {ti['after_probable']}、争议 {ti['after_ambiguous']}、排除 {ti['after_rejected']}。

{effects}

[全七物种前后对照](../comparison/seven_species_before_after.tsv) · [变化座](../comparison/changed_loci.tsv) · [异构体前后证据](../reassessment/ta_unified_isoform_comparison.tsv) · [拆分影响的普通小麦对照](../comparison/ta_factorial_classification.tsv)

## 比较边界与验收

结果支持在已收录候选座范围内使用统一参考口径。普通小麦原候选集以外的蛋白未加入重搜，新阳性查询可能在该范围外补获候选，无法用此次定向重放评估。是否把本轮对照作为正式数据库更新依据，留待人工审核。正式候选发现仍须区分已验证范围与候选集外的未知范围。

本阶段 {tests} 项测试通过，复验 {files} 个历史输入文件和统一面板摘要。前序数据库与运行文件以只读方式复用。

[运行凭证](../run_manifest.json) · [交接与复现命令](Phase03B21_Handoff.md)
""")
    write_report("Phase03B21_Handoff",f"""# Phase 03B-2.1 交接

阶段状态 **{status}**。既有候选的统一参考对照 **{candidate_state}**。普通小麦原候选集以外的发现范围留待人工决定。Phase 03B-2 原始数据库由历史来源列指向。本阶段的新对照与逐异构体结果独立保存在 phase03b21。

## 数据入口

- [统一参考 SHA-256 清单](../reference_panel/sha256_manifest.tsv)、[逐查询来源与版本](../reference_panel/reference_metadata.tsv)
- [七物种原始范围](../reference_scope_audit.tsv)、[查询差异](../reference_sequence_differences.tsv)
- [重评的普通小麦基因座](../reassessment/ta_unified_gene_assessments.tsv)、[异构体证据](../reassessment/ta_unified_protein_evidence.tsv)
- [全七物种比较](../comparison/seven_species_before_after.tsv)、[变化座](../comparison/changed_loci.tsv)、[影响拆分](../comparison/ta_factorial_classification.tsv)

## 复现

使用项目根目录及原 Phase 02 独立环境。前三条命令只读取历史产物，将新检索、局部证据重放与日志写入本阶段目录。测试复验历史输入摘要，核对物理目标边界、报告统计量、统一查询来源和前后计数。

```powershell
$py = '.venv/phase02/Scripts/python.exe'
$stage = 'projects/SDR/phase03b21'
& $py -B -X utf8 "$stage/audit_inputs.py"
& $py -B -X utf8 "$stage/targeted_blast.py"
& $py -B -X utf8 "$stage/reassess.py"
& $py -B -X utf8 -m unittest discover -s "$stage/tests" -v 2>&1 | Tee-Object -FilePath "$stage/runs/test_results.log"
& $py -B -X utf8 "$stage/publish.py"
```

先检查变更座的阳性参考、困难阴性 HSP 及报告边界。是否扩展普通小麦候选发现范围由人工审核决定。本阶段在此交接，等待审核。

[阶段报告](Phase03B21_Report.md) · [测试记录](../runs/test_results.log) · [历史输入校验](../historical_input_manifest.tsv)
""")
    outputs={}
    for p in OUT.rglob("*"):
        parts=p.relative_to(OUT).parts
        if p.is_file() and not ({"runs","__pycache__"} & set(parts)) and p.name!="run_manifest.json":
            outputs[relative(p)]={"bytes":p.stat().st_size,"sha256":sha256(p)}
    dump(OUT/"run_manifest.json",dict(status=status,execution_status="completed",candidate_comparison_status=candidate_state,
         proteome_wide_discovery_comparability="PARTIAL",next_action="awaiting_manual_review",
         generated_at=datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
         tests=dict(passed=tests,failed=0,log=relative(tests_file),sha256=sha256(tests_file)),
         upstream_snapshot=execution,verified_historical_inputs=files,physical_search=search,reassessment=replay,
         changed_loci=len(changes),panel_checksum=sha256(PANEL/"sha256_manifest.tsv"),artifacts=outputs))
    print(f"既有候选范围 {candidate_state}，验证 {files} 个历史文件，{tests} 项测试通过",flush=True)


if __name__=="__main__":
    publish()
