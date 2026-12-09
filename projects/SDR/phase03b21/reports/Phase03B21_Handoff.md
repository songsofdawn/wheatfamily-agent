# Phase 03B-2.1 交接

阶段状态 **PARTIAL**。既有候选的统一参考对照 **COMPLETE**。普通小麦原候选集以外的发现范围留待人工决定。Phase 03B-2 原始数据库由历史来源列指向。本阶段的新对照与逐异构体结果独立保存在 phase03b21。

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
