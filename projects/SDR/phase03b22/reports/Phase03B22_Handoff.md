# Phase 03B-2.2 搜索检查点交接

当前交付涵盖七次单查询搜索、两个独立扩展面板与 291 条共享基准。两条额外参考各有七个完整物种蛋白组的命中来源记录。统一数据库继续沿用 Phase 03B-2，身份和家族变化尚待评估。候选目录外报告为空表，保留完整字段。

从仓库根目录用原 Phase 02 环境运行。归档目标库只读使用。若输入、参数及产物摘要一致，已完成的七次 BLASTP 会复用现有结果。

```powershell
$py = '.venv/phase02/Scripts/python.exe'
$stage = 'projects/SDR/phase03b22'
& $py -B -X utf8 "$stage/search_missing.py"
& $py -B -X utf8 "$stage/report_search.py"
```

检查结果后，下一步可按原 v0.3 分别重放主面板和独立对照，重点核查已有候选座内的新增异构体证据和此前 17 个变化座，大麦精确自匹配仅作为标记保留。

[检查点报告](Phase03B22_Search_Checkpoint.md) · [搜索回执](../search_manifest.json) · [参考校验清单](../reference_panel/sha256_manifest.tsv) · [291 条基准保留凭证](../baseline_291_receipts.tsv)
