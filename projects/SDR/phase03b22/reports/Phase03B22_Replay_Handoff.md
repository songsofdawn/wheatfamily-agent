# Phase 03B-2.2 证据重放交接

范围为 206 个补跑命中座与 17 个历史变化座的去重并集。原名录、旧三套项目结果和搜索检查点保持只读。此交接仅分发定向重放产物，待人工决定是否采纳。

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
