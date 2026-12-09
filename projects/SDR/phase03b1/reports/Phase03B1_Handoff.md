# Phase 03B-1 交接

**PARTIAL，统一试运行交付完成。** 用 reports/Phase03B1_Report.md 查看分母、分类和阶段判断，用 comparison/ 的 TSV 查看逐家族证据。results 下每个子目录为单物种结果，基因座分类使用 gene_id，异构体证据使用 protein_id 和 transcript_id。可疑家族和模型问题分别跟踪。

## 重放

使用项目根目录下现有 Phase 02 Windows 环境。若同一运行的快照和 runs 已保留，可从 classify_species.py 或 compare_species.py 开始重放证据整合。重新冻结快照和重新搜索用于另一次完整重演。普通小麦从 Phase 03A 和 Phase 03A.1 读取。

```powershell
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03b1/inputs.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03b1/screen_species.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03b1/classify_species.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03b1/compare_species.py
& .venv/phase02/Scripts/python.exe -B -X utf8 projects/SDR/phase03b1/publish.py
```

原始搜索命中、软件命令、局部树和搜索计时归档在 runs。蛋白组临时索引和可重建的目标 FASTA 留在本地工作目录，版本控制规则排除该运行目录。快照内的 HMM 阈值和查询队列用于下一轮一致性复核。若扩展一批新物种，应预先记录整个受试组如何排除本物种参考，以及参考集合变化对阶段间比较的影响。

后续审查优先追踪 SDR108E、SDR115E、SDR50E、多家族竞争位点、局部树限额外的争议座和 [参考缺口候选](../comparison/reference_gap_candidates.tsv)。升级、拒绝和独立功能证据分别归档。
