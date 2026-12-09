# 粗山羊草 AL8/78 转录本策略对照

| 指标 | A 全部异构体 | B 代表蛋白 | C 代表蛋白与救援 |
| --- | --- | --- | --- |
| 输入蛋白 | 258,680 | 39,614 | 39,614 |
| 每个搜索所用目标序列 | 258,680 | 39,614 | 39,614 |
| 本轮新增引擎搜索蛋白 | 0 | 39,614 | 0 |
| SDR 候选座 | 522 | 452 | 538 |
| High confidence | 146 | 128 | 146 |
| Probable | 65 | 72 | 71 |
| Ambiguous | 311 | 252 | 321 |
| Rejected | 0 | 0 | 0 |
| 仅非代表异构体检出的候选座 | 86 | 0 | 86 |
| 异构体间已接纳家族冲突座 | 5 | 0 | 5 |
| 接纳证据含竞争家族座 | 7 | 0 | 7 |
| 与 A 有家族标签的接纳座完全一致 | 203 | 186 | 203 |
| 本轮实际搜索秒数 | NA | 15.643 | 复用 B |
| 历史搜索秒数 | 82.67 | NA | 复用 A 的 82.67 |
| 本轮 0.1 秒采样进程树 RSS 峰值 MiB | NA | 243.4 | 复用 B |

B 覆盖 A 的 436/522 个候选座（83.52%）。同范围历史代表投影到独立 B，存在 17 个新增报告候选座和 0 个丢失报告候选座。B 中有 330 个候选座在历史搜索范围内同时出现异构体身份、域或模型差异。A 的 203 个有标签接纳座用于计算家族一致数。A 与 B 均已接纳且均有标签的 186 座中，186 座标签相同。C 证据整合和差异检查实测 3.735 秒，其中包括文件读取和全局序列比对。

A 接纳而 B 未接纳的 17 座中，17 座有非代表蛋白通过原 v0.3 证据重放（A 为 high confidence 12 座、probable 5 座）。其中 6 座在 B 连候选并集也未进入。非代表蛋白在 4 座具有 v0.3 核心域覆盖达标的 GA 命中，2 座有合规 FAR 配对，两类并集 6 座。核心域达标为原规程的覆盖条件，仍可有未覆盖的残基。可信度来自多证据判定及竞争信号审计。蛋白完整性、家族身份及实验功能分别解释。

| 基因座 | A／B | 代表蛋白 | 优先核查的非代表蛋白 | 非代表家族 | 域覆盖达标／FAR | 证据复核 |
| --- | --- | --- | --- | --- | --- | --- |
| AET0Gv20030700 | high_confidence／ambiguous | AET0Gv20030700.4 | AET0Gv20030700.5 | SDR115E | False／False | admitted_with_review_flags |
| AET1Gv20506500 | probable／ambiguous | AET1Gv20506500.1 | AET1Gv20506500.4 | SDR108E | False／False | admitted_with_review_flags |
| AET1Gv20528300 | high_confidence／not_candidate | AET1Gv20528300.33 | AET1Gv20528300.8 | SDR7C | True／False | admitted_with_review_flags |
| AET1Gv21046300 | probable／ambiguous | AET1Gv21046300.5 | AET1Gv21046300.4 | SDR1E | False／False | admitted_with_review_flags |
| AET2Gv20222400 | probable／ambiguous | AET2Gv20222400.3 | AET2Gv20222400.8 | SDR6E | False／False | admitted_with_review_flags |
| AET2Gv20369600 | high_confidence／not_candidate | AET2Gv20369600.3 | AET2Gv20369600.16 | SDR115E | False／False | admitted_with_review_flags |
| AET4Gv20014300 | high_confidence／ambiguous | AET4Gv20014300.3 | AET4Gv20014300.5 | SDR117E | False／True | admitted_with_review_flags |
| AET5Gv21223100 | high_confidence／not_candidate | AET5Gv21223100.7 | AET5Gv21223100.9 | SDR119C | True／False | admitted_with_review_flags |
| AET6Gv20394500 | high_confidence／ambiguous | AET6Gv20394500.5 | AET6Gv20394500.9 | SDR31E | False／False | admitted_with_review_flags |
| AET6Gv20561200 | high_confidence／ambiguous | AET6Gv20561200.1 | AET6Gv20561200.3 | SDR12C | True／False | admitted_with_review_flags |
| AET6Gv20575900 | high_confidence／ambiguous | AET6Gv20575900.3 | AET6Gv20575900.4 | SDR114C | True／False | admitted_with_review_flags |
| AET6Gv20704500 | high_confidence／ambiguous | AET6Gv20704500.5 | AET6Gv20704500.3 | NA | False／False | admitted_with_review_flags |
| AET6Gv20976700 | probable／ambiguous | AET6Gv20976700.2 | AET6Gv20976700.4 | SDR98U | False／False | admitted_with_review_flags |
| AET6Gv20987200 | high_confidence／not_candidate | AET6Gv20987200.4 | AET6Gv20987200.2 | AT4G00560.1 | False／False | admitted_with_review_flags |
| AET7Gv20061300 | high_confidence／ambiguous | AET7Gv20061300.2 | AET7Gv20061300.1 | SDR117E | False／True | admitted_with_review_flags |
| AET7Gv20212700 | high_confidence／not_candidate | AET7Gv20212700.17 | AET7Gv20212700.7 | SDR460A | False／False | admitted_with_review_flags |
| AET7Gv20613700 | probable／not_candidate | AET7Gv20613700.11 | AET7Gv20613700.9 | SDR108E | False／False | admitted_with_review_flags |

## 具有多个已接纳异构体家族的基因座

| 策略 | 基因座 | 蛋白与家族一 | 蛋白与家族二 | 整体比对一致比例 |
| --- | --- | --- | --- | --- |
| A | AET2Gv20362400 | AET2Gv20362400.5 SDR108E | AET2Gv20362400.4 SDR115E | 0.367164 |
| C | AET2Gv20362400 | AET2Gv20362400.5 SDR108E | AET2Gv20362400.4 SDR115E | 0.367164 |
| A | AET2Gv20369600 | AET2Gv20369600.13 SDR108E | AET2Gv20369600.16 SDR115E | 0.685864 |
| C | AET2Gv20369600 | AET2Gv20369600.13 SDR108E | AET2Gv20369600.16 SDR115E | 0.685864 |
| A | AET2Gv20631300 | AET2Gv20631300.9 SDR152C | AET2Gv20631300.2 SDR65C | 0.356037 |
| C | AET2Gv20631300 | AET2Gv20631300.9 SDR152C | AET2Gv20631300.2 SDR65C | 0.356037 |
| A | AET2Gv20931000 | AET2Gv20931000.4 SDR114C | AET2Gv20931000.1 SDR17C | 0.391304 |
| C | AET2Gv20931000 | AET2Gv20931000.4 SDR114C | AET2Gv20931000.1 SDR17C | 0.391304 |
| A | AET5Gv21073900 | AET5Gv21073900.9 SDR152C | AET5Gv21073900.10 SDR65C | 0.666667 |
| C | AET5Gv21073900 | AET5Gv21073900.9 SDR152C | AET5Gv21073900.10 SDR65C | 0.666667 |

原 v0.3 家族标签为暂定。同座冲突保留各蛋白标签且基因座家族留空。逐蛋白审核记录 BLAST 的双向覆盖、竞争同源、Pfam 与 HMM 得分和域坐标、FAR 配对、模型异常及和代表蛋白的全局比对。比对只解释序列差异，沿用原身份判定。人工独立复核状态留在队列。

[候选队列](../comparison/manual_review_queue.tsv) · [救援蛋白证据](../comparison/isoform_rescue_candidates.tsv) · [家族冲突及比对证据](../comparison/family_assignment_discordance.tsv)
