# 野生二粒小麦 Zavitan 转录本策略对照

| 指标 | A 全部异构体 | B 代表蛋白 | C 代表蛋白与救援 |
| --- | --- | --- | --- |
| 输入蛋白 | 295,286 | 62,569 | 62,569 |
| 每个搜索所用目标序列 | 295,286 | 62,569 | 62,569 |
| 本轮新增引擎搜索蛋白 | 0 | 62,569 | 0 |
| SDR 候选座 | 960 | 852 | 964 |
| High confidence | 282 | 243 | 282 |
| Probable | 142 | 128 | 144 |
| Ambiguous | 536 | 481 | 538 |
| Rejected | 0 | 0 | 0 |
| 仅非代表异构体检出的候选座 | 112 | 0 | 112 |
| 异构体间已接纳家族冲突座 | 2 | 0 | 2 |
| 接纳证据含竞争家族座 | 3 | 1 | 3 |
| 与 A 有家族标签的接纳座完全一致 | 415 | 361 | 415 |
| 本轮实际搜索秒数 | NA | 24.461 | 复用 B |
| 历史搜索秒数 | 92.593 | NA | 复用 A 的 92.593 |
| 本轮 0.1 秒采样进程树 RSS 峰值 MiB | NA | 314.0 | 复用 B |

B 覆盖 A 的 848/960 个候选座（88.33%）。同范围历史代表投影到独立 B，存在 5 个新增报告候选座和 0 个丢失报告候选座。B 中有 519 个候选座在历史搜索范围内同时出现异构体身份、域或模型差异。A 的 415 个有标签接纳座用于计算家族一致数。A 与 B 均已接纳且均有标签的 361 座中，361 座标签相同。C 证据整合和差异检查实测 3.747 秒，其中包括文件读取和全局序列比对。

A 接纳而 B 未接纳的 55 座中，55 座有非代表蛋白通过原 v0.3 证据重放（A 为 high confidence 29 座、probable 26 座）。其中 7 座在 B 连候选并集也未进入。非代表蛋白在 24 座具有 v0.3 核心域覆盖达标的 GA 命中，2 座有合规 FAR 配对，两类并集 26 座。核心域达标为原规程的覆盖条件，仍可有未覆盖的残基。可信度来自多证据判定及竞争信号审计。蛋白完整性、家族身份及实验功能分别解释。

| 基因座 | A／B | 代表蛋白 | 优先核查的非代表蛋白 | 非代表家族 | 域覆盖达标／FAR | 证据复核 |
| --- | --- | --- | --- | --- | --- | --- |
| TRIDC1AG001350 | high_confidence／ambiguous | TRIDC1AG001350.2 | TRIDC1AG001350.3 | SDR117E | False／True | admitted_with_review_flags |
| TRIDC1AG001520 | high_confidence／ambiguous | TRIDC1AG001520.3 | TRIDC1AG001520.4 | SDR117E | False／True | admitted_with_review_flags |
| TRIDC1AG003150 | probable／ambiguous | TRIDC1AG003150.4 | TRIDC1AG003150.1 | SDR358U | False／False | admitted_with_review_flags |
| TRIDC1AG031300 | high_confidence／ambiguous | TRIDC1AG031300.4 | TRIDC1AG031300.1 | SDR7C | True／False | admitted_with_review_flags |
| TRIDC1BG000630 | high_confidence／ambiguous | TRIDC1BG000630.2 | TRIDC1BG000630.1 | SDR117E | False／False | admitted_with_review_flags |
| TRIDC1BG004730 | probable／ambiguous | TRIDC1BG004730.5 | TRIDC1BG004730.4 | SDR67E | False／False | admitted_by_v03 |
| TRIDC1BG031330 | high_confidence／ambiguous | TRIDC1BG031330.1 | TRIDC1BG031330.2 | SDR12C | True／False | admitted_with_review_flags |
| TRIDC1BG057440 | high_confidence／not_candidate | TRIDC1BG057440.2 | TRIDC1BG057440.1 | SDR68C | True／False | admitted_with_review_flags |
| TRIDC2AG022220 | probable／ambiguous | TRIDC2AG022220.2 | TRIDC2AG022220.3 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC2AG051180 | high_confidence／not_candidate | TRIDC2AG051180.3 | TRIDC2AG051180.1 | SDR114C | False／False | admitted_with_review_flags |
| TRIDC2AG060830 | high_confidence／ambiguous | TRIDC2AG060830.2 | TRIDC2AG060830.1 | SDR17C | True／False | admitted_with_review_flags |
| TRIDC2AG068050 | probable／ambiguous | TRIDC2AG068050.3 | TRIDC2AG068050.1 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC2AG068070 | probable／ambiguous | TRIDC2AG068070.4 | TRIDC2AG068070.2 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC2BG014540 | high_confidence／not_candidate | TRIDC2BG014540.9 | TRIDC2BG014540.6 | SDR114C | True／False | admitted_with_review_flags |
| TRIDC2BG017900 | high_confidence／not_candidate | TRIDC2BG017900.1 | TRIDC2BG017900.2 | SDR110C | True／False | admitted_with_review_flags |
| TRIDC2BG044180 | high_confidence／ambiguous | TRIDC2BG044180.3 | TRIDC2BG044180.2 | SDR119C | True／False | admitted_with_review_flags |
| TRIDC3BG000360 | high_confidence／ambiguous | TRIDC3BG000360.2 | TRIDC3BG000360.3 | SDR460A | False／False | admitted_by_v03 |
| TRIDC4AG013880 | probable／ambiguous | TRIDC4AG013880.7 | TRIDC4AG013880.4 | SDR6E | False／False | admitted_by_v03 |
| TRIDC4AG036660 | high_confidence／ambiguous | TRIDC4AG036660.8 | TRIDC4AG036660.7 | SDR34C | True／False | admitted_with_review_flags |
| TRIDC4AG040850 | probable／ambiguous | TRIDC4AG040850.1 | TRIDC4AG040850.8 | NA | True／False | admitted_with_review_flags |
| TRIDC4AG045940 | high_confidence／ambiguous | TRIDC4AG045940.18 | TRIDC4AG045940.9 | AT4G13250.1 | True／False | admitted_with_review_flags |
| TRIDC4BG001340 | high_confidence／ambiguous | TRIDC4BG001340.9 | TRIDC4BG001340.3 | SDR7C | True／False | admitted_with_review_flags |
| TRIDC4BG001420 | high_confidence／ambiguous | TRIDC4BG001420.3 | TRIDC4BG001420.7 | SDR7C | True／False | admitted_with_review_flags |
| TRIDC4BG012940 | high_confidence／ambiguous | TRIDC4BG012940.2 | TRIDC4BG012940.7 | SDR34C | True／False | admitted_with_review_flags |
| TRIDC4BG036440 | probable／ambiguous | TRIDC4BG036440.5 | TRIDC4BG036440.4 | SDR6E | False／False | admitted_with_review_flags |
| TRIDC5AG008340 | high_confidence／ambiguous | TRIDC5AG008340.1 | TRIDC5AG008340.2 | SDR119C | True／False | admitted_with_review_flags |
| TRIDC5AG027240 | probable／ambiguous | TRIDC5AG027240.4 | TRIDC5AG027240.7 | NA | True／False | admitted_with_review_flags |
| TRIDC5AG029760 | probable／ambiguous | TRIDC5AG029760.4 | TRIDC5AG029760.3 | SDR1E | False／False | admitted_with_review_flags |
| TRIDC5AG059990 | probable／ambiguous | TRIDC5AG059990.1 | TRIDC5AG059990.9 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC5AG067650 | probable／ambiguous | TRIDC5AG067650.3 | TRIDC5AG067650.4 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC5AG068700 | probable／ambiguous | TRIDC5AG068700.5 | TRIDC5AG068700.1 | SDR358U | False／False | admitted_by_v03 |
| TRIDC5AG073690 | probable／ambiguous | TRIDC5AG073690.4 | TRIDC5AG073690.3 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC5BG010120 | high_confidence／ambiguous | TRIDC5BG010120.3 | TRIDC5BG010120.2 | SDR119C | True／False | admitted_with_review_flags |
| TRIDC5BG011310 | probable／ambiguous | TRIDC5BG011310.2 | TRIDC5BG011310.3 | SDR108E | False／False | admitted_by_v03 |
| TRIDC5BG031470 | high_confidence／ambiguous | TRIDC5BG031470.2 | TRIDC5BG031470.5 | SDR1E | True／False | admitted_with_review_flags |
| TRIDC5BG044400 | probable／ambiguous | TRIDC5BG044400.1 | TRIDC5BG044400.6 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC5BG044430 | probable／ambiguous | TRIDC5BG044430.1 | TRIDC5BG044430.2 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC5BG044480 | probable／ambiguous | TRIDC5BG044480.2 | TRIDC5BG044480.1 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC5BG044540 | probable／ambiguous | TRIDC5BG044540.2 | TRIDC5BG044540.5 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC5BG060560 | high_confidence／not_candidate | TRIDC5BG060560.2 | TRIDC5BG060560.1 | SDR68C | True／False | admitted_with_review_flags |
| TRIDC5BG077130 | high_confidence／ambiguous | TRIDC5BG077130.1 | TRIDC5BG077130.3 | AT3G01980.1 | True／False | admitted_with_review_flags |
| TRIDC5BG080110 | high_confidence／ambiguous | TRIDC5BG080110.5 | TRIDC5BG080110.4 | AT3G01980.1 | True／False | admitted_with_review_flags |
| TRIDC5BG080660 | probable／ambiguous | TRIDC5BG080660.6 | TRIDC5BG080660.9 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC6AG001350 | high_confidence／ambiguous | TRIDC6AG001350.5 | TRIDC6AG001350.7 | SDR460A | False／False | admitted_by_v03 |
| TRIDC6AG020260-44843 | probable／ambiguous | TRIDC6AG020260.2 | TRIDC6AG020260.10 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC6AG056740 | probable／ambiguous | TRIDC6AG056740.3 | TRIDC6AG056740.2 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC6BG039200 | high_confidence／ambiguous | TRIDC6BG039200.1 | TRIDC6BG039200.2 | SDR12C | True／False | admitted_with_review_flags |
| TRIDC6BG057360 | high_confidence／ambiguous | TRIDC6BG057360.2 | TRIDC6BG057360.8 | AT4G13250.1 | True／False | admitted_with_review_flags |
| TRIDC7AG012600 | high_confidence／ambiguous | TRIDC7AG012600.2 | TRIDC7AG012600.1 | SDR12C | True／False | admitted_with_review_flags |
| TRIDC7AG018280 | probable／ambiguous | TRIDC7AG018280.1 | TRIDC7AG018280.3 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC7AG027900 | high_confidence／not_candidate | TRIDC7AG027900.4 | TRIDC7AG027900.9 | SDR12C | True／False | admitted_with_review_flags |
| TRIDC7AG062460 | probable／not_candidate | TRIDC7AG062460.5 | TRIDC7AG062460.3 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC7BG056000 | probable／ambiguous | TRIDC7BG056000.2 | TRIDC7BG056000.4 | SDR108E | False／False | admitted_with_review_flags |
| TRIDC7BG064850 | probable／ambiguous | TRIDC7BG064850.1 | TRIDC7BG064850.2 | SDR4E | False／False | admitted_by_v03 |
| TRIDC7BG065310 | high_confidence／ambiguous | TRIDC7BG065310.4 | TRIDC7BG065310.7 | SDR115E | False／False | admitted_with_review_flags |

## 具有多个已接纳异构体家族的基因座

| 策略 | 基因座 | 蛋白与家族一 | 蛋白与家族二 | 整体比对一致比例 |
| --- | --- | --- | --- | --- |
| A | TRIDC2BG043370 | TRIDC2BG043370.9 SDR152C | TRIDC2BG043370.4 SDR65C | 0.416667 |
| C | TRIDC2BG043370 | TRIDC2BG043370.9 SDR152C | TRIDC2BG043370.4 SDR65C | 0.416667 |
| A | TRIDC7BG065310 | TRIDC7BG065310.2 SDR108E | TRIDC7BG065310.7 SDR115E | 0.447368 |
| C | TRIDC7BG065310 | TRIDC7BG065310.2 SDR108E | TRIDC7BG065310.7 SDR115E | 0.447368 |

原 v0.3 家族标签为暂定。同座冲突保留各蛋白标签且基因座家族留空。逐蛋白审核记录 BLAST 的双向覆盖、竞争同源、Pfam 与 HMM 得分和域坐标、FAR 配对、模型异常及和代表蛋白的全局比对。比对只解释序列差异，沿用原身份判定。人工独立复核状态留在队列。

[候选队列](../comparison/manual_review_queue.tsv) · [救援蛋白证据](../comparison/isoform_rescue_candidates.tsv) · [家族冲突及比对证据](../comparison/family_assignment_discordance.tsv)
