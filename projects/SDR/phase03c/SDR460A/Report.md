# SDR460A 家族分析

历史严格集中为 0 座，因此严格树与相应统计不可估计。历史排除记录显示缺少符合原标准的核心域或 FAR 证据。证据较强子集要求高置信 SDR、家族支持、完整模型和无主要冲突，用于附加敏感性分析。

| 集合 | 基因座 | 树末端 | ML 模型 | 双支持／内部边 | 对齐列 | 保守列 | 警示末端 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 附加证据较强子集 | 105 | 108 | JTT+I+G4 | 61／105 | 456 | 63 | 14 |
| 暂定接纳 | 122 | 125 | JTT+G4 | 66／122 | 531 | 52 | 31 |

## 七物种成员分布

| 物种 | 冻结严格集 | 证据较强子集 | 暂定接纳集 |
| --- | --- | --- | --- |
| Ta | 0 | 31 | 36 |
| Td | 0 | 21 | 21 |
| Tdic | 0 | 15 | 22 |
| Tu | 0 | 9 | 12 |
| Aet | 0 | 9 | 10 |
| Hv | 0 | 8 | 8 |
| Sc | 0 | 12 | 13 |

## 序列分化

物种对使用共同可判读的氨基酸列，计算未校正差异比例。每对至少覆盖较短序列的 60%，且共同残基不少于 50。统计纳入旁系及同源拷贝，样本数、倍性和基因座构成会影响中位数。计数中的零指当前数据口径未纳入成员。

| 集合 | 物种对中位数最小 | 物种对中位数最大 | 跨物种对中位数的中位数 | 精确序列组 |
| --- | --- | --- | --- | --- |
| 附加证据较强子集 | Td／Aet 0.550 | Td／Tu 0.559 | 0.555 | 89 |
| 暂定接纳 | Aet／Hv 0.551 | Ta／Tdic 0.566 | 0.559 | 106 |

## 支持度与敏感性

两棵树限制到 105 个共有基因座后，共有 97 个无根分割，Robinson–Foulds 距离为 10，分割 Jaccard 为 0.906542。53 个共有分割在两边均具有 SH-aLRT ≥80 和 UFBoot ≥95。共同基因座中 0 座在两套纳入口径下选中的异构体不同。树末端的官方 ID、蛋白序列和筛选字段保留在成员名录。

保守列按至少 80% 成员覆盖及可判读残基中至少 90% 一致计算。基序表为 TG...G.G 和 Y...K 的位置扫描。MAFFT 对齐、同一对齐中的高支持与基序保留供谱系和模型解释。酶活及正交关系需要额外证据。对精确重复序列及支持缺失的内部边以分支表为准。

| 集合 | 检出辅因子样模式的成员 | 检出 YxxxK 样模式的成员 | 高占有列 | 简约信息列 | 支持缺失边 | UFBoot 收敛相关系数 |
| --- | --- | --- | --- | --- | --- | --- |
| 附加证据较强子集 | 0 | 37 | 303 | 286 | 2 | 0.999 |
| 暂定接纳 | 0 | 39 | 299 | 301 | 2 | 0.999 |

- **附加证据较强子集**　[成员](evidence_rich/members.tsv) · [MSA](evidence_rich/alignment.fasta) · [树](evidence_rich/ml.treefile) · [模型报告](evidence_rich/ml.iqtree) · [分支支持](evidence_rich/branch_support.tsv) · [保守列](evidence_rich/alignment_columns.tsv) · [基序](evidence_rich/motif_occurrences.tsv) · [异常序列](evidence_rich/sequence_QC.tsv) · [物种统计](evidence_rich/species_member_counts.tsv) · [物种对距离](evidence_rich/species_pair_divergence.tsv) · [PDF](evidence_rich/overview.pdf) · [SVG](evidence_rich/overview.svg) · [PNG](evidence_rich/overview.png)
- **暂定接纳**　[成员](provisional/members.tsv) · [MSA](provisional/alignment.fasta) · [树](provisional/ml.treefile) · [模型报告](provisional/ml.iqtree) · [分支支持](provisional/branch_support.tsv) · [保守列](provisional/alignment_columns.tsv) · [基序](provisional/motif_occurrences.tsv) · [异常序列](provisional/sequence_QC.tsv) · [物种统计](provisional/species_member_counts.tsv) · [物种对距离](provisional/species_pair_divergence.tsv) · [PDF](provisional/overview.pdf) · [SVG](provisional/overview.svg) · [PNG](provisional/overview.png)
