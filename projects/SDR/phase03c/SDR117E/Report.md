# SDR117E 家族分析

两棵树对应同一历史鉴定口径下的不同纳入范围。

| 集合 | 基因座 | 树末端 | ML 模型 | 双支持／内部边 | 对齐列 | 保守列 | 警示末端 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 冻结严格比较 | 142 | 145 | JTT+R4 | 99／142 | 755 | 114 | 4 |
| 暂定接纳 | 171 | 174 | JTT+R4 | 113／171 | 772 | 115 | 30 |

## 七物种成员分布

| 物种 | 冻结严格集 | 暂定接纳集 |
| --- | --- | --- |
| Ta | 39 | 41 |
| Td | 30 | 33 |
| Tdic | 13 | 26 |
| Tu | 12 | 19 |
| Aet | 9 | 11 |
| Hv | 19 | 21 |
| Sc | 20 | 20 |

## 序列分化

物种对使用共同可判读的氨基酸列，计算未校正差异比例。每对至少覆盖较短序列的 60%，且共同残基不少于 50。统计纳入旁系及同源拷贝，样本数、倍性和基因座构成会影响中位数。计数中的零指当前数据口径未纳入成员。

| 集合 | 物种对中位数最小 | 物种对中位数最大 | 跨物种对中位数的中位数 | 精确序列组 |
| --- | --- | --- | --- | --- |
| 冻结严格比较 | Tdic／Aet 0.457 | Tu／Sc 0.483 | 0.471 | 128 |
| 暂定接纳 | Td／Tu 0.453 | Ta／Sc 0.476 | 0.467 | 157 |

## 支持度与敏感性

两棵树限制到 142 个共有基因座后，共有 126 个无根分割，Robinson–Foulds 距离为 26，分割 Jaccard 为 0.828947。94 个共有分割在两边均具有 SH-aLRT ≥80 和 UFBoot ≥95。共同基因座中 0 座在两套纳入口径下选中的异构体不同。树末端的官方 ID、蛋白序列和筛选字段保留在成员名录。

保守列按至少 80% 成员覆盖及可判读残基中至少 90% 一致计算。基序表为 TG...G.G 和 Y...K 的位置扫描。MAFFT 对齐、同一对齐中的高支持与基序保留供谱系和模型解释。酶活及正交关系需要额外证据。对精确重复序列及支持缺失的内部边以分支表为准。

| 集合 | 检出辅因子样模式的成员 | 检出 YxxxK 样模式的成员 | 高占有列 | 简约信息列 | 支持缺失边 | UFBoot 收敛相关系数 |
| --- | --- | --- | --- | --- | --- | --- |
| 冻结严格比较 | 0 | 142 | 486 | 533 | 0 | 0.997 |
| 暂定接纳 | 0 | 170 | 485 | 544 | 0 | 0.997 |

- **冻结严格比较**　[成员](strict/members.tsv) · [MSA](strict/alignment.fasta) · [树](strict/ml.treefile) · [模型报告](strict/ml.iqtree) · [分支支持](strict/branch_support.tsv) · [保守列](strict/alignment_columns.tsv) · [基序](strict/motif_occurrences.tsv) · [异常序列](strict/sequence_QC.tsv) · [物种统计](strict/species_member_counts.tsv) · [物种对距离](strict/species_pair_divergence.tsv) · [PDF](strict/overview.pdf) · [SVG](strict/overview.svg) · [PNG](strict/overview.png)
- **暂定接纳**　[成员](provisional/members.tsv) · [MSA](provisional/alignment.fasta) · [树](provisional/ml.treefile) · [模型报告](provisional/ml.iqtree) · [分支支持](provisional/branch_support.tsv) · [保守列](provisional/alignment_columns.tsv) · [基序](provisional/motif_occurrences.tsv) · [异常序列](provisional/sequence_QC.tsv) · [物种统计](provisional/species_member_counts.tsv) · [物种对距离](provisional/species_pair_divergence.tsv) · [PDF](provisional/overview.pdf) · [SVG](provisional/overview.svg) · [PNG](provisional/overview.png)
