# Phase 05B-4 冻结证据异构体的树敏感性

**05B-4A COMPLETE，05B-4B COMPLETE。** 以第 19 次提交为历史基准。03C 归档原序列、MSA、树和参考末端经过逐 tip 对账。SDR114C、SDR117E、SDR119C 分别有 22、24、10 条冻结证据蛋白与树实际使用的官方蛋白不同。SDR368C 的 18 个座序列一致，沿用 21-tip 归档。

## 实验和参数

MAFFT v7.526，归档参数 `--quiet --auto --thread 1`。IQ-TREE 2.4.0 Windows 二进制 SHA-256 与归档一致。固定 JTT+I+G4、JTT+R4 和 JTT+R2，分别用于 SDR114C、SDR117E、SDR119C，保留 1000 次 SH-aLRT、1000 次 UFBoot、种子 31523 和 2 线程。A0 是历史 ModelFinder 归档，A1 直接用原 MSA 固定模型复现，A2 重比对旧序列，A3 仅替换 L064，A4 是施加同一配对列规则的 A2/A3 重建。参见[预定口径](Analysis_Rules.md)、[运行场景](tree_scenario_manifest.tsv)、[逐末端对账](tree_input_reconciliation.tsv)及[替换](isoform_replacements.tsv)。

A4 对 144 个未改序列的末端对齐去缺口残基坐标。共享占有率至少 80% 且 L064 两侧均有残基的列保留。计数为 `{'shared_tip_occupancy_below_0.80': 190, 'no_identical_144_tip_residue_map': 173, 'retained': 468, 'L064_gap_in_one_or_both': 17}`。每条全比对比较另登记可追溯列映射。见[掩蔽坐标](alignment_mask_coordinates.tsv)、[列匹配](alignment_homology_map.tsv)、[逐列 QC](alignment_column_qc.tsv)及[比对 QC](alignment_qc.tsv)。

A4 两套 468 列 MSA 的字节和树指纹一致。共同比对去除了本单替换的序列差异，因此这部分比较量化了移去差异列后的结果。掩蔽本身相对于两个未掩蔽场景均改变 18 条分割。

## Td 7A 的单替换

L064 由 `TRITD7Av1G026230.1`（551 aa）换为 `.8`（478 aa）。表中支持度为 SH-aLRT／UFBoot，枝长为预计每位点替换数。优先记录历史精确分割。精确分割变化时列出满足四焦点投影的最小分割，全部枝和叶见[焦点分割](focal_split_comparison.tsv)与[六组焦点树距离](focal_pairwise_distances.tsv)。

| 场景 | 4A | 7A | 4A 枝长 | 7A 枝长 |
| --- | --- | --- | ---: | ---: |
| archive | 99.6/100 | 99.8/100 | 0.0255852285 | 0.03537978 |
| A1 | 99.6/100 | 99.8/100 | 0.0256159361 | 0.0354055647 |
| control | 99.6/100 | 99.8/100 | 0.0256159316 | 0.035405535 |
| A3 | 99.5/100 | 99.9/100 | 0.0253479184 | 0.0276685924 |
| A4_control | 100.0/100 | 98.2/100 | 0.0196219747 | 0.0171161686 |
| A4_single | 100.0/100 | 98.2/100 | 0.0196219747 | 0.0171161686 |
| evidence | 99.8/100 | 99.9/100 | 0.025568059 | 0.02783056 |

报告 4A/7A 与 Ta/Td 同号对应时，同时引用[04E 双侧锚点](focal_local_synteny_context.tsv)。同号分割支持与局部组装证据共同约束 AABB 共存解释。定根、断点、供体、方向和首次形成双拷贝机制仍待独立证据。

## 全树与三个家族的共同替换

| 家族 | 比较 | RF | 归一化 RF | 左树双高分割拓扑保留 | 在右树仍双高 |
| --- | --- | ---: | ---: | ---: | ---: |
| SDR114C | archive_to_control | 2 | 0.009 | 67/67 | 67/67 |
| SDR114C | matched_full_replacement | 50 | 0.225 | 60/68 | 58/68 |
| SDR114C | archive_to_evidence | 50 | 0.225 | 59/67 | 57/67 |
| SDR117E | archive_to_control | 8 | 0.028 | 99/99 | 99/99 |
| SDR117E | matched_full_replacement | 34 | 0.120 | 94/99 | 90/99 |
| SDR117E | archive_to_evidence | 40 | 0.141 | 94/99 | 90/99 |
| SDR119C | archive_to_control | 0 | 0.000 | 26/26 | 26/26 |
| SDR119C | matched_full_replacement | 34 | 0.378 | 16/26 | 15/26 |
| SDR119C | archive_to_evidence | 34 | 0.378 | 16/26 | 15/26 |
| SDR117E | archive_msa_reproduction | 8 | 0.028 | 99/99 | 99/99 |
| SDR117E | realignment_control | 0 | 0.000 | 99/99 | 99/99 |
| SDR117E | single_replacement | 0 | 0.000 | 99/99 | 98/99 |
| SDR117E | masked_single_replacement | 0 | 0.000 | 94/94 | 94/94 |
| SDR117E | mask_effect_control | 36 | 0.127 | 98/99 | 92/99 |
| SDR117E | mask_effect_single | 36 | 0.127 | 97/98 | 91/98 |

近端按距实际替换叶至少一个枝端点 ≤2 边计，按全部分割比较机会。各列是描述性比例，枝的位置受其所在树影响。

- SDR114C 丢失边近端比例 15/25，同树保留边为 26/86。新增边近端比例 16/25。
- SDR117E 丢失边近端比例 11/17，同树保留边为 41/125。新增边近端比例 11/17。
- SDR119C 丢失边近端比例 11/17，同树保留边为 11/28。新增边近端比例 8/17。

共同替换包含真实改序列的所有成员。逐分割支持度、枝长和叶集合在[变化表](supported_split_comparison.tsv)，含同源候选配对的[逐对变化](candidate_pair_tree_changes.tsv)。同一 MSA 的归档复现偏差与实验对照已独立量化。需要核对模型、支持度及成员影响时使用各场景 IQ-TREE 结果与回执。

## 论文原陈述与交付

- C05 SDR114C 。限定为归档输入下的树，分割逐条核查。匹配替换 RF=50，左树双高分割拓扑保留 60/68，在替换树仍双高 58。
- C05 SDR117E 。限定为归档输入下的树，分割逐条核查。匹配替换 RF=34，左树双高分割拓扑保留 94/99，在替换树仍双高 90。
- C05 SDR119C 。限定为归档输入下的树，分割逐条核查。匹配替换 RF=34，左树双高分割拓扑保留 16/26，在替换树仍双高 15。
- C08 four_core_families 。保留历史计数，树依赖配对另逐对复核。04D 严格配对证据中 27 条的直接双叶分割或其双支持状态改变。保留原双侧锚点、04A/04D 分类与竞争状态。
- C09 four_core_families 。保留 04A/04D 成员集对账。建树复核针对蛋白分割，亚基因组组员和配对证据仍引用历史版本。
- C10 four_core_families 。保留独立的复制候选证据。串联、近端与片段候选依照历史基因顺序和锚点；配对树证据单列。
- C19 SDR117E 。保留 7 系邻域及候选边界。04E 局部顺序证据独立于本轮重建树。
- C20 SDR117E 。保留机制待判。无根蛋白树、侧翼和端点投影无法定根或定位供体。
- C18 SDR117E single。保留 AABB 共存解释的树和邻域证据。A3 Ta_Td_4A 99.5/100；A3 Ta_Td_7A 99.9/100；A4_single Ta_Td_4A 100.0/100；A4_single Ta_Td_7A 98.2/100。历史精确全树分割均保留 True。Tdic 4A 对应座仍由独立组装和邻域支持。
- C18 SDR117E full。保留 AABB 共存解释的树和邻域证据。evidence Ta_Td_4A 99.8/100；evidence Ta_Td_7A 99.9/100。历史精确全树分割均保留 True。Tdic 4A 对应座仍由独立组装和邻域支持。

[逐条论文陈述](phylogenetic_claim_sensitivity.tsv) · [图表与逐图数据](figure_index.tsv) · [双语图注](Figure_Legends.md) · [输入来源和哈希](input_manifest.tsv) · [校验](Validation_Report.md)。
