# SDR73C／SDR7C 家族边界

纳入 22 个复核座，包含两个争议座的多个非重复蛋白模型。AET .7 与 .2 同序列，.7 关联保留于排除表。.3 的同源命中低于 v0.3 门槛，序列保留在前序证据包。大麦候选序列只保留一次，Q42850 精确匹配参考排除。

SDR7C 有 8 个历史参考簇，缺少已归档的实验阳性。SDR73C 有 2 个归档簇。P21218、Q8W3D9、historical:783 共享一个簇。每簇一条参考的场景在该簇仅保留 P21218，以控制相关参考的重复采样。移除该簇后只余短参考 historical:785，属于对锚点依赖性的压力检验。独立且全长的参考仍不足以冻结家族界线。

| 集合 | 基因座 | 树末端 | ML 模型 | 双支持／内部边 | 对齐列 | 保守列 | 警示末端 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 全长与短型 | 22 | 42 | WAG+G4 | 7／39 | 609 | 278 | 10 |
| 两短型共有核心列 | 22 | 42 | LG+G4 | 7／39 | 251 | 202 | 10 |
| 每簇一条参考 | 22 | 39 | VT+G4 | 6／36 | 608 | 278 | 10 |
| 移除共享参考簇 | 22 | 39 | WAG+G4 | 5／36 | 608 | 278 | 10 |

| 场景 | SDR73C 最近 | SDR7C 最近 | 两组参考分隔边 | 双高支持分隔边 | UFBoot 收敛相关系数 |
| --- | --- | --- | --- | --- | --- |
| 全长与短型 | 29 | 0 | 1 | 1 | 0.994 |
| 两短型共有核心列 | 29 | 0 | 1 | 1 | 0.993 |
| 每簇一条参考 | 29 | 0 | 1 | 1 | 0.99 |
| 移除共享参考簇 | 29 | 0 | 2 | 1 | 0.998 |

29 条候选蛋白在四个场景均最靠近 SDR73C 参考。四棵树均有一条分支将全部这些候选及可用 SDR73C 锚点与 SDR7C 参考分开，SH-aLRT 和 UFBoot 均为 100。四场景均达到 0.99 的全树 UFBoot 收敛相关系数。

## 优先座模型

| 蛋白 | 全长与短型最近锚 | 共有核心最近锚 | 每簇一参考最近锚 | 移除共享簇最近锚 |
| --- | --- | --- | --- | --- |
| AET1Gv20441900.1 | SDR73C | SDR73C | SDR73C | SDR73C |
| AET1Gv20441900.2 | SDR73C | SDR73C | SDR73C | SDR73C |
| AET1Gv20441900.4 | SDR73C | SDR73C | SDR73C | SDR73C |
| AET1Gv20441900.5 | SDR73C | SDR73C | SDR73C | SDR73C |
| AET1Gv20441900.6 | SDR73C | SDR73C | SDR73C | SDR73C |
| AET1Gv20441900.8 | SDR73C | SDR73C | SDR73C | SDR73C |
| HORVU.MOREX.r3.1HG0047060.1 | SDR73C | SDR73C | SDR73C | SDR73C |
| TuG1812G0100001929.01.T01 | SDR73C | SDR73C | SDR73C | SDR73C |
| TuG1812G0100001929.01.T02 | SDR73C | SDR73C | SDR73C | SDR73C |
| TuG1812G0100001929.01.T03 | SDR73C | SDR73C | SDR73C | SDR73C |

最近锚点按无根树枝长距离描述，树上存在多条相关参考时仍按各自同源簇记录。短型和长型在共享核心列中比较，移除共享簇场景检验参考依赖。复核队列由 SDR73C 参考敏感座构成，SDR7C 一侧以参考为主。这组距离和分隔边支持本队列的家族假设，座级边界状态继续待审。参考物种、证据类别、簇和树末端名称可回溯至成员表。

- **全长与短型**　[成员](full/members.tsv) · [MSA](full/alignment.fasta) · [树](full/ml.treefile) · [模型报告](full/ml.iqtree) · [分支支持](full/branch_support.tsv) · [保守列](full/alignment_columns.tsv) · [基序](full/motif_occurrences.tsv) · [异常序列](full/sequence_QC.tsv) · [物种统计](full/species_member_counts.tsv) · [物种对距离](full/species_pair_divergence.tsv) · [PDF](full/overview.pdf) · [SVG](full/overview.svg) · [PNG](full/overview.png)
- **两短型共有核心列**　[成员](shared_core/members.tsv) · [MSA](shared_core/alignment.fasta) · [树](shared_core/ml.treefile) · [模型报告](shared_core/ml.iqtree) · [分支支持](shared_core/branch_support.tsv) · [保守列](shared_core/alignment_columns.tsv) · [基序](shared_core/motif_occurrences.tsv) · [异常序列](shared_core/sequence_QC.tsv) · [物种统计](shared_core/species_member_counts.tsv) · [物种对距离](shared_core/species_pair_divergence.tsv) · [PDF](shared_core/overview.pdf) · [SVG](shared_core/overview.svg) · [PNG](shared_core/overview.png)
- **每簇一条参考**　[成员](cluster_balanced/members.tsv) · [MSA](cluster_balanced/alignment.fasta) · [树](cluster_balanced/ml.treefile) · [模型报告](cluster_balanced/ml.iqtree) · [分支支持](cluster_balanced/branch_support.tsv) · [保守列](cluster_balanced/alignment_columns.tsv) · [基序](cluster_balanced/motif_occurrences.tsv) · [异常序列](cluster_balanced/sequence_QC.tsv) · [物种统计](cluster_balanced/species_member_counts.tsv) · [物种对距离](cluster_balanced/species_pair_divergence.tsv) · [PDF](cluster_balanced/overview.pdf) · [SVG](cluster_balanced/overview.svg) · [PNG](cluster_balanced/overview.png)
- **移除共享参考簇**　[成员](omit_shared_cluster/members.tsv) · [MSA](omit_shared_cluster/alignment.fasta) · [树](omit_shared_cluster/ml.treefile) · [模型报告](omit_shared_cluster/ml.iqtree) · [分支支持](omit_shared_cluster/branch_support.tsv) · [保守列](omit_shared_cluster/alignment_columns.tsv) · [基序](omit_shared_cluster/motif_occurrences.tsv) · [异常序列](omit_shared_cluster/sequence_QC.tsv) · [物种统计](omit_shared_cluster/species_member_counts.tsv) · [物种对距离](omit_shared_cluster/species_pair_divergence.tsv) · [PDF](omit_shared_cluster/overview.pdf) · [SVG](omit_shared_cluster/overview.svg) · [PNG](omit_shared_cluster/overview.png)

[四场景逐蛋白对照](comparison_across_scenarios.tsv) · [核心列长短配对](shared_core/disputed_long_short_pairs.tsv) · [全长模型放置](full/boundary_placement.tsv) · [核心列放置](shared_core/boundary_placement.tsv) · [单簇参考放置](cluster_balanced/boundary_placement.tsv) · [移除共享簇放置](omit_shared_cluster/boundary_placement.tsv) · [排除记录](excluded_isoforms.tsv)
