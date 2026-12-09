# Phase 02C 实验对照与泄漏检查

核验了 24 条阳性和 25 条困难阴性记录。其中包含已在 Phase 02B 见过的记录及新结构。域或机制有直接实验支持；PDB 使用存档实体的实验构建体序列，可能含实验标签、缺少天然转运肽或仅保存成熟蛋白。家族号只在有项目命名依据时填写。每个连通分量只取一条作为评估单位。

严格组剩 10 个阳性簇、8 个阴性簇。阴性包含跨物种 Rossmann 酶及其它类似氧化还原酶，用于挑战结构域和同源证据，记录的物种可逐条筛选。旧多 Pfam 漏检的严格阳性为 5COA_1，逐项依据见结果表。仍未达到每类至少 20 个独立簇的目标。

全库 BLASTP 使用 E ≤ 0.001。边要求氨基酸一致性 ≥ 70%、双向单 HSP 覆盖 ≥ 75%，或一致性 ≥ 95%、长度 ≥ 80、任一方向覆盖 ≥ 90% 的近全长片段。显式匹配序列哈希及 UniProt accession。与 Phase 02/02B 参考、可提取种子和实际查询相连的分量，以及包含旧实验面板或 At/Os 的分量，均排除出严格组。Pfam 原始种子全集的独立性无法证明，因此“严格”限定于本地可审计参考。旧结果与新分类分别保留。

在模型比较前用固定 Phase 02B 参数运行该面板。本阶段 HMM 比较仅以既有留出组和旧开发阴性定阈，面板结果没有参与阈值选择。此面板由人工精选且类别比例由设计决定，precision 与 F1 仅描述此面板。阴性以未获准纳入计 TN，身份状态另列；NA 表示此条件下指标不定义。区间为 Wilson 95% 区间。

| 面板 | 方法 | TP | FP | TN | FN | Recall 95% CI | Specificity 95% CI |
|---|---|---:|---:|---:|---:|---|---|
| panel_cluster_replay | method_A | 20 | 0 | 19 | 1 | 0.773306,0.991544 | 0.831821,1.000000 |
| panel_cluster_replay | method_B | 20 | 0 | 19 | 1 | 0.773306,0.991544 | 0.831821,1.000000 |
| panel_cluster_replay | method_C | 21 | 0 | 19 | 0 | 0.845361,1.000000 | 0.831821,1.000000 |
| panel_cluster_replay | method_D | 21 | 0 | 19 | 0 | 0.845361,1.000000 | 0.831821,1.000000 |
| panel_cluster_replay | method_union | 21 | 0 | 19 | 0 | 0.845361,1.000000 | 0.831821,1.000000 |
| panel_cluster_replay | method_intersection | 20 | 0 | 19 | 1 | 0.773306,0.991544 | 0.831821,1.000000 |
| panel_strict | method_A | 9 | 0 | 8 | 1 | 0.595850,0.982124 | 0.675592,1.000000 |
| panel_strict | method_B | 9 | 0 | 8 | 1 | 0.595850,0.982124 | 0.675592,1.000000 |
| panel_strict | method_C | 10 | 0 | 8 | 0 | 0.722467,1.000000 | 0.675592,1.000000 |
| panel_strict | method_D | 10 | 0 | 8 | 0 | 0.722467,1.000000 | 0.675592,1.000000 |
| panel_strict | method_union | 10 | 0 | 8 | 0 | 0.722467,1.000000 | 0.675592,1.000000 |
| panel_strict | method_intersection | 9 | 0 | 8 | 1 | 0.595850,0.982124 | 0.675592,1.000000 |

[阳性](../benchmark/independent_positive_panel.tsv) · [阴性](../benchmark/hard_negative_panel.tsv) · [逐条误判及证据](../benchmark/panel_method_outcomes.tsv) · [全指标](../benchmark/panel_metrics.tsv) · [下载记录](../runs/panel_download_manifest.tsv) · [来源排除记录](../runs/panel_source_exclusions.tsv)
