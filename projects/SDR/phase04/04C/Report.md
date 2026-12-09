# Phase 04C｜SDR73C／SDR7C 边界验证

新增 11 条可追溯参考。SDR73C 获得 4 条 LPOR，其中地钱 O80333、绿藻 Q39617 分别提供两个与历史共享簇不同的全长参照，豌豆 Q01289 和黄瓜 Q41249 归入历史共享簇。SDR7C 获得 7 条植物参考，来自豌豆和拟南芥 TIC32 支系及 *Euphorbia peplus* EpSDR 支系。EpSDR 记录按版本化 ENA CDS、原始物种、完整翻译和论文家族注释交叉核验。EpSDR-2 和 EpSDR-8 分别为 231 aa、286 aa，保留于扩展树并排除于全长敏感性场景。数据库功能证据、同源推断及历史归属分别记录。[植物 SDR 家族命名和历史清单](https://link.springer.com/article/10.1186/1471-2229-12-219) · [植物 LPOR 的家族背景](https://pmc.ncbi.nlm.nih.gov/articles/PMC7165480/) · [豌豆 TIC32](https://www.uniprot.org/uniprotkb/Q6RVV4) · [EpSDR 原始研究](https://pubmed.ncbi.nlm.nih.gov/35584121/)

| 场景 | SDR73C 参考／簇 | SDR7C 参考／簇 | 双高支持 SDR73C 侧的候选 | 模型 |
| --- | ---: | ---: | ---: | --- |
| 扩展参考 | 8／4 | 16／15 | 29／29，支持 100／100 | WAG+G4 |
| 去共享簇及短参考 | 2／2 | 14／13 | 29／29，支持 100／100 | WAG+I+G4 |

在两套场景中，29 条候选蛋白均最靠近 SDR73C 参考，且均位于一条双高支持的分隔边的 SDR73C 一侧。去共享簇场景还出现可把所有候选放在参照 SDR73C 之外的相邻分割，该边支持较低（SH-aLRT 54.2，UFBoot 74）。历史共享簇剔除后的高支持结果减轻了单簇依赖。所有候选的序列级家族假设更新为**支持 SDR73C**，冻结名录仍保留原有状态。该候选队列针对原先的参考敏感座构建，家族边界推广至其他座需要更广的反例。参考簇为全局一致性 ≥80% 的比较归属，用于记录抽样相关性，不能当作已经完成的祖先位点证明。

两座争议模型的独立表达层分别记录外显子连接、全长转录本和蛋白翻译。详见逐条读段和异构体验证报告。

[参考序列清单](reference_sequence_inventory.tsv) · [新增参考 FASTA](new_reference_proteins.fasta) · [29 条候选复评](boundary_candidate_reassessment.tsv) · [参考分隔边](family_separating_splits.tsv) · [两套参考纳入矩阵](scenario_reference_membership.tsv) · [争议转录本验证](Disputed_Transcript_Report.md)
