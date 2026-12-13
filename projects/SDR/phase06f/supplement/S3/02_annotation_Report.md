# 任务 2｜11 个疑似缺注释窗口

11 个原坐标窗口、25 条原投影在同物种同染色体上归并为 **7 个区域**。原投影和 HSP 逐行保留。七个区域的拼接序列均从对应 Phase 01 官方组装直接再提取，逐碱基核对及 SHA-256 一致。GenomeThreader 1.7.3 以 rice 剪接模型做局部蛋白到基因组比对，重建 10 条输出模型，其中 G02 有两条相同 CDS 的输出。对模型核验阅读框、起止码、接头、重叠 GFF3 特征和相对参考覆盖，也比较了近缘物种的共线基因和蛋白。

| 区域 | 物种与位置 | 判读 |
| --- | --- | --- |
| G01 | Sc 5R:9,521,736–10,123,580 | 145 aa 单外显子 ORF。覆盖短查询的 81.9%，约为严格 SDR368C 家族中位长度的一半。同源短 ORF 待审。 |
| G02 | Ta 1A:9,301,961–9,480,718 | 重建约 297 aa，起点为 AGG，蛋白对应覆盖约 52.3%。部分模型，保留证据不足。 |
| G03 | Ta 7B:6,249,616–6,489,034 | 313 aa 部分模型，末端为 CGT，含 GT–CT 连接。缺少可靠的完整 CDS。 |
| G04 | Td 4A:617,025,405–617,089,808 | 370 aa 模型与 Tdic `TRIDC4AG051780.3` 的蛋白全局身份为 99.73%，起止和读框吻合。含 AT–AG 连接，列为可能缺注释，剪接待复核。 |
| G05 | Td 6B:1,178,559–1,544,254 | 504 aa、8 个 CDS 片段、7 个 GT–AG 连接。重建蛋白与投影来源 Tdic `TRIDC6BG000520.1` 完全一致。可能缺注释的优先候选。 |
| G06 | Td 7B:5,701,507–5,924,494 | 与 Ta G03 的重建结果高度一致，存在相同 GT–CT 接头和未闭合末端。保留部分模型状态。 |
| G07 | Tdic 3A:681,739,765–682,160,429 | 两条可重建 ORF。321 aa 模型含两个 GT–AG 连接，与 Ta 共线蛋白最高全局身份 97.52%。另一条模型含 GC–AT 连接，待复核。 |

G04、G05、G07 共 **3 个基因组支持的疑似缺注释区段**。短 ORF 与部分模型仍需排除伪基因、组装局部错误及剪接模型偏差。本轮无区段定为已丢失。

Chinese Spring、Svevo、Zavitan、Lo7 均应用同材料样本 mate 1 压缩前缀，对预测剪接连接及 CDS 内部用 40 nt、Phred ≥20 探针复核，并核对官方转录本是否共享探针。每份样本约 27.6 万到 60.7 万读段，未检出可归因于重建模型的剪接或外显子信号。缺少其他组织、全量读段、独立长读和位点特异验证。[三种小麦 RNA-seq 项目](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA624178) · [黑麦 Lo7 RNA-seq](https://www.ebi.ac.uk/ena/browser/view/PRJEB35461) · [GenomeThreader 发行源](https://genomethreader.org/download.html)

[区域判定](region_decisions.tsv) · [原始投影](original_projections.tsv) · [原始基因组 HSP](original_genomic_HSPs.tsv) · [CDS 与剪接模型](candidate_CDS_models.tsv) · [近缘蛋白比较](related_protein_model_comparison.tsv) · [GFF3 复核](official_gff3_features.tsv) · [RNA 探针](rna_candidate_model_probes.tsv) · [官方窗口 SHA-256](official_genome_window_verification.tsv)
