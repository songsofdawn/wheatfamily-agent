# G05、G07、G04 基因组与转录验证

**状态 PARTIAL。** 从官方归档流式重取三个窗口，核验压缩基因组及 GFF3 的 SHA-256 与 Phase 01 验收清单一致。三个 1-based 闭区间序列哈希与 Phase 04D 记录逐一吻合。按原坐标和方向重建五条候选 CDS，另从同品系独立组装引入两条正式注释模型并投回 v1。当前全长转录本和翻译证据仍为未知。[官方输入和窗口哈希](official_region_sha256.tsv) · [逐模型证据](candidate_transcript_evidence.tsv)

## G05｜Svevo 6B

v1 区间在原 GFF3 缺少重叠基因注释。来源 Tdic `TRIDC6BG000520.1` 的蛋白与 `G05_M01` 的 504 aa 重建蛋白完全一致。其八段 CDS 在负链，首先检查了七个 GT–AG 剪接候选和各段的相位。终止密码子 TGA 来自 GenomeThreader 最后一段 CDS 紧邻的三个基因组碱基 1469944–1469946。独立 Svevo Rel.2.0 的 Chr6B 可无歧义地重建同一 504 aa ORF，七处供体、受体序列均保留。[独立映射](candidate_independent_assembly_evidence.tsv) · [逐剪接连接](splice_junction_evidence.tsv)

独立组装将这一基因座注释为高可信 `TrturSVE6B02G01693660.1`。它也有八段 CDS 和七个 GT–AG 连接，但第一编码外显子与 `G05_M01` 不同。正式注释转投 v1 后为 521 aa，剩余六个连接共享。区分两模型的第一条内含子为 6B:1474736–1474993（G05_M01）和 6B:1474736–1475063（G05_REL2_HC）。对 v1 的缺注释判定已获新版注释支持，504 aa 与 521 aa 的转录本身份需分别验证。[原始新版注释](candidate_independent_assembly_GFF.tsv) · [转投模型](candidate_alternative_model_evidence.tsv)

## G07｜Zavitan 3A

两模型均位于负链，共享前两处 GT–AG。M02 为 321 aa、三段 CDS，以 TGA 终止，与 Ta 3A 共线蛋白 `TraesCS3A03G1031600.1.CDS` 的全局身份约 97.52%。M01 为 316 aa、四段 CDS，以 TAG 终止。M01 独有的第三内含子为 3A:682139065–682139230，位于 GC–AT 边界，M02 的末端编码段则覆盖其部分序列。两个模型代表不同的计算剪接路径。是否在同一材料中产生两个真实异构体，取决于二者的特异连接或连续转录序列。M02 为优先复核结构。[模型和坐标](candidate_transcript_evidence.tsv) · [相邻基因和来源座](candidate_related_neighborhoods.tsv)

## G04｜Svevo 4A

`G04_M02` 的 AT–AG 内含子位于 v1 4A:617075650–617075706（57 bp）。独立 Svevo Rel.2.0 中同时保留 AT 和 AG，可重建相同的 370 aa 候选。新版高可信注释 `TrturSVE4A02G01075820.1` 保留这 57 bp，使用一个连续末端编码外显子，翻译预测为 389 aa。M02 的 AT–AG 是基因组允许但尚未获得直接验证的剪接模型。原 M01 具有三个 GT–AG，却在 CTT 开始。新版注释采用 M02 的 ATG 与连续末端，构成另外的、更完整的竞争模型。短读段需分别检查跨 AT–AG 的分子、整个 57 bp 保留区段及其与其它外显子连接的连锁。[新版 GFF3 片段](candidate_independent_assembly_GFF.tsv) · [转投模型](candidate_alternative_model_evidence.tsv)

## 全量 RNA 数据与证据等级

<!-- RNA_RESULTS_START -->

| 完整文库 | 全量读对 | 进入全基因组比对的读对 | 局部结果 |
|---|---:|---:|---|
| SRR15048201，Svevo 11 日龄叶片，6 h 处理 | 18,673,406 | 3,845 | 无达到标准的候选剪接连接 |
| SRR11514769，Zavitan 11 日龄叶片 | 24,965,932 | 197 | 1 个坐标不同的剪接连接获得支持 |
| SRR37105041，Svevo 小穗，Mock 4 d | 4,190,725 | 945 | 1 个坐标不同的剪接连接获得支持 |

Svevo 小穗 G04 的第一条 GT–AG（4A:617074879–617074961）由 2 个配对读名支持，按比对位置去重后为 1 个读段模式，MAPQ 中位数为 60。它是各 G04 模型共享的连接。小穗 AT–AG 特异连接计数为 0，以连续比对跨越整个 57 bp 保留区段并满足两端最低悬垂的片段数为 0。

G05 在已比对的同品系文库中未检出合格连接。候选 CDS 的最高覆盖比例为 0.0%。
G07 任一候选模型在单个样本中最多支持 1 个连接。逐位点证据表保留模型特异位点和读段相位。

Zavitan 叶片 G07 的第二条共享 GT–AG 有 2 个读对支持，覆盖候选 CDS 的约 92.8%。有 2 个读对在至少一端连续覆盖 M02 专属延伸区和候选终止位置，其中 0 个读对同时支持任一共享剪接。这为 M02 的末端局部结构提供支持，完整异构体和与前端外显子的连接仍未定相。M01 的计算终末外显子有 5 个局部连续读对，但 GC–AT 特异连接未获支持。


<!-- RNA_RESULTS_END -->

完整标准 SRA 通过 `vdb-validate` 后转成双端 FASTQ，两端读名配对、计数与 ENA 记录逐库一致，输出 SHA-256 已登记。全量逐对扫描使用正反链 19 nt 种子，保留任一端命中候选 CDS 或其局部基因组的读对。随后用完整官方基因组的分片索引进行 minimap2 `splice:sr` 比对，合并各分片后使用 MAPQ ≥30、两侧各 ≥10 nt 连续比对和非次要记录作为剪接统计条件。表中“独立 reads”按端别加比对起点及跨接边界去重，“片段”按配对读名去重。逐连接深度包含基因组两侧 10 bp 的中位数。相位列报告基因组 CDS phase，RNA 相位列记录同一读对支持的连接组合，两者分开解释。筛选保留全量数据中符合种子条件的读对，无法检出的低丰度或有序列差异的信号仍未知。[完整 FASTQ 指纹](sra_fastq_conversion.tsv) · [比对运行记录](full_rna_alignment_receipts.tsv) · [逐库模型证据](rna_model_by_run.tsv) · [逐库连接证据](rna_junction_by_run.tsv)

G05/G04 的高可信注释和独立组装提供基因组支持。G04 与 G07 还获得局部短读段支持。Svevo 公开资料报告多组织 ONT cDNA，另纳入公开普通小麦 Iso-Seq，本轮未取得可定位至候选的独立全长分子、Ribo-seq 或特异肽。尚未完成三个候选的全长转录本验证和实验验证。G07 的同品系近完整组装资源已定位，尚无本轮到新版 G07 的直接投影。[模型特异连续读段](model_specific_contiguous_evidence.tsv) · [公开证据及限制](public_evidence_sources.tsv) · [Svevo 转录组整合方法](https://doi.org/10.1111/pbi.70673)
