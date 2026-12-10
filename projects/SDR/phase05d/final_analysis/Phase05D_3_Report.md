# Phase 05D-3 官方功能注释、富集与 FAR 构建体对账

**注释和可验证背景的检验 COMPLETE。其他 KEGG 分支 BLOCKED。** 官方 Ensembl Plants 63 BioMart GO 覆盖 283/316 座，按 Ta、Td、Tdic、Tu、Aet、Hv、Sc 为 95/95、61/61、13/29、29/29、20/20、41/41、24/41。316 座均有冻结 E Pfam GA 证据。GO 关联未提供命名空间或名称时保留来源条目并排除该条目参与分域富集。GO 的来源证据代码保留到条目，来源实验码需要回到原实验对象核实。

七物种的 BioMart 基因清单与同版 GFF3 编码集完全对齐。用各 GO 域已有效注释的背景作单侧超几何检验，共 38,977 项，61 项通过各自检验族 BH 0.05。Tdic 的 BP 和 CC 在严格队列中的有效对象为零，分支 BLOCKED。Ta 全队列 MF 中 GO:0080019 为 39/95 对 45/69,910，FDR 约 1.31×10⁻¹⁰⁶。富集结果量化注释过度代表性，GO 与家族定义可能共享序列证据。 [Ensembl Plants 63 BioMart](https://jun2026-plants.ensembl.org/biomart/martview)

Ta taes 与 Hv hvg 的 RefSeq 和项目组装对齐，并建立唯一 NCBI GeneID 往返对应。Ta 有 62/95 座带 KO、51/95 座带通路，Hv 有 33/41 座带 KO、29/41 座带通路。共 655 项通路检验，18 项通过各自检验族 BH 0.05。蜡质相关通路 taes00073 在 51 个 Ta 有效研究座命中 27 个，背景为 131/13,087，FDR 约 1.85×10⁻³⁹。hvg00073 在 29 个 Hv 有效研究座命中 18 个，背景为 46/4,828，FDR 约 4.87×10⁻²⁹。两种材料分别检验。其余 KEGG 物种缺收录或版本匹配，阻塞原因见 `kegg_assembly_audit.tsv`。 [Ta taes](https://www.kegg.jp/entry/gn:taes) · [Hv hvg](https://www.kegg.jp/entry/gn:hvg)

TaFAR4 的 AMR68894.1 与 TraesCS5A03G1240000.1.CDS 全长 507 aa 精确相同。Wang 等报道其在 INVSur4# 酵母中产生 C22:0、C24:0、C26:0 初级醇，C24:0 占 83.2%，异源植物试验也支持初级醇生成。TaFAR2 首选 TraesCS7D03G0194700.3.CDS（99.595% 一致，494 aa 覆盖），TaFAR3 首选 TraesCS4B03G0020500.1.CDS（99.598% 一致，497 aa 覆盖）。两个首选比对均无缺口，均属 SDR117E 且为 E/R/T，并分别有 3 和 2 个近似候选座达到预设阈值。两者的唯一实验构建体定位仍缺精确序列。 [Wang 等原始论文](https://doi.org/10.1038/srep25008)
