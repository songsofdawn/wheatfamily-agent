# 历史成员与注释异常

逐一核查 28 个既有案例。复用本地 Release 63 蛋白、CDS、GFF3、基因组及历史 MSU 6.1 注释和 RAP–MSU 对照表。根据附近映射锚点取窗口重跑 TBLASTN（E ≤ 1e-5），保留正反链、外显子和 CDS 的重叠核算。当前 CDS 独立从同链基因组坐标拼接翻译，比对正式 CDS 及蛋白。历史蛋白和当前异构体的本地比对使用 BLOSUM62，开缺口 -11、延伸 -1。HSP 覆盖为历史查询坐标并集；窗口内近缘基因和反链 HSP 均保留。

| 历史座 | 旧蛋白长度 | 原映射记录的当前长度 | 同历史链 HSP / 总 HSP | 结论 |
|---|---:|---|---:|---|
| AT3G44540 | NA | AT3G44540.1:493,AT3G44540.3:312,AT3G44540.2:312 | 0/0 | recovered_architecture |
| AT5G22420 | NA | AT5G22420.3:357,AT5G22420.4:373,AT5G22420.5:322,AT5G22420.2:303,AT5G22420.1:409,AT5G22420.6:357,AT5G22420.7:303 | 0/0 | recovered_architecture |
| AT1G47290 | 439 | AT1G47290.2:439,AT1G47290.1:382 | 0/0 | experimental_development_positive |
| AT3G47520 | 403 | AT3G47520.1:403 | 0/0 | experimental_development_negative |
| LOC_Os04g30550 | 177 | NA | 2/2 | review |
| LOC_Os02g43510 | 147 | NA | 1/1 | review |
| LOC_Os04g22380 | 314 | Os04t0291000-01:64 | 12/12 | review |
| LOC_Os10g40000 | 134 | NA | 6/6 | review |
| LOC_Os02g38440 | 325 | Os02t0597900-01:61 | 3/3 | review |
| LOC_Os01g70540 | 1561 | Os01t0930950-00:108,Os01t0931000-00:152 | 5/5 | review |
| LOC_Os11g25110 | 141 | NA | 3/3 | review |
| LOC_Os11g25230 | 89 | NA | 2/2 | review |
| LOC_Os04g22730 | 99 | NA | 2/2 | review |
| LOC_Os03g38700 | 120 | NA | 2/2 | review |
| LOC_Os09g14570 | 120 | NA | 2/2 | review |
| LOC_Os11g25220 | 139 | Os11t0439100-00:92 | 3/3 | review |
| LOC_Os07g07450 | 265 | NA | 1/2 | review |
| LOC_Os03g32170 | 396 | Os11t0351555-03:396,Os11t0351555-01:396,Os11t0351555-02:396,Os03t0436400-03:396,Os03t0436400-01:396,Os03t0436400-02:396 | 1/1 | same_chromosome_mapping_supported |
| LOC_Os03g30870 | 321 | Os03t0422600-00:273 | 2/2 | current_SDR_supported_model_review |
| LOC_Os03g34230 | 274 | NA | 1/1 | review |
| LOC_Os09g31506 | 220 | NA | 29/29 | review |
| LOC_Os09g31522 | 127 | NA | 10/10 | review |
| LOC_Os07g41080 | 700 | Os07t0602050-00:347,Os07t0602100-01:59 | 24/24 | review |
| LOC_Os09g09270 | 106 | NA | 2/2 | review |
| LOC_Os07g46920 | 298 | NA | 12/12 | review |
| LOC_Os07g46900 | 954 | NA | 15/15 | review |
| LOC_Os01g13610 | 326 | Os01t0237500-01:97,Os01t0237750-00:121 | 8/8 | review |
| Os10g0417600 | 378 | Os10t0417600-01:378 | 0/0 | experimental_development_positive |

短模型按当前 CDS/翻译与历史序列局部对应进行判断。CDS 外同源片段支持进一步检查缺失外显子、邻座或历史注释来源。它们不足以确定具有真实剪接的转录本。

- LOC_Os04g22380 · Os04t0291000-01 当前 64 aa。局部比对一致性 100.0%，旧序列覆盖 11.5%，当前序列覆盖 56.2%。GFF3 同链 CDS 拼接翻译与当前蛋白一致为 True。
- LOC_Os02g38440 · Os02t0597900-01 当前 61 aa。局部比对一致性 100.0%，旧序列覆盖 18.8%，当前序列覆盖 100.0%。GFF3 同链 CDS 拼接翻译与当前蛋白一致为 True。
- LOC_Os11g25220 · Os11t0439100-00 当前 92 aa。局部比对一致性 66.0%，旧序列覆盖 33.1%，当前序列覆盖 54.3%。GFF3 同链 CDS 拼接翻译与当前蛋白一致为 True。
- LOC_Os03g30870 · Os03t0422600-00 当前 273 aa。局部比对一致性 92.4%，旧序列覆盖 74.8%，当前序列覆盖 91.2%。GFF3 同链 CDS 拼接翻译与当前蛋白一致为 True。

葡萄使用同一 PN40024 12X.2 组装上的两套 Grapedia 坐标转移。将旧 GSVIVT 转录本与 v1 用同链、双向 CDS 重叠 ≥80% 连接，核对本地 Ensembl v1 蛋白 ID。状态为 {'overlap_unresolved': 48, 'single_v1_coordinate_candidate': 156, 'single_v1_locus_no_peptide': 1}。坐标候选保留为后续验证入口，当前没有把替代蛋白当作恢复的历史原序列或新增 HMM 种子。[Grapedia 原始档案](https://grapedia.org/files-download/)

[逐例结论](../benchmark/member_case_resolution.tsv) · [异构体、外显子和翻译](../benchmark/member_case_isoforms.tsv) · [逐 HSP 重叠](../benchmark/member_case_genomic_hsps.tsv) · [葡萄映射](../benchmark/vitis_historical_mapping.tsv) · [葡萄逐转录本重叠](../benchmark/vitis_mapping_links.tsv)
