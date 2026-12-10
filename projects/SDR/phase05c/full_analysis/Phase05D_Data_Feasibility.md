# Phase 05D 数据可行性与启动

已启动 Ta 组织表达和功能参照的低成本入组。对 95 个 Ta 冻结严格座，从 WheatOmics 2.0 查询 Chinese Spring 的 PRJEB5314 paired atlas，95 座取得表达记录，共 1425 个座–组织/时期汇总值。服务端返回基因级平均 TPM 与 SD。原研究为根、茎、叶、穗、籽粒各三个时期并有生物学重复，API 是汇总接口，不能用作重复级检验输入。服务端以 02G 检索，当前 03G 通过显式别名匹配，所有转换和碰撞见逐座表。用非相同品系或同源拷贝有歧义的记录继续单列。

- TraesCS4A03G0970700 → TraesCS4A02G388600，15 个组织/时期，焦点别名双向记录 True。
- TraesCS7A03G0214000 → TraesCS7A02G089400，15 个组织/时期，焦点别名双向记录 True。

该图谱中，TraesCS4A03G0970700 在 stem_Z30 的图谱均值最高（2.543 TPM）；TraesCS7A03G0214000 在 leaf_Z10 的图谱均值最高（2.108 TPM）。组织阶段排序限于图谱均值，不推导显著性、转录本特异表达或 Ta/Td 差异。

PRJNA780107 有 0–10 DAP 的六个籽粒时期、各三个生物学重复，研究明确使用 IWGSC RefSeq v2.1，适合作独立籽粒发育对照。两个项目的运行索引请求与状态均保留。公开归档的原始读段适合需要时定向量化；当前优先使用可对账的公开 TPM，保持统计描述层级。

- projects/SDR/phase05d/expression/public_receipts/PRJEB5314_runs.tsv，retrieved，57 条运行；压缩数据 348.6 GB。
- projects/SDR/phase05d/expression/public_receipts/PRJNA780107_runs.tsv，retrieved，18 条运行；压缩数据 153.5 GB。

2016 年小麦 TaFAR2/3/4 功能构建体按公共 EMBL CDS 翻译与本版全部 Ta 官方蛋白作精确对账。3 个构建体完成对账，1 个与冻结核心异构体有精确蛋白匹配。未精确匹配的构建体保持参考证据，功能归因限于实验对象。表达数据先作为 Ta 焦点组织/发育背景，Td 的表达需单独核实同品系与版本。

[WheatOmics 表达接口](https://wheatomics.sdau.edu.cn/api/docs) · [PRJEB5314](https://www.ebi.ac.uk/ena/browser/view/PRJEB5314) · [PRJNA780107 原研究](https://doi.org/10.3390/biology11020281) · [TaFAR 构建体研究](https://doi.org/10.1038/srep25008)

[Phase 05D 表达 ID](../../phase05d/expression/expression_id_mapping.tsv) · [公开数据回执](../../phase05d/expression/public_input_receipts.tsv) · [Ta 焦点表达](../../phase05d/expression/Ta_SDR117E_focal_developmental_expression.tsv) · [功能参照对账](../../phase05d/expression/functional_reference_mapping.tsv)
