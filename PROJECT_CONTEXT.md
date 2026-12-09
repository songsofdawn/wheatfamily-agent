# WheatFamily-Agent 项目上下文

新 Codex 任务先读本文件，再读 [AGENTS.md](AGENTS.md) 与所涉阶段的交接和输入清单。本快照对应 2026-12-10 审计，历史科学基线为 `9c2d2dbc600382853e8c0a14dda069d0befa5902`。

## 定位与范围

项目建设面向植物基因家族比较基因组学的科研自动化流程。SDR 是首个试点，长期可迁移至 PRX、UGT、CYP、GST。当前目标是完成一篇以麦族 SDR 的家族组成、拷贝保留、复制与进化分化为主线的原创计算研究。按可获得的证据加入基因结构、调控和功能分化分析。项目范围为纯计算。

## 固定数据版本

Phase 01 验收为 COMPLETE，锁定 Ensembl Plants Release 63。九种材料共 45 个核心原始压缩文件，另有 4 个补充 ncRNA。本次审计逐件重算 SHA-256。目录、下载来源、注释版本和质量记录分别见 [基因组目录](database/metadata/genome_catalog.json)、[官方文件清单](database/metadata/genome_manifest.tsv)及[跨文件 QC](database/metadata/cross_file_consistency.tsv)。

| 组别 | 材料、组装号、注释版本 |
| --- | --- |
| Ta | Chinese Spring，IWGSC RefSeq v2.1，GCA_018294505.1，2018-04-IWGSC/2023-06 |
| Td | Svevo v1，GCA_900231445.1，2017-05-Svevo.v1 |
| Tdic | Zavitan，WEWSeq v1.0，GCA_002162155.1，2017-05-WEWSeq |
| Tu | G1812，Tu2.0，GCA_003073215.1，IGDB_Final |
| Aet | AL8/78，Aet v4.0，GCA_002575655.1，2017-10-UCD/2017-10 |
| Hv | Morex V3，GCA_904849725.1，2021-04-JHI |
| Sc | Lo7，GCA_902687465.1，Feb2019.HC |
| 方法开发参考 | At Col-0，TAIR10，GCA_000001735.1，Araport11；Os Nipponbare，IRGSP-1.0，GCA_001433935.1，2022-09-RAPDB/2019-06 |

独立 Svevo Rel.2.0 是 Phase 04E 的复核证据，正文的四家族分母仍使用原 Svevo v1。项目中被忽略的大型文件可能本机可用，先按清单核对实际路径。

## 科研基线

- **Phase 02 PARTIAL。** v0.3 为冻结执行口径，科研仍为暂定。先搜索所有异构体，再以物种、组装和原始 gene ID 定义的基因座为单位。历史清单、训练参照、独立功能对照分开评估。[规程](projects/SDR/phase02c/reports/SDR_Identification_Protocol_v0.3.md) · [执行快照](projects/SDR/phase03b2/config/v03_execution_snapshot.yaml)
- **Phase 03 筛查整合 COMPLETE，科研 PARTIAL。** 5,291 个候选、2,547 个暂定接纳、316 个严格比较。严格集包含 SDR114C 111、SDR117E 142、SDR119C 45、SDR368C 18；核心暂定共 393。SDR460A 有 122 个暂定座，严格为 0。03C 共 15 个可计算 ML 树场景，SDR460A 严格树不可估计。[目录](projects/SDR/phase03b2/integration/Triticeae_SDR_gene_catalog.tsv) · [严格集](projects/SDR/phase03b2/datasets/strict_comparison_set.tsv) · [系统发育场景](projects/SDR/phase03c/scenario_summary.tsv)
- **Phase 04A–04E 科研 PARTIAL。** 04A 历史为 2,459 个双侧共线、353 个严格正交候选、537 个暂定正交候选。04D 基于 19,847 个饱和查询×库补跑，分别为 2,487、350、533。论文配对主分析采用 04D，04A 用同队列作敏感性，04A 的原缺位窗口与 04D/04E 的专项叠加一并追踪。[04A](projects/SDR/phase04/04A/Report.md) · [04D 重放](projects/SDR/phase04d/01_methods/Report.md) · [04E](projects/SDR/phase04e/Handoff.md)
- **Phase 05A 规划 COMPLETE，整体科研 PARTIAL。** 05B 完善基因结构、基序、染色体和亚基因组分母；05C 做复制和可估计编码序列率的比较；05D 做条件允许的组织表达、顺式元件与功能注释；05E 整合论文和可复现补充材料。[覆盖矩阵](projects/SDR/phase05a/Analysis_Coverage_Audit.tsv) · [研究路线](projects/SDR/phase05a/Phase05_Roadmap.md)

## 证据边界

成员身份、家族归属、蛋白/CDS 完整性、异构体、功能证据分别记录。严格集用于可比较的科研分母。保守 motif、Pfam 域、系统发育和局部 RNA 分别约束结构、家族假设与局部剪接。麦族候选底物、产物和催化活性仍未知。需区分候选同源或复制、定根祖先关系及确有证据的事件，样本内未检出保留检测局限。

- G04/G05 的缺注释座获独立 Svevo Rel.2.0 高可信注释支持。G04 共享 GT–AG 有小穗读段，G05 的两个模型仍缺直接转录支持。G07 有局部共享连接与 M02 末端线索，完整异构体均待验证。
- SDR117E 4A／7A 共存获 AABB 阶段的计算支持。4A 有第 7 同源群背景，确切断点、供体、演化方向和起源机制未定。
- SDR460A 原门槛对标注功能的 PIP 参考产生架构假阴性，候选成员和功能仍为暂定。SDR73C／SDR7C 的参考敏感性复核支持部分蛋白的 SDR73C 侧归属，冻结状态不变。边界和 G 位点为专项，核心严格统计保持四家族口径。
- 现有局部剪接与前缀读段分析不足以回答全家族组织表达。定量矩阵、注释映射和可检验背景通过后再做推断，否则记 BLOCKED。[结论表](projects/SDR/phase05a/Claim_Evidence_Matrix.tsv)

## Codex 执行约定

原始基因组、历史阶段结果及冻结规程只读。每个新阶段独立输出，引用相对路径、来源/版本、原始 ID、参数、分母、未通过条目及校验清单。先做低成本试验，规模扩大以输入验收和风险为依据。文档报告和日志用中文，代码变量、文件名和目录名用英文。缺条件的分析使用 PARTIAL 或 BLOCKED。保留用户已存在的工作与未跟踪文件，按明确授权提交或推送。旧 13 候选的实验构想仅供历史追溯。

下一步先做 Ta、Td 四个 SDR117E 4A／7A 焦点座的 GFF3—证据 CDS—蛋白—树叶 ID 对账，验证结构与染色体分布表的主键、坐标、相位和复制对照分母。[05A 交接](projects/SDR/phase05a/Phase05A_Handoff.md)
