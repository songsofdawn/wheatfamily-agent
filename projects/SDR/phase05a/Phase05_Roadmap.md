# Phase 05 论文研究路线

## 论文主线与问题

**麦族植物四个核心 SDR 家族的系统鉴定、比较基因组学与进化分化。** 以 SDR114C、SDR117E、SDR119C、SDR368C 的 316 个冻结严格基因座为论文比较对象。七种材料各代表一个参考组装。393 个核心暂定座只用于敏感性复核，2,547 个暂定接纳座用于 SDR 名录背景。SDR460A、SDR73C／SDR7C 与 G04/G05/G07 分别作为方法偏差、边界与注释可见性的专项证据。SDR117E 4A／7A 是主线内的局部演化案例，其候选断点另行限定表述。

| 研究问题 | 可检验的比较与解释边界 |
| --- | --- |
| 七种材料的家族组成如何不同？ | 比较冻结基因座的计数、占蛋白编码座比例、主要染色体密度与未定位比例。用暂定集和注释差异检验严格口径造成的表观变化，零计数留待定位证据解释。 |
| 多倍化后的亚基因组如何保留拷贝？ | Ta 与 A、B、D 参考同源组，Td/Tdic 的 A/B 组及 Tu/Aet 的可投影对应区。比较有信息的同源群单位、保留状态和未定比例，并保留 B 谱系代理和参考组装的局限。 |
| 哪些复制过程参与家族差异？ | 比较明确证据支持的串联、近端、片段与亚基因组同源候选，以及质量合格对的 Ks／Ka/Ks。判别复制类别及相对分化信号，保留时间及机制的备择解释。 |
| 家族结构和序列特征有何差异？ | 比较 CDS/exon 组织、核心域/FAR 架构、同源比对位点与基序覆盖。调控输入通过后补充匹配背景中的顺式元件比较。 |
| 组织表达与功能注释是否支持分化？ | 仅在版本兼容且样本可解释的数据集内比较组织偏好、同源组表达及 GO／KO 注释。数据不足的谱系和注释富集保持 BLOCKED，酶活和底物继续未知。 |
| 这些差异能约束哪些谱系演化解释？ | 用树、邻域、编码序列与条件允许的表达联合检验拷贝保留或分化线索。以 SDR117E 4A／7A 展示替代机制及可区分证据，依据版本敏感性和同源群依赖性限定推论。 |

## 共同执行规则

- 以 `species_id + assembly + gene_id` 的 `stable_locus_key` 为主键，证据单位扩展至 transcript/protein/CDS、树末端或成对键。表内记录域模型版本和坐标体系，分析对象标记 strict、provisional 或专项。冻结执行版本是 v0.3 暂定规程。
- 04D 重放为配对主版本，04A 用相同过滤作敏感性对照。版本字段贯穿配对、结果和图表。缺位投影采用 04A 及逐座的 04D/04E 证据。优先报告分母、效应量和区间。重复物种、亚基因组和同源群的依赖在分析中显式处理。七个单参考材料的比较没有种内群体重复。
- 在新目录登记输入路径、官方来源、品系、组装、注释、发布时间或快照、字节与 SHA-256。保存工具版本、参数、纳入/排除原因、原始 ID 和全量可审计结果。目录各自附 `input_manifest.tsv`、`run_manifest.json`、`sha256_manifest.tsv` 和中文报告。结果记录零、未观测、歧义、未检验与不适用。
- 05A 完成规划，05B 未启动，05C 尚未启动且正式率比较依赖合格 CDS 和配对，05D 的表达/GO/KEGG 主分析当前 **BLOCKED** 于兼容输入，顺式元件尚未启动，05E 正式论文图表待合格上游。
- 旧 `phase04d/06_phase05/Phase05_Research_Plan.md` 的 13 个候选用于了解历史筛选；其克隆、表达和酶学建议属于历史构想。本项目仅做计算研究。表达证据采用兼容的公开数据。

## Phase 05A｜状态整合与论文规划

| 项目 | 执行方案 |
| --- | --- |
| 科学问题 | 哪些名录、树、复制和候选证据已经能支持论文陈述？ |
| 输入 | `database/metadata/genome_manifest.tsv`、`phase03b2/datasets/dataset_manifest.json`、`phase03c/scenario_summary.tsv`、`phase04/sha256_manifest.tsv`、04D 及 04E 的同名清单和历史计划，阶段路径均相对 `projects/SDR/`。 |
| 方法 | 核对 Git 与 ignored 文件，逐键重算库内分类及前后配对，检查输出和输入哈希，整理证据等级及版本依赖。 |
| 预期结果 | 明确可用论文基线、待验证假设和真实缺口。 |
| 交付 | 根目录说明和 `phase05a/` 的状态、覆盖、结论矩阵、路线、交接、审计脚本和清单。 |
| 验收 | 冻结分母、配对前后、专项证据、测试及哈希均可追溯，历史结果保持原样。 |
| 风险 | 将历史状态误认为当前、将局部剪接当表达，或将规则相符写成生化确认。 |
| 低成本预验证 | 从候选与严格表按 locus key 重算，抽核 04A/04D 标签及临界专案例。 |
| 依赖 | 01–04E 的归档结果，本阶段已完成。 |

## Phase 05B｜基因结构、蛋白基序和染色体分布

| 项目 | 执行方案 |
| --- | --- |
| 科学问题 | 家族差异有多少与基因结构、域架构及染色体定位相关？SDR117E 双域和其他家族是否具有可重复的结构分布？ |
| 输入 | `phase03b2/datasets/strict_comparison_set.tsv` 和 `provisional_accepted_set.tsv`，`phase03b2/integration/Triticeae_SDR_isoform_evidence.tsv` 与 `integration/sequences/sequence_id_mapping.tsv`，`phase03c/scenario_summary.tsv` 关联的各严格 MSA、`members.tsv`、`motif_occurrences.tsv`，以及 `database/metadata/genome_manifest.tsv` 所列匹配 GFF3/FASTA。背景使用同版全部蛋白编码座和官方 seqid 长度。 |
| 方法 | 流式按 GFF3 ID/Parent 连接座与全部转录本，主分析用原 evidence transcript，官方代表型做敏感性。按链和 phase 核对 exon、CDS、UTR、长度、内含子数、译码及缺失。复用原 Pfam GA/域坐标并记录无域和冲突，按家族将已知基序投到 MSA 同源列；有需要再用小规模家族基序发现，保留多重检验及命中覆盖。按组装 seqid 和可定位长度绘制密度，Ta A/B/D、Td/Tdic A/B 用各自蛋白编码分母，未定位单列。 |
| 预期结果 | 四家族可比较的结构、基序和染色体基线，以及注释或异构体敏感的特征清单。 |
| 交付 | `phase05b/locus_features.tsv`、`isoform_features.tsv`、`id_mapping_audit.tsv`、`motif_domain_evidence.tsv`、`chromosome_denominators.tsv`、`family_distribution.tsv`、`figures/`、`Phase05B_Report.md`。 |
| 验收 | 316/316 严格座进入主表，逐项映射或给出原因，七种分母有来源。证据 CDS 的链、phase、翻译与原蛋白对账。任何出界、未定位、NA 与异构体选择可追溯。按家族和物种复核汇总与原 316 座一致。 |
| 风险 | 转录本/蛋白 ID 异名、负链 exon 顺序、缺 UTR、未定位 scaffold、不同注释造成跨物种偏差。SDR117E 架构会影响跨家族基序的可比性。 |
| 低成本预验证 | 先读 Ta 与 Td 的 GFF3、CDS 对应记录，取同号四个 SDR117E 4A／7A 焦点座。每座检验 gene→transcript→protein/CDS、坐标、phase、翻译及 FAR 域并复核 Ta/Td 染色体分母。加入负链、未定位和证据/代表异构体不一致的冻结座各一个作为边界用例。全量结构可先只扫 GFF3/CDS 无需重搜索。 |
| 依赖 | 依赖 05A 和 01/03 冻结输入。 |

## Phase 05C｜复制、Ks、Ka/Ks 与进化

| 项目 | 执行方案 |
| --- | --- |
| 科学问题 | 多少拷贝差异与串联、近端、片段或同源群保留相容？哪些编码序列对可比较分化速率？ |
| 输入 | `phase04d/01_methods/replayed/pairwise_evolutionary_evidence.tsv`、`duplication_candidates.tsv`、`ABD_homeolog_groups.tsv`、`orthology_group_members.tsv`，04A 同名基线及 `phase04/04A/copy_slot_audit.tsv`，`phase03b2/integration/sequences/Triticeae_SDR_evidence_CDS.fasta`、`sequence_id_mapping.tsv`、05B QC、04E 局部进化及断点表。 |
| 方法 | 预注册按基因顺序、物理距离和双侧锚点区分相邻串联、近端、片段和跨亚基因组同源关系。统计独立座/簇和座对，保留重叠类别与来源。缺位按有信息投影、已检出、疑似缺注释、未检出、不可判定计数。对证据一致的 CDS 对先做蛋白对齐并回译成密码子比对，过滤终止、移码、歧义和低覆盖列，记录有效密码子。估算 dN、dS 和比值，记录 dS 接近零、饱和、缺可比较位点或收敛失败。用同源组单位做区间或分层重采样，报告 04D/04A 同过滤敏感性，聚焦树分割与局部锚点联合约束。 |
| 预期结果 | 比较家族复制候选谱、可判保留率和可估计的编码序列分化，给出 4A／7A 案例的机制可辨别程度。 |
| 交付 | `phase05c/pair_selection.tsv`、`duplication_events.tsv`、`copy_retention.tsv`、`codon_alignment_qc.tsv`、`pairwise_rates.tsv`、`version_sensitivity.tsv`、`Phase05C_Report.md`。 |
| 验收 | 每个候选键、版本、原始序列与筛除原因可追溯。重复边和复用同源组的相关性有明确处理。可比较对报告 dN、dS、比值和不确定度；估计失败带原因。孤立比值和 Ks 峰只作为筛查线索，正选择、事件年代和物种级丢失另需可判证据。 |
| 风险 | 多拷贝错配、装配碎片、饱和或低 dS、重组或基因转换、物种采样和基因树定根不确定。缺高质量跨断点分子时机制解释保持 PARTIAL。 |
| 低成本预验证 | 取约 12–20 对，覆盖四家族、同号共线、串联、4A／7A 和一组 SDR117E 降级边。先测有效密码子和估算收敛率，再决定大表的覆盖与 dS 过滤阈值，冻结参数后报告阈值敏感性。 |
| 依赖 | 配对重放和小规模 CDS 对账可与 05B 并行。全量比较依赖其模型 QC 与分母。 |

## Phase 05D｜组织表达、启动子元件、GO/KEGG 与功能分化

| 项目 | 执行方案 |
| --- | --- |
| 科学问题 | 四家族或对应拷贝的组织调控、顺式基序和功能注释是否出现可重复差异？ |
| 输入 | 05B 的座/转录本映射、锁定 GFF3/基因组、05C 的可靠同源组；可核验的公开定量矩阵、元数据、基序库和版本化 gene→GO、gene→KO 对照。局部 RNA 的证据来源及限制由 `phase04/04C/expression_source_manifest.tsv`、`phase04e/full_rna_alignment_receipts.tsv` 提供。 |
| 方法 | **表达**先固定来源、品系、组装、注释、样本/组织/时间、重复、定量单位、映射版本和多重定位策略。严格座和表达背景均报告唯一、一对多、未映射比例。仅在同研究设计比较，TPM 供展示，差异推断使用带生物重复的原始计数模型并做 FDR。同源偏表达须检查同源拷贝可区分性，跨研究/物种保留条件和归一化限制。**顺式元件**基于同版注释的转录本 5′ 边界，用链方向提取可复现的上游窗口（先比较 1 和 2 kb），标记邻基因截短、contig 边界、重复、GC 和未知 TSS。固定植物 TF 基序模型及校正方式，使用匹配 GC、长度、物种和坐标环境的背景，给出效应和 FDR。**GO/KEGG**锁定版本、证据码与一对多映射，物种内用同版可注释蛋白编码背景，必要时按同源组去相关，记录未注释、背景、命中和所有检验及 BH FDR。基于结构、表达和注释提出可验证功能分化线索。 |
| 预期结果 | 合格数据集范围内的表达分布和调控/注释差异，数据不足时交付兼容性与阻塞报告。 |
| 交付 | `phase05d/public_input_audit.tsv`、`sample_metadata.tsv`、`id_crosswalk.tsv`、`expression_matrix.tsv`、`expression_qc.tsv`、`promoter_intervals.tsv`、`motif_tests.tsv`、`functional_annotation_evidence.tsv`、`enrichment_results.tsv`、`Phase05D_Report.md`。结果表只在相应输入通过时生成。 |
| 验收 | 每个用于推断的样本、组装和注释组合可复核，保留映射覆盖和独立重复。启动子窗口和背景可重建，GO/KEGG 给出每个家族的有效分母及 FDR。低统计功效、无可用背景及无法区分同源读段分别降级。功能语句与来源证据类型一致。 |
| 风险 | 旧版基因模型移位或拆并、材料/组织不匹配、TPM 跨研究不可直接换算、同源拷贝读段歧义、基序重复命中和功能注释循环推断。缺少可靠量化或背景的分支标 BLOCKED。 |
| 低成本预验证 | 查公开元数据与矩阵表头，抽核 10–20 个锁定 ID（含多倍体同源座及普通非 SDR 背景座）；若可取得小表，检查匹配率、单位和重复设计。用十个正反链座验证启动子提取，用一个家族及同版物种背景试做 GO/KO 映射覆盖审计。 |
| 依赖 | 公共元数据预检可并行。正式结构/调控依赖 05B，同源组表达分化依赖 05C 的可靠组。 |

### 公共数据预筛

| 来源 | 当前核对结果与门槛 |
| --- | --- |
| Wheat Expression Browser / expVIP | 下载页提供 RefSeq1.0/1.1 等量化表和元数据，而 Ta 冻结输入为 IWGSC RefSeq v2.1、GCA_018294505.1。按每套数据核查品系与计数版本，使用有来源且可审计的一对一映射通过后才纳入。[下载页](https://www.wheat-expression.com/download) · [Release 63 Ta RefSeq v2](https://jun2026-plants.ensembl.org/Triticum_aestivum_refseqv2/Info/Annotation) |
| 普通小麦籽粒 RNA/Ribo-seq | 公共浏览器标注使用 IWGSC v2.1，覆盖籽粒时期与热胁迫。先核对原始研究材料、可下载的量化层及数据库注释 ID。即使映射通过，推断范围限籽粒研究的样本设计。[v2.1 浏览器](https://wheat.cau.edu.cn/heat_stress_response_wheat_grain_translatome_browser/) · [籽粒发育研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC10226598/) |
| GO、KEGG | Ensembl BioMart 可作为 GO 数据入口，需检查 Release 63 归档数据集是否提供适用映射及证据码。KEGG 首先核查 organism、参考版本、基因 ID 和 KO 来源。参考通路中存在基因或跨物种同源本身不足以构成同版富集输入。[BioMart 说明](https://plants.ensembl.org/info/website/tutorials/biomart_linked_dataset.pdf) · [KEGG GENES](https://www.genome.jp/kegg/genes.html) |

## Phase 05E｜论文图表、写作与补充材料

| 项目 | 执行方案 |
| --- | --- |
| 科学问题 | 哪些家族和谱系差异经得起纳入、版本、分母与缺失数据的复核？ |
| 输入 | 05B–D 通过验收的结果，03C 归档树、04A/04D 对账、04E 专项和 `Claim_Evidence_Matrix.tsv`。 |
| 方法 | 图 1 为物种、家族组成、背景及覆盖；图 2 为树—域—基因结构；图 3 为染色体/亚基因组保留和复制；图 4 为经 QC 的速率与 4A／7A 案例；通过验收的组织表达/调控与注释作为可选后续图。关键版本差异与完整候选目录、失败原因、序列、模型和运行参数列在补充材料。逐句对照结论矩阵，保留预测措辞。 |
| 预期结果 | 以支持的比较、同源群和局部案例形成生物学主线。缺少调控输入时仍可形成范围明确的比较基因组学稿件。 |
| 交付 | `phase05e/manuscript.md`、`figure_index.tsv`、`figure_data/`、`figures/`、`supplement/`、`claim_traceability.tsv`、`Phase05E_Report.md`。 |
| 验收 | 所有图注含材料、样本量、版本、分母及不确定度。每个数值和科学陈述可从清单回溯。摘要中的结论通过敏感性对照，待验证机制、酶活和翻译不提升证据等级。 |
| 风险 | 背景或队列混用、把未检出当缺失、证据图过度简化、从 04E 个案推广到全家族。 |
| 低成本预验证 | 用 316 座组成表、归档 04A/04D 计数和一个 4A／7A 附图先做图版样稿，逐条核对图注证据、颜色和标签，再定完整论文图。 |
| 依赖 | 主稿依赖 05B、05C 的通过部分。05D 可验证内容进入主稿或补充，其 BLOCKED 分支可在结果与限制中注明。 |
