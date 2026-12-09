# Phase 05A 项目状态与证据审计

审计日期 2026-12-10。Phase 05A 状态整合与规划交付为 **COMPLETE**。SDR 科研项目整体为 **PARTIAL**，后续比较分析、定量表达和功能推断尚有缺口。

## 基线与本机资产

- 启动时 `main`、本地 HEAD 和 `git ls-remote origin refs/heads/main` 一致，均为 `9c2d2dbc600382853e8c0a14dda069d0befa5902`。`git log -20` 实际返回 16 次提交，从 `8042bb8` 到 `9c2d2db`。关键基准为 `3b09512`（04A–C）、`59cfe28`（04D）与 `9c2d2db`（含 04E）。启动时只有 `projects/SDR/phase05/` 的五件未跟踪文件。本轮仅在独立的 `phase05a/` 交付，并更新根目录三份说明文件。
- 完整目录枚举使用 `rg --files --hidden --no-ignore -g '!.git/**'`，启动时得到 18,789 个路径，Git 跟踪 1,704 个。检查覆盖 `database/`、`projects/SDR/`、环境、脚本、测试和日志。直接检查本机的 `database/genomes/*/raw/`、Phase 03 运行目录、Phase 04 搜索及 RNA 运行目录。公开仓库与本地大文件的可用性分别判断。
- Phase 01 的 45 件核心压缩文件均在本地，共 17,394,910,098 字节。另有 4 件补充 ncRNA。49 件已重新计算 SHA-256，并与入库清单一致。九种的跨文件 QC 归档均为 `passed`。本轮复用既有 QC，未重跑全库翻译或官方下载校验。05B 直接使用锁定组装和注释。[基因组清单](../../../database/metadata/genome_manifest.tsv) · [跨文件质控](../../../database/metadata/cross_file_consistency.tsv)
- 04A 的 8 份原 hits、04D 的 8 份合并 hits 均存在且与按库回执的 SHA-256 一致。04D 完整校验覆盖 52 个 ignored 条目，含历史 DIAMOND 库、补跑文件和指定转录证据。04E 的三套本地 SRA 与六份 FASTQ 已按转换记录复核 SHA-256。两个全基因组索引已核对大小，索引本身未重算 SHA-256。独立组装片段、PAF 和局部 RNA 比对也在本地归档目录中。[按库回执](../phase04d/01_methods/diamond_cap_by_database.tsv) · [04D 校验清单](../phase04d/sha256_manifest.tsv) · [04E FASTQ 回执](../phase04e/sra_fastq_conversion.tsv)
- 原有 `projects/SDR/phase05/` 包含候选序列审计表、催化残基观察表和蛋白、CDS、cDNA FASTA。逐件校验指纹留在本阶段测试回执。候选表为历史 13 候选工作的一部分，适用范围由表内历史队列、前缀 RNA 及位点证据字段限定。

## Phase 01–05A 状态

| 阶段 | 当前判断 | 交付与剩余边界 |
| --- | --- | --- |
| 01 | COMPLETE | 九种 Release 63 核心文件和跨文件验收均有依据。[报告](../../../reports/Phase01_Genome_Data_Report.md) · [目录](../../../database/metadata/genome_catalog.json) |
| 02 / 02B / 02C | PARTIAL | At、Os 方法基准、参考扩展及留出校准已交付。历史模型缺口和独立覆盖限制仍在。v0.3 的执行快照对后续分析冻结，学术状态仍为暂定。[02](../reports/Phase02_SDR_Reference_Report.md) · [02B](../phase02b/reports/Phase02B_Reference_Expansion_Report.md) · [02C](../phase02c/reports/Phase02C_Handoff.md) |
| 03A / 03A.1 | PARTIAL | Ta 全异构体试跑、困难阴性和注释对账完成，分类与同源解释仍暂定。[03A](../phase03a/Phase03A_Handoff.md) · [03A.1](../phase03a1/Phase03A1_Handoff.md) |
| 03B-1 / 03B-T | PARTIAL | Aet、Tdic、Hv 完成试跑和代表策略对照。代表转录本用于展示或下游分析，正式发现保留所有异构体。[03B-1](../phase03b1/reports/Phase03B1_Handoff.md) · [03B-T](../phase03bt/reports/Phase03BT_Report.md) |
| 03B-2 | 筛查整合 COMPLETE，科研 PARTIAL | 冻结名录、数据集和异构体证据已交付。家族名录为暂定。[报告](../phase03b2/reports/Phase03B2_Report.md) · [数据集清单](../phase03b2/datasets/dataset_manifest.json) |
| 03B-2.1 / 2.2 | PARTIAL | 既有候选参考统一对照完成。2.2 补齐七次缺失搜索，重放 216 座并保留人工队列。归档名录版本继续使用。[2.1](../phase03b21/reports/Phase03B21_Handoff.md) · [2.2 重放](../phase03b22/reports/Phase03B22_Replay_Handoff.md) |
| 03B-2.3 | 裁决交付 COMPLETE，个案 PARTIAL | 独立叠加 22 座与 58 条异构体，19 座暂列 SDR73C，3 座家族未定。[裁决表](../phase03b23/locus_adjudication_overlay.tsv) |
| 03C | PARTIAL | 16 个场景中 15 个已推断，SDR460A 严格树不可估计。核心四家族各有严格和暂定 ML 树及双支持分割。[场景表](../phase03c/scenario_summary.tsv) · [交接](../phase03c/Handoff.md) |
| 04A | PARTIAL | 七种局部共线、正交候选、A/B/D 同源组、复制候选、缺位窗口。拷贝缺失和复制机制仍待厘清。[逐对证据](../phase04/04A/pairwise_evolutionary_evidence.tsv) · [缺位窗口](../phase04/04A/copy_slot_audit.tsv) |
| 04B | PARTIAL | SDR460A 逐座与异构体诊断，严格集仍为空。[逐座表](../phase04/04B/SDR460A_member_audit.tsv) |
| 04C | PARTIAL | SDR73C／SDR7C 边界敏感性及 Aet、Tu 局部剪接。全长与翻译证据未定。[树分割](../phase04/04C/family_separating_splits.tsv) · [异构体](../phase04/04C/disputed_transcript_evidence.tsv) |
| 04D | PARTIAL | 六项计算交付齐备，含 DIAMOND 重放、11 窗口复核、4A／7A、SDR460A 校准、Aet／Tu 双端前缀和历史候选规划。[总报告](../phase04d/Phase04D_Report.md) · [交接](../phase04d/Handoff.md) |
| 04E | PARTIAL | 已复现 04D 校验，推进独立注释、局部转录、局部演化和架构偏差。断点、全长和实际功能未定。[交接](../phase04e/Handoff.md) · [复现审计](../phase04e/Reproducibility_Audit.md) |
| 05A | COMPLETE | 状态、证据、版本方案和后续工作验收已交付。05B 尚未启动，05C–E 受各自输入条件约束。[覆盖矩阵](Analysis_Coverage_Audit.tsv) · [路线图](Phase05_Roadmap.md) |

## SDR 发现与证据层

目录以 `stable_locus_key` 去重并核对冻结布尔字段，共 5,291 座和 17,142 行异构体证据。严格集 316 座是暂定接纳 2,547 座的子集。未解决集另有独立字段，可与暂定接纳重叠。四家族的暂定集为 393 座（145、171、51、26），仅用于比较集敏感性。各物种严格零值表示在当前材料和筛查条件下未纳入该家族，物种级存亡待验证。

| 材料 | 候选 | 暂定接纳 | 严格 | SDR114C | SDR117E | SDR119C | SDR368C |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Ta | 1406 | 726 | 95 | 35 | 39 | 15 | 6 |
| Td | 937 | 447 | 61 | 22 | 30 | 6 | 3 |
| Tdic | 960 | 424 | 29 | 11 | 13 | 5 | 0 |
| Tu | 494 | 237 | 29 | 11 | 12 | 5 | 1 |
| Aet | 522 | 211 | 20 | 7 | 9 | 4 | 0 |
| Hv | 477 | 241 | 41 | 14 | 19 | 5 | 3 |
| Sc | 495 | 261 | 41 | 11 | 20 | 5 | 5 |
| 合计 | 5291 | 2547 | 316 | 111 | 142 | 45 | 18 |

依据为[完整基因座目录](../phase03b2/integration/Triticeae_SDR_gene_catalog.tsv)、[严格集](../phase03b2/datasets/strict_comparison_set.tsv)、[暂定集](../phase03b2/datasets/provisional_accepted_set.tsv)与[异构体证据](../phase03b2/integration/Triticeae_SDR_isoform_evidence.tsv)。

1. **超家族身份**由全异构体域和同源证据、竞争阴性与座级归并判定。
2. **正式家族归属**记录家族阈值、竞争、参考来源及树相容性。局部树和叶节点支持度约束序列归属的可信范围。
3. **蛋白完整性与 CDS 完整性**分别记录内部终止、模糊残基、相位、翻译一致性及部分模型。归档中“表观完整”是基于注释的判断。
4. **异构体证据**分别保留 canonical、代表模型、支持分类的异构体及树模型的原始 ID。本地相同序列可共享搜索结果，归并后仍恢复原始 ID 和异构体记录。
5. **催化功能证据**分为候选保守位点、结构域/已知功能参照及独立直接实验证据。本文的麦族候选表述限序列预测或功能假设，保留底物与活性未知。

四核心严格树的双高支持分割数按家族为 67、99、26、6，分别来自 111、142、45、18 座及外部锚点。SH-aLRT ≥80 且 UFBoot ≥95。SDR114C 有排除长锚点、限制核心列的敏感性树。归档树无根，适于比较分支相容性，祖先事件与定年需另给证据。[场景](../phase03c/scenario_summary.tsv) · [SDR114C](../phase03c/SDR114C/Report.md)

## Phase 04A 与 04D 独立版本

补跑单位是 **查询×数据库**。八库原搜索达到返回上限 19,847 次，19,586 次增加命中。七邻域库上限 40，焦点库上限 100（515 个查询、450 饱和、449 新增）。04D 沿用 DIAMOND 2.2.9、数据库、`--sensitive --evalue 1e-8 --max-hsps 1`，仅对饱和队列设 `--max-target-seqs 0`。保留未饱和原行。汇总有 7,916,517 条增加、6 条原命中未复现、15 处共有 HSP 字段变化。启发式召回及未达上限查询仍有限制。[逐查询](../phase04d/01_methods/diamond_saturated_queries.tsv) · [八库参数和哈希](../phase04d/01_methods/diamond_cap_by_database.tsv)

| 家族 | 双侧共线 04A → 04D | 严格正交候选 04A → 04D | 暂定正交候选 04A → 04D |
| --- | ---: | ---: | ---: |
| SDR114C | 1605 → 1611 | 93 → 93 | 150 → 150 |
| SDR117E | 509 → 531 | 160 → 157 | 209 → 205 |
| SDR119C | 246 → 246 | 79 → 79 | 108 → 108 |
| SDR368C | 99 → 99 | 21 → 21 | 70 → 70 |
| 四核心合计 | 2459 → 2487 | 353 → 350 | 537 → 533 |

- 双侧共线表按家族与座对，逐对进化表另加 cohort。复核确认全表分别新增 28/55 行、更新 84/201 行，均无删键。独立 SDR460A 共线 421 对保持一致。正交候选下降集中于 SDR117E，3 条严格、4 条暂定记录的标签改为 `collinear_multicopy_review`，对应 4 个唯一跨物种座对。三条共有的严格/暂定变化涉及 Td `TRITD4Bv1G002020` 与三个 Ta 座，暂定额外一条为 Ta `TraesCS4B03G0019500` 与 Tdic `TRIDC4AG046530`。
- 两项 SDR117E 正交组证据字段更新，正交组成员表的 936 行保持一致。A/B/D 分组 140 行完全一致，A/B/D 配对证据表从 360 增至 369 行，其中严格 SDR117E 新增 4 行，暂定 SDR117E 4 行，暂定 SDR114C 1 行。复制候选表新加 8 条 SDR117E 近端记录（4 严格、4 暂定），另有 27 条字段更新，串联与片段候选计数沿用。
- **论文配对主分析采用 04D 重放层**，理由是可追溯地降低截断并显式保留多拷贝竞争。用同一冻结名录并行汇总 **04A 敏感性分析**，逐家族报告方向、效应和可用分母，标明版本敏感的 SDR117E 配对。主分析的缺位窗口仍引用 04A，因 04D 重放无更新后的全量投影表。04D/04E 的 G 位点结论按独立叠加引用。

依据为[历史共线](../phase04/04A/seven_species_collinearity.tsv)、[重放共线](../phase04d/01_methods/replayed/seven_species_collinearity.tsv)、[重放关系](../phase04d/01_methods/replayed/pairwise_evolutionary_evidence.tsv)和[逐键变化](../phase04d/01_methods/changed_records.tsv)。

## 专项证据与未解问题

| 专项 | 已证实的观测、计算支持和暂定解释 | 未知及论文处理 |
| --- | --- | --- |
| G05，Td 6B / SDR117E 候选 | v1 原窗口缺基因记录。独立同品系 Svevo Rel.2.0 有正式 HC 注释 `TrturSVE6B02G01693660.1`，支持 v1 版本漏注释的解释。新版 521 aa 与基因组可重建的 M01 504 aa 共享六个连接，第一编码外显子不同。 | 已比对同材料库无合格连接，两个模型的实际表达与翻译未知。基因组上可重建的 ORF 和新版模型分开描述。 |
| G04，Td 4A / SDR119C 候选 | v1 原窗口缺基因记录。独立 Rel.2.0 的 HC `TrturSVE4A02G01075820.1` 支持该座并保留 57 bp 区段，预测 389 aa。M02 为计算 AT–AG 剪接（370 aa）。小穗共享 GT–AG 有 2 个配对读名支持、去重后 1 个比对模式、MAPQ 中位 60。 | AT–AG 或完整保留区段各无合格特异片段。全长、剪接选择、翻译未知。 |
| G07，Tdic 3A / SDR114C 候选 | 两负链计算模型共享前两连接。Zavitan 叶片 2 个读对支持第二个共享 GT–AG，另 2 个支持 M02 特有末端连续区，均未与共享剪接定相。M01 末端也有局部连续读段，GC–AT 特异连接未获支持。 | 321 aa M02 为优先复核模型，316 aa M01 保留。暂无新版同品系直接投影和全长分子，无法判定两型共存或翻译。 |
| SDR117E 4A／7A | Ta、Td、Tdic 各有两座，Svevo Rel.2.0 同时确认两处位置。Ta/Td 两个同号分支的归档支持为 99.6/100 与 99.8/100。Tdic 4A 是新增对应座，冻结资格沿用历史。±50 基因窗口内同材料两座共序链为 38、24、22。Tu 7、Aet 7D、Hv 7H、Sc 4R 的主要对应邻域及独立组装端点支持 7 系来源信号。最简解释支持 AABB 阶段已共存。 | 114 个锚点切换候选中 14 个为主要 4 系／7 系比较，11 个重点切换的两端能投到新版 Chr4A，部分端点收敛约 655.906 Mb。跨界分子、互惠 7B、供体及方向未知。祖先片段复制、复合重排/交换与较早双拷贝保留是待区分模型。 |
| SDR460A | 122 座暂定、严格 0。105 个高证据候选全过 B32 与 PF05368，122 条焦点序列均不过 core/FAR。功能已知参考中 6/6 被该必要门槛排除，含 4 个与项目参考簇隔离的 LAR/PLR/PCBER 阳性。加入 3 个 NmrA 困难阴性后，仅 PF05368 会全部误报。 | 这是本面板上的架构假阴性。麦族真实阳性率、底物和酶活未知。独立 IFR/禾本科 PIP 和植物非 PIP NmrA 对照仍不足，探索阈值继续作为历史诊断。 |
| SDR73C／SDR7C | 04C 扩展参考及去共享簇／短参考两树中，29/29 候选蛋白位于 SDR73C 侧（100/100）。归档仍有 19 座暂定、3 座未定。Aet .4 和 Tu .T01 的局部连接获双端前缀支持。 | LPOR/TIC32 功能、外推家族边界、两争议座完整异构体及翻译待定。该队列与核心严格统计独立。 |

证据以[基因组与 RNA 逐模型](../phase04e/candidate_transcript_evidence.tsv)、[新版独立 GFF](../phase04e/candidate_independent_assembly_GFF.tsv)、[逐库剪接](../phase04e/rna_junction_by_run.tsv)、[特异连续 reads](../phase04e/model_specific_contiguous_evidence.tsv)、[断点端点](../phase04e/SDR117E_Breakpoint_Evidence.tsv)、[架构矩阵](../phase04e/architecture_confusion_matrix.tsv)及[边界复评](../phase04/04C/boundary_candidate_reassessment.tsv)为主。

Phase 04A 的 25 条疑似缺注释投影来自 11 个原坐标窗口，04D 合并为 7 区、重建 10 条输出模型。带投影偏差、组装不确定碱基、重复、竞争命中或无唯一窗口的情况均保留原状态。04E 是候选定向验证，完整库先以 19 nt 种子筛读对再进行全基因组比对，其证据层级与全家族组织表达矩阵不同。[区域决策](../phase04d/02_annotation/region_decisions.tsv) · [全库计数与比对](../phase04e/full_rna_alignment_receipts.tsv)

## 复核结果

基础回归 19 项、03B-2.3／03C 回归 8 项、04A–C 回归 10 项、04D 本地证据测试 10 项均通过。04A–C 清单 120 项、04D 本地清单 213 项、04E 清单 89 项通过重算。03B-2.3 和 03C 的只读校验分别覆盖 22 和 471 个输出，命令还检查其登记输入。Phase 03B-2 的数据集、序列集合、目录、异构体和冻结快照另逐项核验。

04E 只读发现运行 7 项测试，6 通过、1 失败。失败断言固定 HEAD 为 04D 提交 `59cfe28`，当前提交为其后继 `9c2d2db`。独立 Git 检查确认 04A–C 历史树不变，04D 在这两个提交间仅有 04E 已登记的五处复现补丁/清单变化。旧断言保持原样，失败如实登记。早期 03B-2 清单同时记录了当时的根目录说明文件，校验历史科学产物时应区分旧文档摘要与当前说明。完整命令和预存文件指纹见[本轮校验回执](Phase05A_Validation.md)。
