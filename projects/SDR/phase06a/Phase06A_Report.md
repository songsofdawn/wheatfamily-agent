# Phase 06A 前置审计报告

2026-12-13 · WheatFamily-Agent · 工作基线 2f4c6daa80ffa38f563f10aec3454b6d172029c1

**交付 COMPLETE（限 06A 的审计及最小尝试），科学解析 PARTIAL。** 有限试验已能解释一部分表观缺失，同时收窄了 chromosome 4A 的原创性范围。未改英文稿、历史结果和冻结集合，未执行后续阶段。建议先审查 06C。

## 证据与决策

|任务|本轮结论|复核入口|
|---|---|---|
|A1|R01–R14 分开记录必改、待检验、增强及验收条件|[评审矩阵](Reviewer_Issue_Matrix.tsv)|
|A2|Dvorak S1 已标出焦点 .5 属 block 7。焦点在断点外。区块精确远端未解|[原文与坐标](Chromosome_Ancestry_Audit.md) · [查新](Novelty_Audit.md)|
|A3|Shi 图名 41/41、可归属序列 0/41，跨版 BLOCKED。独立 Ta 8 条和 Aet 10 条已映射|[旧研究核查](Prior_FAR_Novelty_Audit.md) · [分类](prior_FAR_mapping_summary.tsv)|
|A4|一套 B 近缘蛋白组已实际搜索，双向存在竞争|[头信息](pilot/spel_metadata.tsv) · [反向](pilot/spel_reverse.tsv)|
|A5|29 个资源条目，含本地、同材料多版及集合内逐材料，不按独立样本计|[来源](Reference_Resource_Manifest.tsv) · [原始文献](literature/evidence.tsv)|
|A6|122 座共同受架构门槛影响。B12 外部序列有报告分，独立校准不足|[选择与模型](Family_Selection_and_Model_Audit.md)|
|A7|38 座检查，六座可构建候选翻译，仍须独立验证|[逐座](Annotation_Recovery_Pilot.tsv) · [ORF](pilot/ORF_check.tsv)|
|A8|第 2 群 78/110 可定位座。简单条件置换见偏离，不能计复制事件|[设计与结果](SDR114C_Cluster_Analysis_Design.md)|
|A9|Ta 两焦点有精确特异窗口，实际读段误分及重复未验证|[表达](Expression_Mappability_Feasibility.md)|
|A10|06C、06D 支持有限继续，06B 仅探索|[假说](Scientific_Question_and_Hypothesis_Matrix.tsv) · [门禁](Phase06_Research_Plan.md)|

## 如何解释 4A

04D 对 19,847 条达到上限的查询×库重放，19,586 条新增命中，保留启发式漏检风险。04E 邻域和 05E 侧翼资料允许讨论四倍体中两位置共存。单个基因的 B 来源仍缺充分区分。04D 历史两条跨染色体关系继续保持未定，不回写为复制或同源保留。原稿讨论第 181 行需要修正。

对 GWHBFXR00000000.1 的 37,567 条蛋白，以 Ta、Td、Tdic 各两条冻结证据蛋白查询，保存 E≤10⁻⁵ 的[所有返回 HSP](pilot/spel_hits.tsv)。六条首位均为 GWHPBFXR031035.1（Chr07 正链 52,299,724–52,303,068，494 aa），另有 GWHPBFXR034249.1 等竞争。Ta 4A、7A 全覆盖，一致性 94.939%、94.737%。Tdic 4A 命中分段。首位反查 Ta 时 7D、4A、7A 分别为 985、983、981 bits。两个待解释位置都与同一个近缘候选相似，轻微排序差不排除古复制、转换、差异保留或误配。近缘对象不能代表已知供体。

## 模型异常与可恢复性

Zavitan 核心暂定 65、严格 29，差集 36 包含其 4 个 SDR368C。再并 AL8/78 的 2 个，按组装及原始 ID 去重得 38，构成为 114C 15、117E 13、119C 4、368C 6。取原始基因两侧各 5 kb，从 GFF3 链方向重拼冻结证据 CDS，38/38 与官方 CDS 相同。标准逐密码子翻译去末端星号有 36/38 与官方蛋白全同，TRIDC1AG001350、TRIDC2BG056490 仅 TTG、CTG 首位 L 对 M 不同。基因跨度有 N 的 6 项保守标 ASSEMBLY_UNCERTAIN，未判定缺口是否因果。5 项标 ANNOTATION_INCOMPLETE，27 项 UNRESOLVED。该标签限定在证据模型和本次检验层级。

同族严格 Ta 参考须有 04D 双侧共线，先取同染色体标签再按蛋白 bits，33/38 得到比较对象。保留所有查询对窗口的 [TBLASTN](pilot/genomic.tsv)，同链 HSP 的查询覆盖并集仅反映可比序列。六个 SDR368C 逐一有同位比较。对第 2 群按 Ta 三段长度和 HSP 查询起点推算边界，检查 GT–AG、相位和翻译。第 5 群用完整端到端 HSP 加下一终止密码子。所有候选来自本地窗口，未以 Ta 序列填充。六条 ATG 起始、TAA 结束、无内部终止或非整框，均无同座官方全同蛋白。与参照全局一致性约 95.93%–100%。2A 旧模型已有 163 aa 独立起止，候选为 284 aa，不能排除异构体。另五个旧模型首密码子非 ATG，替代起点可以解释完整性过滤。不能排除非典型起始，不能凭参考引导推断表达、活性或正式严格纳入。

新取 Yi 2026 数据的三份 ZIP 已按 Zenodo MD5 验证。36 座均可查到 Liftoff 投影，保留重复行，按重叠同链连接新版 GTF 得 87 条模型记录。独立发布的蛋白含内部点符号，仅用 X 做检索，未据此推断移码。2A 新模型 TRIDC2AG00000004112.1 长 285，内部有 4 个异常标记，不能凭长度确认恢复。注释投影沿用旧证据。未下载整套新 DNA，也未验收重复级转录。仍须独立跨外显子与相位检查。

## 继承边界

05C 历史 B 批 125→117 可估→112 过比对→56 合格，其中 58 触发高 dS 标记，过滤项可重叠。54 条合格局部边分布在 31 簇，另两条未定边合格并不说明祖源。05D 注释传播、启动子命中、均值 TPM 及非等价材料均保持原限制。历史交接、论文三格式及补件核对见 [历史记录](validation/documents.tsv)。失败和复算见 [验收](Validation_Report.md)。
