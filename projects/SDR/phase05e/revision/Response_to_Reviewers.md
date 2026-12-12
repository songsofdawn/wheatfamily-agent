# Phase 05E-3B 逐条审稿回复

感谢四个审查视角指出比较范围与解释问题。本回复针对内部模拟评审。L 指新版 Markdown 的 1 基行号。所有修订均保留历史统计来源。通过限定处理的条目只消除了对应文字或解释风险。原科学问题是否可判定另列。

## G01 · R1 · P1

**原意见**　物理 4A 上的第七群区段可能携带重排后保留的异源同源拷贝，按染色体号列入同谱系片段候选不足以确定旁系关系。

**回复**　逐边保留 P1995、P2652 原标签，改为两条跨染色体未定关系。并列 125 边涉及 121 座与 123 局部边涉及 117 座，54 条合格局部边仍在 31 簇中。

**修订位置**　L41,104,129,141,179–183,296

**证据与操作**　逐边重计。[edge_interpretation.tsv](supplement/revision/edge_interpretation.tsv) · [edge_counts.tsv](supplement/revision/edge_counts.tsv) · [tables.py](scripts/tables.py)

**现有边界**　材料内比值不解决旁系身份或祖源。

**验收**　已明确限制并降级。通过。

## G02 · R1 · P1

**原意见**　Ta–Td 同号支持率标题混淆排他二叶分割和含四叶的 7A 分割。

**回复**　按完整树分别给 L014/L055 和 L026/L064/L091/L080。诱导四元关系单独表述。七场景 SH 为 99.5–100 和 98.2–99.9，UF 均 100。

**修订位置**　L35,53,133,300；图4A、S2B、S4

**证据与操作**　重读树叶和情景表。[leaf_key.tsv](supplement/revision/leaf_key.tsv) · [splits.tsv](supplement/revision/splits.tsv) · [tables.py](scripts/tables.py)

**现有边界**　无根树不能定方向，7A 无排他两叶支持。

**验收**　已修订解决。通过。

## G03 · R1 · P1

**原意见**　未解释为何只选四家族，身份门槛、家族模型校准与架构选择效应未充分区分。

**回复**　补入五家族到四家族的实际资格筛选及三批材料出处。460A 暂定 122、严格 0。B10/B12/B13/B27 的开发目标簇为 11/2/4/3。通用核心域或 FAR 双域是纳入条件之一。

**修订位置**　L25–29,92,167

**证据与操作**　重计目录。[family_entry.tsv](supplement/revision/family_entry.tsv) · [family_calibration.tsv](supplement/revision/family_calibration.tsv) · [tables.py](scripts/tables.py)

**现有边界**　117E 校准不足，严格集架构受选择影响，不能推及全超家族。

**验收**　已明确限制并降级。通过。

## G04 · R1 · P2

**原意见**　同版分母不能消除注释恢复率差异，未直接给出各材料严格纳入比例。

**回复**　按七材料列严格与核心分母。Tdic 29/65 对 Sc 41/41，36 个增量来自 Tdic，保留排除条件可重叠的说明。

**修订位置**　L73–90,167；图1、S1

**证据与操作**　沿用复核汇总。[cohort.tsv](supplement/revision/cohort.tsv) · [tables.py](scripts/tables.py)

**现有边界**　每材料一套主参考，检出率不同不能当物种缺失率。

**验收**　已修订解决。通过。

## G05 · R1 · P2

**原意见**　历史配对模型与速率 E 模型在 Td 7A 不同，历史配对与新速率不宜写成同一转录本证据。

**回复**　区分 Td 7A 历史配对和树 .1 与 E 结构和主速率 .8。共有 478 密码子中第 32 位 GTG/GTC 不同，原比较 dS 两者均小于 0.01。

**修订位置**　L49,133,141,300

**证据与操作**　核对模型联接。[edge_interpretation.tsv](supplement/revision/edge_interpretation.tsv) · [leaf_key.tsv](supplement/revision/leaf_key.tsv) · [09_focal_Td7A_common_codon_audit.tsv](supplement/S6/09_focal_Td7A_common_codon_audit.tsv) · [tables.py](scripts/tables.py)

**现有边界**　不定年，未声称全面重判同源图。

**验收**　已修订解决。通过。

## G06 · R1 · P2

**原意见**　主图及表包难以直接追到 Rel.2.0 两个官方模型，并未呈现窗口依赖性。

**回复**　给出两个新版官方 ID、34 和 22 个侧翼锚，Tdic 固定物理窗为 0/4。14 行中 11 行双端可投影，9 行只对应三个近邻坐标，独立 G 模型另列。

**修订位置**　L135–139；图4C、S6

**证据与操作**　原表交叉核对。[Independent_Locus_Models.tsv](supplement/revision/Independent_Locus_Models.tsv) · [Independent_Flank_Summary.tsv](supplement/revision/Independent_Flank_Summary.tsv) · [Breakpoint_Evidence.tsv](supplement/revision/Breakpoint_Evidence.tsv) · [anchors.tsv](supplement/revision/anchors.tsv) · [tables.py](scripts/tables.py) · [recheck.py](../review/scripts/recheck.py)

**现有边界**　Svevo 两版属于同一品种，未直接跨接断点。

**验收**　已修订解决。通过。

## G07 · R1 · P2

**原意见**　SDR114C 最高原始计数列举遗漏两个并列材料。

**回复**　补列 Td 2A 及 Hv 2H，五项并列九座，逐项给对应编码分母。

**修订位置**　L102；图3A

**证据与操作**　筛选并列项。[chromosome_peaks.tsv](supplement/revision/chromosome_peaks.tsv) · [tables.py](scripts/tables.py)

**现有边界**　仅为计数集中。

**验收**　已修订解决。通过。

## G08 · R1 · P2

**原意见**　双域出现与双域达到覆盖阈值的措辞不一致。

**回复**　区分 157 个双域 GA 命中与 156 个双域通过覆盖门。列出 TRITD3Av1G001870.1 的 PF07993 覆盖 49.225%。

**修订位置**　L25,92

**证据与操作**　重计双域。[dual_domains.tsv](supplement/revision/dual_domains.tsv) · [domain_exception.tsv](supplement/revision/domain_exception.tsv) · [tables.py](scripts/tables.py)

**现有边界**　边界模型保持原分类。

**验收**　已修订解决。通过。

## S01 · R2 · P1

**原意见**　179 是经核验的槽位检测次数，不能直接当作不同拷贝总数。

**回复**　拆分 179 次检测与 176 座，严格 143/143、暂定独有 36/33。附 3 个目标的 6 条复用记录。

**修订位置**　L41–43,112,296；图3B

**证据与操作**　按目标 ID 去重。[slots.tsv](supplement/revision/slots.tsv) · [repeated_targets.tsv](supplement/revision/repeated_targets.tsv) · [tables.py](scripts/tables.py) · [recheck.py](../review/scripts/recheck.py)

**现有边界**　未检出没有转换为缺失。

**验收**　已修订解决。通过。

## S02 · R2 · P1

**原意见**　七个降级候选跨嵌套队列重复，双侧总数未明确为核心暂定口径。

**回复**　核心双侧 2459→2487，严格 1426→1445。三条严格降级包含于四条核心降级，列四个不同对和七条队列记录。

**修订位置**　L39,43,108；图S6B

**证据与操作**　跨队列重计。[downgraded.tsv](supplement/revision/downgraded.tsv) · [tables.py](scripts/tables.py)

**现有边界**　搜索对竞争者敏感。

**验收**　已修订解决。通过。

## S03 · R2 · P2

**原意见**　完整组和三边三元组已分开，但未量化交集及五个跨组例外。

**回复**　列明 10/12 和 10/15 两个交集比例的分母。图中十行加星，交集共享峰 6/10，全体 8/15。

**修订位置**　L43,110,149；图S8

**证据与操作**　沿用逐座交集。[triad_crosswalk.tsv](supplement/revision/triad_crosswalk.tsv) · [tables.py](scripts/tables.py) · [recheck.py](../review/scripts/recheck.py)

**现有边界**　五组三元组各跨三个严格组。

**验收**　已修订解决。通过。

## S04 · R2 · P1

**原意见**　两类比较的选择方向不对称，复制边的高 dS 淘汰规模未展示，少数组重采样区间容易被当作家族检验。

**回复**　并列 394/380/336/288 与 125/117/112/56，19 个保留组，58 个高 dS 标记按 52/5/1 分解。逐组剔除范围独立于重采样区间。

**修订位置**　L47–53,116–129,175；表2、图S5

**证据与操作**　重计筛选并引用剔除诊断。[rates.tsv](supplement/revision/rates.tsv) · [rate_flow.tsv](supplement/revision/rate_flow.tsv) · [edge_counts.tsv](supplement/revision/edge_counts.tsv) · [tables.py](scripts/tables.py) · [recheck.py](../review/scripts/recheck.py)

**现有边界**　保留组少，未进行家族间显著性检验。

**验收**　已修订解决。通过。

## S05 · R2 · P2

**原意见**　95 个互认 ID 中 6 个保留提供方模型冲突标记，未解释最终采用理由。

**回复**　逐项列三例方向差、三例未定位命名差和译本证据。剔除后 117E 广度 2 变 3，穗峰 21/37 变 18/32。

**修订位置**　L57,67,145–149,187

**证据与操作**　复核冲突记录与敏感性。[conflicts.tsv](supplement/revision/conflicts.tsv) · [atlas_sensitivity.tsv](supplement/revision/atlas_sensitivity.tsv) · [tables.py](scripts/tables.py) · [recheck.py](../review/scripts/recheck.py)

**现有边界**　不能从均值和提供方 SD 还原独立重复检验。

**验收**　已修订解决。通过。

## S06 · R2 · P1

**原意见**　命中被称为 positions，多个矩阵或链可覆盖同一区间。

**回复**　改为模型、链及位置命中。按座和两端去重，2 kb 为 8247/6044，1 kb 为 4489/3445。标明 1610 个分检验族。

**修订位置**　L59,67,151,191；图S9

**证据与操作**　重计保留区间。[motifs.tsv](supplement/revision/motifs.tsv) · [intervals_2000.tsv](supplement/revision/intervals_2000.tsv) · [intervals_1000.tsv](supplement/revision/intervals_1000.tsv) · [tables.py](scripts/tables.py)

**现有边界**　重叠区间仍相关，不能证明调控。

**验收**　已修订解决。通过。

## S07 · R2 · P1

**原意见**　Ta 合并 GO BP 的全部 39 个有效座均为 117E，MF 焦点术语同样由该家族贡献。

**回复**　区分研究和背景有效集。117E 占 BP 39/39、MF 39/95、CC 0/21。按基因去重解释 IBA、IEA，另列 51 个通路座。

**修订位置**　L63,155–157,191；图S10

**证据与操作**　按家族复核有效集。[Ta_GO.tsv](supplement/revision/Ta_GO.tsv) · [GO_tails.tsv](supplement/revision/GO_tails.tsv) · [KEGG_tails.tsv](supplement/revision/KEGG_tails.tsv) · [tables.py](scripts/tables.py) · [recheck.py](../review/scripts/recheck.py)

**现有边界**　分类与注释依赖相似证据。

**验收**　已明确限制并降级。通过。

## S08 · R2 · P1

**原意见**　数据基线缺少含完整图文的版本定位，输入清单存在换行依赖，旧脚本还断言目录外工作区必须干净。

**回复**　标注三个提交层级与本地修订版。两份独立检出各验证 842 项，二进制 191 项按原字节。文本和 PDF 各两次改动均拒绝，恢复后通过。

**修订位置**　L199–203；发布指纹、验证报告

**证据与操作**　工程实测。[release_test.py](scripts/release_test.py) · [release_test.tsv](qa/release_test.tsv) · [release_fingerprints.tsv](release_fingerprints.tsv)

**现有边界**　验证范围为清单，外部原始数据仍须另取。

**验收**　已修订解决。通过。

## S09 · R2 · P2

**原意见**　SDR114C 边数受到少数高连接邻域影响，正文未给集中程度。

**回复**　114C 为 55/111 座，Tu 2、Sc 2R、Ta 2A 三簇占 15、10、10 边，共 35/79。

**修订位置**　L104,173；图3C

**证据与操作**　复核局部簇。[edge_interpretation.tsv](supplement/revision/edge_interpretation.tsv) · [06_duplication_cluster_summary.tsv](supplement/S4/06_duplication_cluster_summary.tsv) · [tables.py](scripts/tables.py)

**现有边界**　聚集关系不能确定事件数。

**验收**　已修订解决。通过。

## N01 · R3 · P1

**原意见**　缺乏植物 SDR 盘点、小麦 41 FAR 预印本、节节麦和 4AL 已有 FAR 定位比较。

**回复**　补旧调查和 TaFAR1。对比 Ta 41 与 39/41、Aet 10 与 9/11。检索补充入口后以当前座为行，全部旧表字段保留未知，撤除任何新增成员推断。

**修订位置**　L13–19,67,169；文献22–25

**证据与操作**　定向查新和当前队列核对。[Ta117E.tsv](supplement/revision/Ta117E.tsv) · [README.md](references/README.md) · [shi_access.tsv](references/shi_access.tsv) · [search_log.json](references/search_log.json) · [search.py](scripts/search.py)

**现有边界**　未取得旧表，跨版、全同、近似各层映射均 unresolved。

**验收**　已明确限制并降级。通过，旧表映射未决。

## N02 · R3 · P1

**原意见**　未辨明已有区间与本稿投影的实质重合，未纳入较新染色体证据。

**回复**　标注 [6,29–32] 的历史先例。两锚相同，左锚起点差 90 bp。焦点距右锚 9880673 bp。按组装分开，讨论易位保留。

**修订位置**　L17,137–139,179–183；图4D、S6D

**证据与操作**　对读文献及坐标表。[published_interval.tsv](supplement/revision/published_interval.tsv) · [Breakpoint_Evidence.tsv](supplement/revision/Breakpoint_Evidence.tsv) · [added.tsv](references/added.tsv) · [tables.py](scripts/tables.py)

**现有边界**　已知交换不能裁定特定基因供体、路径及事件次数。

**验收**　已明确限制并降级。通过。

## N03 · R3 · P2

**原意见**　TaFAR2 三个近最佳座中的两个恰为焦点，正文未说明，三种构建体选取也未定位于更广文献。

**回复**　给三个版本化 ENA 链接。TaFAR4 唯一全同，TaFAR2/3 只有近似匹配。两个焦点均全覆盖匹配 TaFAR2，一致度 95.951% 与 95.344%。

**修订位置**　L15,65,159–161,189；文献8、21、24–28

**证据与操作**　引用已核对翻译与匹配。[FAR_peptides.tsv](supplement/revision/FAR_peptides.tsv) · [bibliography.md](references/bibliography.md) · [tables.py](scripts/tables.py) · [far_check.py](../review/scripts/far_check.py) · [context_checks.py](../review/scripts/context_checks.py)

**现有边界**　异源构建体产物不外推至其他座。

**验收**　已修订解决。通过。

## W01 · R4 · P1

**原意见**　图注以确定语气断言过去共存，图中缺少支持推断的四倍体与组装对应链。

**回复**　重构为叶集、模型、材料和已发表坐标四面板。概括为与四倍体谱系共存相容，未画供体箭头。

**修订位置**　L7,131–141,179–183,195,300；图4

**证据与操作**　图件重组。[Figure_4.pdf](figures/main/Figure_4.pdf) · [leaf_key.tsv](supplement/revision/leaf_key.tsv) · [anchors.tsv](supplement/revision/anchors.tsv) · [published_interval.tsv](supplement/revision/published_interval.tsv) · [figures.py](scripts/figures.py)

**现有边界**　现生材料不是祖先样本。

**验收**　已明确限制并降级。通过。

## W02 · R4 · P2

**原意见**　题目宽泛，摘要和结果数字拥挤，内部阶段简称代替问题导向叙述。

**回复**　重构问题、比较性结果标题和讨论。项目批次号集中于方法，表达缺口按实际可观察范围表述。

**修订位置**　L1–19,69–195

**证据与操作**　写作与组版。[manuscript_revised.md](manuscript/manuscript_revised.md) · [pages_overview.jpg](qa/pages_overview.jpg) · [manuscript.py](scripts/manuscript.py)

**现有边界**　作者声明等需确认。

**验收**　已修订解决。通过。

## W03 · R4 · P2

**原意见**　图注未交代 GO 展示子集的挑选规则，读者可能当成按 q 排名前六。

**回复**　说明先取显著项源序前三与关注集并集，按 q 排序取六。GO:0102965 按 q 第三但未入展示，另列完整显著项索引。

**修订位置**　L155–157；图S10B–C及图注

**证据与操作**　复核展示集合。[GO_selection.tsv](supplement/revision/GO_selection.tsv) · [figure_legends_final.md](figure_legends_final.md) · [tables.py](scripts/tables.py)

**现有边界**　保留旧选项，不代表 q 前六。

**验收**　已修订解决。通过。

## W04 · R4 · P3

**原意见**　紧邻定位点与大树叶标签在单栏或缩略图中难读。

**回复**　保留通栏和矢量大图。按原树核正 0 基次序到 1 基行号，着色标出 51–52、55–58，附逐叶表与灰度样张。

**修订位置**　图1–3、S2B、S7；图4A

**证据与操作**　图件定位复测。[leaf_key.tsv](supplement/revision/leaf_key.tsv) · [gray.jpg](qa/gray.jpg) · [tree_detail.jpg](qa/tree_detail.jpg) · [figures.py](scripts/figures.py)

**现有边界**　密集内容须查大图，未模拟特定期刊印刷。

**验收**　已修订解决。通过。

## W05 · R4 · P3

**原意见**　符号和内部场景代码跨图检索负担较大。

**回复**　补 E/R/T、A1/A3/A4、Zadoks、SD、灰格及重叠提示。未改合格图形的数值编码。

**修订位置**　L304；图S2–S4、S7–S9图注

**证据与操作**　图例修订。[figure_legends_final.md](figure_legends_final.md) · [README.md](supplement/README.md) · [manuscript.py](scripts/manuscript.py)

**现有边界**　精确读数查表。

**验收**　已修订解决。通过。
