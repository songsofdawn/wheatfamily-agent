# 科学修订记录

旧行号以组版稿为准，新行号见 manuscript/manuscript_revised.md。原树表 y_order 从零开始，05E-3A 审查所用的 50–51、54–57 属于零基次序，图中应使用 51–52、55–58。此处更正的是展示定位，未改变分割。

### G01　L36,91,104,110,146,158；图4B–C → L41,104,129,141,179–183,296

逐边保留 P1995、P2652 原标签，改为两条跨染色体未定关系。并列 125 边涉及 121 座与 123 局部边涉及 117 座，54 条合格局部边仍在 31 簇中。

依据见 supplement/revision/edge_interpretation.tsv、supplement/revision/edge_counts.tsv、scripts/tables.py。

### G02　L81,110；图4C、S2B、S4A → L35,53,133,300；图4A、S2B、S4

按完整树分别给 L014/L055 和 L026/L064/L091/L080。诱导四元关系单独表述。七场景 SH 为 99.5–100 和 98.2–99.9，UF 均 100。

依据见 supplement/revision/leaf_key.tsv、supplement/revision/splits.tsv、scripts/tables.py。

### G03　L18,24,62,79,134；表S1 → L25–29,92,167

补入五家族到四家族的实际资格筛选及三批材料出处。460A 暂定 122、严格 0。B10/B12/B13/B27 的开发目标簇为 11/2/4/3。通用核心域或 FAR 双域是纳入条件之一。

依据见 supplement/revision/family_entry.tsv、supplement/revision/family_calibration.tsv、scripts/tables.py。

### G04　L62,136；图1、S1 → L73–90,167；图1、S1

按七材料列严格与核心分母。Tdic 29/65 对 Sc 41/41，36 个增量来自 Tdic，保留排除条件可重叠的说明。

依据见 supplement/revision/cohort.tsv、scripts/tables.py。

### G05　L34,40,81,110,112；图4B → L49,133,141,300

区分 Td 7A 历史配对和树 .1 与 E 结构和主速率 .8。共有 478 密码子中第 32 位 GTG/GTC 不同，原比较 dS 两者均小于 0.01。

依据见 supplement/revision/edge_interpretation.tsv、supplement/revision/leaf_key.tsv、supplement/S6/09_focal_Td7A_common_codon_audit.tsv、scripts/tables.py。

### G06　L44,110；图S6C–E、表S6 → L135–139；图4C、S6

给出两个新版官方 ID、34 和 22 个侧翼锚，Tdic 固定物理窗为 0/4。14 行中 11 行双端可投影，9 行只对应三个近邻坐标，独立 G 模型另列。

依据见 supplement/revision/Independent_Locus_Models.tsv、supplement/revision/Independent_Flank_Summary.tsv、supplement/revision/Breakpoint_Evidence.tsv、supplement/revision/anchors.tsv、scripts/tables.py、../review/scripts/recheck.py。

### G07　L85；图3A、表S2 → L102；图3A

补列 Td 2A 及 Hv 2H，五项并列九座，逐项给对应编码分母。

依据见 supplement/revision/chromosome_peaks.tsv、scripts/tables.py。

### G08　L24,79；表S2 → L25,92

区分 157 个双域 GA 命中与 156 个双域通过覆盖门。列出 TRITD3Av1G001870.1 的 PF07993 覆盖 49.225%。

依据见 supplement/revision/dual_domains.tsv、supplement/revision/domain_exception.tsv、scripts/tables.py。

### S01　L36,87；图3B、表S4 → L41–43,112,296；图3B

拆分 179 次检测与 176 座，严格 143/143、暂定独有 36/33。附 3 个目标的 6 条复用记录。

依据见 supplement/revision/slots.tsv、supplement/revision/repeated_targets.tsv、scripts/tables.py、../review/scripts/recheck.py。

### S02　L85；表S3、图S6B → L39,43,108；图S6B

核心双侧 2459→2487，严格 1426→1445。三条严格降级包含于四条核心降级，列四个不同对和七条队列记录。

依据见 supplement/revision/downgraded.tsv、scripts/tables.py。

### S03　L36,87,118,150；图3B、S8 → L43,110,149；图S8

列明 10/12 和 10/15 两个交集比例的分母。图中十行加星，交集共享峰 6/10，全体 8/15。

依据见 supplement/revision/triad_crosswalk.tsv、scripts/tables.py、../review/scripts/recheck.py。

### S04　L40–42,93–106,142；表2、图4A → L47–53,116–129,175；表2、图S5

并列 394/380/336/288 与 125/117/112/56，19 个保留组，58 个高 dS 标记按 52/5/1 分解。逐组剔除范围独立于重采样区间。

依据见 supplement/revision/rates.tsv、supplement/revision/rate_flow.tsv、supplement/revision/edge_counts.tsv、scripts/tables.py、../review/scripts/recheck.py。

### S05　L48,116,150；图5、表S7 → L57,67,145–149,187

逐项列三例方向差、三例未定位命名差和译本证据。剔除后 117E 广度 2 变 3，穗峰 21/37 变 18/32。

依据见 supplement/revision/conflicts.tsv、supplement/revision/atlas_sensitivity.tsv、scripts/tables.py、../review/scripts/recheck.py。

### S06　L50,120,154；图S9、表S8 → L59,67,151,191；图S9

改为模型、链及位置命中。按座和两端去重，2 kb 为 8247/6044，1 kb 为 4489/3445。标明 1610 个分检验族。

依据见 supplement/revision/motifs.tsv、supplement/revision/intervals_2000.tsv、supplement/revision/intervals_1000.tsv、scripts/tables.py。

### S07　L54,124–126,154；图S10B、表S9 → L63,155–157,191；图S10

区分研究和背景有效集。117E 占 BP 39/39、MF 39/95、CC 0/21。按基因去重解释 IBA、IEA，另列 51 个通路座。

依据见 supplement/revision/Ta_GO.tsv、supplement/revision/GO_tails.tsv、supplement/revision/KEGG_tails.tsv、scripts/tables.py、../review/scripts/recheck.py。

### S08　L162–166；补充索引、layout/scripts/audit.py → L199–203；发布指纹、验证报告

标注三个提交层级与本地修订版。两份独立检出各验证 842 项，二进制 191 项按原字节。文本和 PDF 各两次改动均拒绝，恢复后通过。

依据见 scripts/release_test.py、qa/release_test.tsv、release_fingerprints.tsv。

### S09　L91,140；图3C → L104,173；图3C

114C 为 55/111 座，Tu 2、Sc 2R、Ta 2A 三簇占 15、10、10 边，共 35/79。

依据见 supplement/revision/edge_interpretation.tsv、supplement/S4/06_duplication_cluster_summary.tsv、scripts/tables.py。

### N01　L14–18,134,146；参考文献 → L13–19,67,169；文献22–25

补旧调查和 TaFAR1。对比 Ta 41 与 39/41、Aet 10 与 9/11。检索补充入口后以当前座为行，全部旧表字段保留未知，撤除任何新增成员推断。

依据见 supplement/revision/Ta117E.tsv、references/README.md、references/shi_access.tsv、references/search_log.json、scripts/search.py。

### N02　L16,110,146；图4和S6 → L17,137–139,179–183；图4D、S6D

标注 [6,29–32] 的历史先例。两锚相同，左锚起点差 90 bp。焦点距右锚 9880673 bp。按组装分开，讨论易位保留。

依据见 supplement/revision/published_interval.tsv、supplement/revision/Breakpoint_Evidence.tsv、references/added.tsv、scripts/tables.py。

### N03　L14,56,128,152；表S9、文献21 → L15,65,159–161,189；文献8、21、24–28

给三个版本化 ENA 链接。TaFAR4 唯一全同，TaFAR2/3 只有近似匹配。两个焦点均全覆盖匹配 TaFAR2，一致度 95.951% 与 95.344%。

依据见 supplement/revision/FAR_peptides.tsv、references/bibliography.md、scripts/tables.py、../review/scripts/far_check.py、../review/scripts/context_checks.py。

### W01　L7,18,110,146,158,257；PDF p15 图4 → L7,131–141,179–183,195,300；图4

重构为叶集、模型、材料和已发表坐标四面板。概括为与四倍体谱系共存相容，未画供体箭头。

依据见 figures/main/Figure_4.pdf、supplement/revision/leaf_key.tsv、supplement/revision/anchors.tsv、supplement/revision/published_interval.tsv、scripts/figures.py。

### W02　L1,7,18,62–128,158 → L1–19,69–195

重构问题、比较性结果标题和讨论。项目批次号集中于方法，表达缺口按实际可观察范围表述。

依据见 manuscript/manuscript_revised.md、qa/pages_overview.jpg、scripts/manuscript.py。

### W03　L54,124；图S10B–C → L155–157；图S10B–C及图注

说明先取显著项源序前三与关注集并集，按 q 排序取六。GO:0102965 按 q 第三但未入展示，另列完整显著项索引。

依据见 supplement/revision/GO_selection.tsv、figure_legends_final.md、scripts/tables.py。

### W04　图1–3、S2、S7 → 图1–3、S2B、S7；图4A

保留通栏和矢量大图。按原树核正 0 基次序到 1 基行号，着色标出 51–52、55–58，附逐叶表与灰度样张。

依据见 supplement/revision/leaf_key.tsv、qa/gray.jpg、qa/tree_detail.jpg、scripts/figures.py。

### W05　图5、S3、S4、S8、S9 → L304；图S2–S4、S7–S9图注

补 E/R/T、A1/A3/A4、Zadoks、SD、灰格及重叠提示。未改合格图形的数值编码。

依据见 figure_legends_final.md、supplement/README.md、scripts/manuscript.py。
