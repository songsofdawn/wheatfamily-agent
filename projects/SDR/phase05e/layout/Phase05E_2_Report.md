# Phase 05E-2 正式图件、补充材料与组版报告

**COMPLETE · 2026-12-12**

五张正文图、十张补图、九组正式补表和英文图文审阅稿均已完成。审阅稿保留 05E-1 的研究结论和 21 条文献。全文为 16 页，含两张可编辑表格、五张嵌入式主图及逐图英文图注。

## 审阅入口

- [英文 PDF](manuscript/manuscript_review.pdf) · [Word](manuscript/manuscript_review.docx) · [Markdown](manuscript/manuscript_review.md)
- [正文图总览](qa/main_overview.jpg) · [补图总览](qa/supplementary_overview.jpg) · [补图合订本](supplement/Figures_S1-S10.pdf) · [论文逐页预览](qa/pages_overview.jpg)
- [补充材料入口](supplement/README.md) · [九表工作簿](supplement/Tables_S1-S9.xlsx) · [完整数据索引](supplement/index.tsv) · [字段字典](supplement/fields.tsv)
- [分面映射](figure_index_final.tsv) · [英文图注](figure_legends_final.md) · [设计规范](Figure_Style_Guide.md) · [逐图验收记录](Validation_Report.md)

## 研究口径与交付

|图号|成图与主要证据|
|---|---|
|[1](figures/main/Figure_1.pdf)|七个参考材料的四家族计数和每千个同版编码座丰度，合计 316 座。|
|[2](figures/main/Figure_2.pdf)|E 模型的外显子、内含子、CDS 和蛋白分布，代表性 Pfam 域和序列基序。|
|[3](figures/main/Figure_3.pdf)|306 个染色体定位座、10 个未定位座、同源组、179 个互惠验证拷贝及 125 条候选边。|
|[4](figures/main/Figure_4.pdf)|优先对和组级速率、复制候选和簇级速率、Ta 与 Td 的 4A/7A 外显子、分支支持率和局部共线性。证据支持两构型在 AABB 阶段已共存，首次形成机制未决。|
|[5](figures/main/Figure_5.pdf)|95 座、15 条件及三个焦点座的表达，85 座达到 1 TPM。提供方 SD 不用于推断显著性。|
|S1–S4|316/393 队列敏感性、四棵完整树与真实 T 模型结构、异构体和树拓扑敏感性。|
|S5–S6|速率筛选阈值、染色体密度、04A 封顶版本与 04D 主版本、局部锚点及候选区间。|
|S7–S10|双表达热图、15 个严格三边表达三元组、候选上游基序、GO 与 KEGG 有效背景及校正结果。|

共 18 组原尺寸 PDF、SVG 与 PNG，S2 以四个树页保存并另附合订 PDF。全部由冻结数据和脚本重绘。旧索引中两行 S9、S10 数据对调，仅在新映射中按数据内容纠正。未重跑序列检索、建树、速率拟合、表达量化或注释扫描。

S1–S9 沿用上一阶段九组来源，并补入序列、Newick、比对、分支支持表和未按 q 筛除的位点。共 131 个正式归档文件，另有工作簿精选字段和 2,350 个逐表字段记录。完整 TSV 或 TSV.GZ 保留所有正式检验、未通过项、原始 p、校正值和分母。受保护官方输入不随补表复制。历史图仅保留来源路径。

## 验收和边界

原稿、原数据和 v0.3 冻结规则未改。实际修复染色体顶端截断、轴标密度、补图标题重叠、色标位图化和补充目录过疏。图件、逐页渲染、补表和复现检查均通过，详见验收记录。

本次按通用生命科学期刊双栏通宽设计。尚无目标期刊，版幅、参考文献体例及投稿附件规格待定。作者、机构、通讯作者、贡献、资助和利益冲突均待确认。PRJNA780107 独立复核和原生 Svevo 表达等既有 BLOCKED 分支维持原状。局部配对不指向确定的转移方向、供体或精确断点。预测基序和数据库富集不构成调控或酶功能实证。

## Git 与复现

启动和收尾核对的本地 HEAD 及远端 main 均为第 24 次提交 80784d5cc4ca25e281c256ac113a54a8bb7bb1f4。启动工作区干净，无已有未跟踪文件。收尾仅新增 projects/SDR/phase05e/layout/，无已跟踪差异或暂存内容。未提交、未推送。

[输入指纹](input_manifest.tsv) · [运行信息](run_manifest.json) · [输出指纹](sha256_manifest.tsv) · [下一阶段交接及命令](Phase05E_2_Handoff.md)
