# Phase 06E｜科研整合与论文重构决策

2026-12-13 · WheatFamily-Agent · 证据版本 f7bc0166a4b5d030da305a7da8cd23cca063c8f3

**整合交付 COMPLETE。建议结束本轮新增分析，待负责人审查后进入 06F。** 现有材料足以支持有明确范围的原创比较基因组学与分子演化论文。科学机制仍为 PARTIAL。此次没有生成投稿全文，也未启动 06B、06F 或修改既往成果。

## 建议论文主线

**小麦族 SDR 家族的哪些基因组组织特征具有稳健证据，基因模型不确定性与共享祖源又如何影响这些特征的演化解释？**

这条主线成立。观察到大量邻近拷贝时，需要检验编码机会、局部结构及材料之间的相关性。观察到零个严格成员时，需要分别检验物理编码区、候选模型与转录证据。两项贡献由同一套比较材料连接，各自有可量化的推断边界。

1. **SDR114C 的非随机空间组织及邻近拷贝保留证据。** 111 个严格座中 110 个可定位。第 2 群 78/110，观察 70.91% 对期望 18.08%，3.92 倍。有局部伙伴 55/110，50.00% 对 9.73%，5.14 倍。两项 Holm 校正 P 均为 0.00032。去前三簇仍为 62/94 和 39/94。八个双组区段均有一致的方向校正顺序，支持局部祖先邻近拷贝保留解释。06A 与 06D 共用七参考。最宽 14 块下 A 为 17.81 [−3.46, 44.59]、B 为 10.76 [−0.96, 25.66] 个百分点，均跨零。不能解释为独立反复演化。三种块情景、原始 ID、实际树叶、接头及两个局部外验见[最终科研状态](Final_Project_State.md)。
2. **SDR368C 的严格零值对模型完整性敏感。** 六个原暂定座有两算法一致的候选 ORF，仅 AL8/78 两座有同材料独立组装支持。分别从严格 18 座、四族 316 座出发，组装支持情景为 20 和 318，六座全成立的上界为 24 和 322。暂定 26 和 393 均不变。2B 第一连接有支持，第二连接受 2A 竞争。六座均未确证全长转录结构及具体蛋白功能。单凭严格零值不能判定丢失。

辅助保留四族条件组成和结构、117E 现生 4A/7A 共存及有限的序列对应。速率、表达、启动子、GO、KEGG 放补充。Dvorak 已列出 block 7，旧稿 L181 的重叠说法删除。460A 校准、旧 FAR 逐基因对应及外部全群复现仍阻塞，Zavitan 偏移原因仍未解析。

## 论文设计

推荐 **SDR114C clustering and model-dependent SDR368C absences across seven Triticeae reference genomes**。依次呈现四族范围、空间集中、祖源与保留、表观缺失、染色体历史。六幅主图和十组补件。主图各回答一个具体问题，旧图 4 与 06C 图 2 均需改写。选题及文献增量不依赖绝对首报。

## 审查入口

|任务|交付|
|---|---|
|E1–E6 全项目裁定及两条证据链|[综合判断](Final_Project_State.md) · [39 条状态](Final_Scientific_State.tsv) · [四树实际叶集合](logs/splits.tsv)|
|E7 追溯和冲突|[32 条主张](Final_Claim_Traceability.tsv) · [旧稿逐项处理](Historical_Claim_Reconciliation.tsv) · [25+14 条意见](Review_Crosswalk.tsv)|
|E8 原创性|[五项比较与文献](Final_Novelty_and_Contribution_Assessment.md) · [定向查询](logs/search.tsv)|
|E9 英文论文结构|[提纲](Manuscript_Outline.md) · [章节及证据](Section_Evidence_Map.tsv) · [叙事取舍](Narrative_Architecture.md)|
|E10 图与补件|[六幅主图](Final_Figure_Plan.tsv) · [十组补件](Supplementary_Material_Plan.tsv) · [图源和处置](Figure_Source_Mapping.tsv)|
|E11 标题与摘要|[三方案及英文框架](Title_and_Abstract_Proposal.md)|
|E12 科研关闭|[剩余问题](Remaining_Issue_Register.tsv) · [关闭判断](Research_Closure_Decision.md)|
|E13 下一轮|[执行计划](Phase06F_Execution_Plan.md) · [交接](Phase06E_Handoff.md)|
|复核|[验收](Validation_Report.md) · [输入](input_manifest.tsv) · [运行](run_manifest.json) · [输出校验](sha256_manifest.tsv) · [脚本](scripts/) · [日志](logs/)|
