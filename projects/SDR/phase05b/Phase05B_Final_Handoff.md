# Phase 05B 最终交接

05B-1 建立四个 SDR117E 焦点座的结构及建树蛋白对账。05B-2 完成 316 个严格座的 784 条官方模型、七种官方分母和严格 MSA 的结构基线。05B-3 扩展至 393 个核心暂定座，评估结构、队列及同源组的敏感性。05B-4 完成 Td 7A 单替换及三家族整组替换。总体科研状态为 PARTIAL。

## Phase 05C 输入

- [393 座原始证据模型 ID](sensitivity/locus_features.tsv)、[逐座资格](sensitivity/analysis_eligibility.tsv)和[逐模型 CDS/蛋白指纹](sensitivity/isoform_features.tsv)。316 条严格模型和 30 条 P-only 模型通过模型级密码子输入 QC，P 合计 346/393。剩余模型的质量和资格保留至官方坐标。
- [候选配对入口](sensitivity/phase05c_candidate_pair_evidence.tsv)保留 04D 主配对、04A 敏感性版本、复制与 A/B/D 候选。用同一冻结队列、组装和 E 模型的端点核对两版。按规范化座对归并来自多个表的重复证据。[同源组成员集合](sensitivity/orthology_group_reconciliation.tsv) · [组结构](sensitivity/orthogroup_structure_comparison.tsv) · [候选关系](sensitivity/orthogroup_relationship_evidence.tsv)
- [E/R/T 敏感座](sensitivity/isoform_pair_sensitivity.tsv)、[极端模型](sensitivity/extreme_isoform_audit.tsv)和[树依赖配对变化](tree_sensitivity/candidate_pair_tree_changes.tsv)用于标记先导对的异构体风险。E 的 CDS 要与上表的蛋白及哈希对应。04D 树侧历史证据继续保留原异构体与证据等级。

## 结构与演化陈述

- SDR117E 的蛋白和 CDS 中位数在 S/P 皆最高。外显子数仍最高，差距对队列敏感。SDR368C 两队列外显子中位数均为 1。SDR117E 全员通过 FAR 双域的陈述适用于冻结严格集。[稳健性证据](sensitivity/claim_robustness.tsv)
- Td 7A 单替换保持 4A、7A 历史分割。三个受影响家族之中 SDR119C 显示最大的归一化 RF。保留 04E 支持 AABB 共存的计算解释，高支持分割按实际输入与场景表述。断点、供体、方向和复制机制仍待判定。[具体论文陈述](tree_sensitivity/phylogenetic_claim_sensitivity.tsv)

## 先导序列对与验收

先导可覆盖同号双侧共线且两端 E 合格的对应座、Ta A/B/D 候选、四家族的串联或近端候选、SDR117E 片段和 4A/7A 案例，另用 04A/04D 分类改变的多拷贝竞争边作对照。正式开展前确定组级抽样及配对去重，验证蛋白比对的可回译性、双向覆盖、有效密码子、移码与歧义。后续进化率解释需明确低 dS、饱和及估算收敛的排除标准。单参考材料和组内依赖保留在统计口径中。本轮交接模型和配对，未执行正式 Ka/Ks 估算。

[05B-1](Phase05B_Pilot_Report.md) · [05B-2](expansion/Phase05B_Expansion_Report.md) · [05B-3](sensitivity/Phase05B_3_Report.md) · [05B-4](tree_sensitivity/Phase05B_4_Report.md)
