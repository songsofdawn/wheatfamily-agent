# Phase 05C-1A 配对证据整合

**COMPLETE。** 第 20 次提交 841b60782436e04251279076e69dc25051db9d4f。从 04A/04D 的配对、复制、A/B/D 配对表重建 9720 条证据记录，与 05B 交接表逐端点及分类一致。无方向 stable_locus_key 去重得到 2690 个唯一生物学候选座对，其中 2053 对两端模型 QC 通过。原始行号、方向、队列、组装和历史分类在[证据表](pair_source_evidence.tsv)，按座对连接至[登记表](normalized_pair_registry.tsv)。

| 核心暂定主表 | 座对 | 两端模型通过 |
| --- | ---: | ---: |
| 04D | 2690 | 2053 |
| 04A | 2658 | 2025 |

04D 严格主表有 1568 对且两端模型 QC 全部通过。04A 严格主表 1545 对均存在于 04D。04D 独有 23 对，3 个共有座对分类变化。

| 座对 | 原始座 ID | 04A | 04D |
| --- | --- | --- | --- |
| P1985 | TraesCS4A03G0764700 × TRITD4Bv1G002020 | collinear_orthology_candidate | collinear_multicopy_review |
| P2003 | TraesCS4B03G0019500 × TRITD4Bv1G002020 | collinear_orthology_candidate | collinear_multicopy_review |
| P2030 | TraesCS4D03G0014500 × TRITD4Bv1G002020 | collinear_orthology_candidate | collinear_multicopy_review |

## 04D 严格三层

| 原关系 | 唯一座对 |
| --- | ---: |
| collinear_orthology_candidate | 350 |
| collinear_multicopy_review | 286 |
| collinear_tree_discordance_review | 636 |
| proximal_paralog_candidate | 83 |
| tandem_paralog_candidate | 40 |
| homeolog_phase03a_supported | 82 |
| homeolog_collinear_candidate | 89 |
| segmental_paralog_candidate | 2 |

A 层四家族双侧候选按 SDR114C、SDR117E、SDR119C、SDR368C 分别有 202, 189, 103, 27 对。根据同谱系更近拷贝与 80/95 双高支持分割复算，有 93 对需 E 树竞争复核；34 对需组或双侧证据复核；394 对进入配对级 QC 候选。E 树关系复核单列，保留历史分类。

27 个树敏感座对包括多拷贝复核 13、树不一致 4、共线正交候选 8、亚基因组同源候选 1、近端候选 1。历史 T 与 E、直接双叶状态、支持度、距离、竞争成员和锚点均已连接。9 个 A 层保持候选，1 个 B 层保留为复制候选，17 个 C 层保留复核。已对全部 1,568 对复算 E 树竞争状态，SDR368C 使用 E/T 序列一致的归档树。[27 对证据](tree_sensitive_pair_audit.tsv) · [审计状态](pair_eligibility.tsv)

## 复制与拷贝保留入口

04D 严格的 40 条串联和 83 条近端候选形成 44 个同染色体连接簇。2 条 SDR117E 片段候选保留成对证据。串联要求同谱系基因顺序距离为 1，近端为 2–10；超出局部规则且有双侧锚点的同谱系记录可进入片段候选。各边保留碱基距离、锚点、染色体和组装。连接簇及边数用于证据登记，事件次数仍未判定。[复制登记](duplication_candidate_registry.tsv) · [连接簇](duplication_cluster_evidence.tsv)

04A 槽位保留检出或暂定检出、窗口未检出、缺注释候选、多拷贝、不可判定和不适用。04D 区域复核与 04E 独立坐标和侧翼锚点作叠加层。当前为投影来源记录，正式分母要按可交叉核验的候选组及目标谱系窗口去重，并核查检测充分性。[槽位证据](copy_slot_evidence.tsv) · [槽位描述计数](copy_slot_state_summary.tsv)
