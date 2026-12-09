# Phase 03A 普通小麦 SDR 全蛋白组试运行

**PARTIAL · 试运行交付完成，分类和同源关系均为暂定。**

对象为普通小麦 Chinese Spring，IWGSC RefSeq v2.1（GCA_018294505.1），Ensembl Plants 63。同一批 Phase 01 验收数据用于 FASTA、GFF3 和 ID 映射。按 Phase 01 和 Phase 02C 清单重新核对 SHA-256，输入和参考的核对依据在 [输入审计](Ta_SDR_input_audit.tsv)。复用本地原始压缩文件。组装及发布记录见 [Ensembl Plants](https://jun2026-plants.ensembl.org/Triticum_aestivum_refseqv2/Info/Annotation)。

## 全蛋白组搜索与分类

搜索了 131,813 条官方蛋白异构体，四类检出路线共得到 1,796 条直接命中蛋白、1,406 个候选基因座。候选座上的全部 1,846 条蛋白异构体均保留在证据表。914 条异构体列入争议 FASTA，含已接纳基因座内仍有争议的异构体。

| 暂定身份 | 基因座 |
|---|---:|
| high_confidence | 460 |
| probable | 266 |
| ambiguous | 680 |
| rejected | 0 |

候选并集含 Pfam GA 及非竞争域的低分报告、扩库 BLASTP 报告、已有家族 HMM 报告以及 FAR 配对或单域线索。原 HMM 报告上界和 v0.3 阈值均保留。弱报告包括背景命中，用于保留远缘或不完整蛋白的复核机会。校准失败的模型只提供初筛线索。C/D 使用 Phase 02C 当期沿用的 Phase 02B 启用模型、正负同源、域相容和 FAR 配对判定。Phase 02 旧重建 HMM 搜索另作证据，Phase 02C 尚在比较的重建模型未启用于身份或家族判定。家族模型状态见 [模型规则](Ta_SDR_model_policy.tsv)。

Pfam GA 检出 797 座。按 v0.3 的双向覆盖和身份条件，扩库 BLASTP 检出 708 座。FAR 成对架构检出 40 座。可分别查看各方法的弱报告和严格命中数。[方法统计](Ta_SDR_search_method_summary.tsv)

复用 Phase 02B/02C 的树评估器，对 12 条具备比较锚点的蛋白构建局部树，6 条异构体获准由争议晋为 probable。树按已存规则限额运行，其他病例仍有待复核。争议表列出域坐标、BLASTP 最佳匹配、原流程负参考和另外的 19 条困难阴性结构或序列对照。补充阴性按同一身份、覆盖和分数差条件提示 32 个需复核基因座，其中 0 个位于暂定接纳名单。补充比较单列，v0.3 判定使用原开发对照。[异构体证据](Ta_SDR_member_evidence.tsv) · [争议蛋白](Ta_SDR_ambiguous_members.tsv) · [困难阴性比较](Ta_SDR_hard_negative_comparison.tsv) · [参考出处和已有结构](Ta_SDR_reference_comparisons.tsv) · [局部树](runs/Ta/local_trees/tree_assessments.tsv)

## 家族与催化证据

726 个暂定接纳基因座中有 36 个正式 SDR 编号家族和 6 个沿用参考基因标签的历史分组，14 座家族未定。家族最多的是 SDR108E 180、SDR110C 61、SDR12C 53、SDR65C 50、SDR114C 41、SDR117E 41、SDR460A 36、SDR7C 32。表中的身份分级、家族证据和基序观察分别记录，催化证据尚未达到本批小麦基因座的实验核验。

交叉证据最充分的家族及保守归类基因座数为 SDR114C 40、SDR117E 40、SDR460A 34、SDR119C 15、SDR368C 6。SDR117E 依据 FAR 配对架构，其余四个依据 Phase 02C 开发组可分离的 HMM 与相合的正同源家族。应优先复核 SDR108E、SDR110C、SDR12C、SDR65C、SDR7C、SDR1E、SDR50E、SDR93E、未命名历史分组及归属不一致的已接纳异构体。完整范围见各家族的 provisional、unassigned 和复核队列。[家族表](Ta_SDR_family_summary.tsv) · [人工复核队列](Ta_SDR_review_queue.tsv)

## A/B/D 分布和共线性

| 亚基因组 | 候选 | high_confidence | probable | ambiguous | rejected |
|---|---:|---:|---:|---:|---:|
| A | 465 | 145 | 92 | 228 | 0 |
| B | 469 | 149 | 90 | 230 | 0 |
| D | 459 | 157 | 83 | 219 | 0 |
| unplaced | 13 | 9 | 1 | 3 | 0 |

| 暂定关系 | 组数 |
|---|---:|
| complex_multicopy | 32 |
| incomplete_triad_evidence | 9 |
| syntenic_dyad | 35 |
| syntenic_triad | 84 |
| unlinked_singleton | 102 |
| unplaced | 10 |

从 GFF3 坐标生成蛋白编码基因顺序。DIAMOND 对每座最长官方异构体进行全基因座蛋白比较，候选蛋白对要求 ≥50% 身份和 ≥60% 双向覆盖。跨亚基因组锚点要求 ≥65% 身份、≥70% 双向覆盖和唯一双向最佳匹配。候选对两侧各需至少两个顺序一致的互为最佳邻基因，在候选基因座 ±12 个编码基因范围内比较。保留正向和倒位链，允许不同染色体编号的候选。候选对用 v0.3 代表转录本做 CDS 全局对齐，要求 CDS 长度比 ≥0.60、全局身份 ≥0.65，并核对已接纳家族是否相容。三联体需三个基因座间的三条边全部通过。组内多拷贝和边不完整的关系保留。上述参数仅用于本轮共线性筛查。基因顺序锚点方法参照 [MCScanX 原始论文](https://doi.org/10.1093/nar/gkr1293)。

当前有 84 个共线三联体、35 个二联体和 102 个定位到染色体的未连单座。共检测到 135 对相邻复制候选和 376 对近邻复制候选。0 个并集外已注释基因座与 SDR 候选有双侧共线性和蛋白相似线索，其中部分仍需核对 CDS 与身份。这些结果可用于排查遗漏和模型问题。重排、很短的 CDS、多拷贝家族、未定位支架和相似命中数量限制可能使关联漏报。[亚基因组分布](Ta_SDR_subgenome_distribution.tsv) · [同源组](Ta_SDR_homeolog_groups.tsv) · [候选配对与邻基因](Ta_SDR_homeolog_pair_evidence.tsv) · [复制线索](Ta_SDR_duplicate_candidates.tsv)

## 拷贝缺失线索和模型 QC

二联体和已定位单座共生成 239 个待查亚基因组槽位。对全部 151 个有明确双侧区间的槽位，以其已接纳同源的蛋白进行 TBLASTN。按同查询、同链、方向一致的近邻 HSP 去重覆盖记录线索。弱命中、区间歧义及组装缺口保留复核。宽窗口可包含其他同源座，相互重叠的窗口也可能指向同一物理位点，因此槽位数不能作为独立缺失基因数。

| 拷贝复核状态 | 槽位 |
|---|---:|
| annotated_homolog_review | 40 |
| assembly_gap_review | 9 |
| discordant_source_intervals | 4 |
| no_qualifying_genomic_hit | 86 |
| no_unique_bilateral_interval | 84 |
| partial_genomic_homology_review | 5 |
| possible_missing_annotation | 11 |

基因丢失仍待独立证据。无合格命中可作为删除或高发散线索。有明显基因组命中且与现有基因注释重叠的窗口需要检查基因模型、旁系拷贝和 SDR 证据。无重叠的强命中列为疑似注释缺失。[槽位复核](Ta_SDR_homeolog_copy_review.tsv) · [基因组 HSP](Ta_SDR_homeolog_genomic_hsps.tsv)

111 个候选基因座的至少一条异构体被标记为疑似模型异常或局部域不完整。下表按异构体计数，指标可重叠。蛋白和 CDS ID 检查均无重复，候选 CDS 均重复验证翻译，并从 GFF3 区间和基因组重建 CDS。原始阶段容许的非 AUG 起始和末尾不完整密码子按原术语单列。CDS 翻译一致只说明当前注释内部相容。蛋白与同一参考的多座命中在 QC 和证据表中计数。当前域集只覆盖已有规则和指定竞争酶家族，异常融合观察限于相关域和同源覆盖。

| QC 信号 | 异构体 |
|---|---:|
| ambiguous_residues | 3 |
| extra_region | 1 |
| partial_domain | 120 |
| possible_fusion | 9 |
| reference_truncation | 10 |
| terminal_incomplete_codon | 1 |

CDS 翻译重算共 1846 条，内部终止出现在 0 条。基因组重建与 CDS 完全一致 1846 条，仅缺终止密码子 0 条，其他差异 0 条。候选座中 302 座有多个官方蛋白异构体。[质量控制](Ta_SDR_quality_control.tsv) · [异构体归并](Ta_SDR_isoform_summary.tsv)

## 规程适用性

v0.3 可作为后续麦族多物种分析的统一初筛与证据组织流程。宽域报告量、主要家族的标签冲突、有限的近邻阴性和物种独立对照仍限制正式定案。缺失与复制需要同组装的独立共线或转录支持。建议后续阶段优先人工复核现有队列，保留阈值和校准状态并增加独立验证。
