# Phase 03B-1 代表物种选择

逐物种核对 Phase 01 目录、配置、官方下载清单及跨文件验收状态，并对九个物种的五类核心压缩文件和 ID 映射生成 SHA-256 条目。Phase 01 目录给出学名和组装，麦族范围依据分类资料核对。普通小麦为历史内参考，拟南芥和水稻为潜在外群。[麦族物种资源](https://pmc.ncbi.nlm.nih.gov/articles/PMC4301745/) · [麦族七个物种的参考资源](https://pmc.ncbi.nlm.nih.gov/articles/PMC12983667/) · [普通小麦基因组背景](https://jun2026-plants.ensembl.org/Triticum_aestivum/Info/Index)

本轮入选 **Aet、Tdic、Hv**。先按已验收的 D 近缘二倍体、AABB 四倍体和远缘二倍体填补三类代表。AABB 的两个候选优先选野生祖先背景，远缘候选以同版组装 N 比例比较数据完整性。Aet 的 AL8/78 是 D 系近缘代表。Tdic 与其提供近缘但不同的组成，Hv 用于测试较远的麦族背景。物种学名、参考材料、数据选择状态见下表和[选择记录](selected_species_rationale.tsv)。[D 基因组祖先研究](https://www.nature.com/articles/nature24486) · [Zavitan 参考组装](https://jun2026-plants.ensembl.org/Triticum_dicoccoides/Info/Annotation/)

| 代码 | 学名 | 倍性 | 基因组组成 | 组装号 | 本轮理由 |
|---|---|---|---|---|---|
| At | Arabidopsis thaliana | 2x | NA | GCA_000001735.1 | 十字花科，保留为潜在外群 |
| Ta | Triticum aestivum | 6x | AABBDD | GCA_018294505.1 | 普通小麦六倍体审计基线，复用 Phase 03A.1 |
| Td | Triticum turgidum subsp. durum | 4x | AABB | GCA_900231445.1 | 同为 AABB，栽培材料作为第二轮对照。本轮优先野生祖先背景 |
| Tdic | Triticum dicoccoides | 4x | AABB | GCA_002162155.1 | 野生二粒小麦的 AABB 四倍体代表，保留与普通小麦祖先近缘的两个亚基因组 |
| Tu | Triticum urartu | 2x | AA | GCA_003073215.1 | AA 二倍体有代表性，本轮用四倍体覆盖 A/B 背景，优先补齐独立的 D 背景 |
| Aet | Aegilops tauschii | 2x | DD | GCA_002575655.1 | 选作 DD 二倍体，代表普通小麦 D 亚基因组近缘来源 |
| Hv | Hordeum vulgare | 2x | HH | GCA_904849725.1 | HH 二倍体远缘麦族代表，主染色体验收通过，基因组 N 比例在远缘候选中较低 |
| Sc | Secale cereale | 2x | RR | GCA_902687465.1 | RR 二倍体可用于扩展迁移检验，本轮远缘席位优先主染色体质量及既有大麦病例可追溯性 |
| Os | Oryza sativa Japonica Group | 2x | AA | GCA_001433935.1 | 禾本科稻族，保留为潜在外群 |

保留 Phase 01 锁定版本及所有官方蛋白异构体。该组材料覆盖不同背景，倍性和谱系在本设计中仍互相关联。
