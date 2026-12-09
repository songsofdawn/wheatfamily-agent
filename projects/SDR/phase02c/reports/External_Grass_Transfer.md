# 大麦小规模迁移测试

在 Phase 01 已验收的 Morex V3、Release 63 上试跑。依据为二倍体参考和可追溯的 Ant18、HvUXS1、HvUXE 和 ADH1 实验序列。Phase 02/02B 正式开发物种是 At/Os，模型参考元数据及来源配置的物种检索记录在候选表。未声明能完全排除 Pfam 的大麦参考或历史间接使用。

Phase 02B 大麦训练或校准分区记录为 Q42850，其中实际家族 HMM 种子为 无。Ant18 序列 P51106 已收录，接近的对照仅用于迁移核对。

候选每个训练家族最多三个序列簇代表，以 BLASTP 各自最佳合格记录提名位点，随后加入预按基因 ID 的固定哈希抽取的 48 个背景座及实验对照的映射座。可靠对照需要 ≥95% 一致性、双向 ≥90% 覆盖且唯一基因座。109 个测试座的 121 条蛋白参加相同证据筛选，D 接纳 60 座。其中 59 座与旧参考达到同源隔离条件。测试属于外部迁移，候选富集和序列近邻限制了对完整蛋白组表现的推断。

实验锚点逐座结果

- HORVU.MOREX.r3.3HG0274160 · 对照 P51106 · 历史家族 SDR108E · 判为 SDR108E · SDR_domain_or_homology_corroboration
- HORVU.MOREX.r3.3HG0274170 · 对照 P51106 · 历史家族 SDR108E · 判为 SDR108E · SDR_domain_or_homology_corroboration
- HORVU.MOREX.r3.4HG0345760 · 对照 P05336 · 历史家族 NA · 判为 NA · weak_reported_evidence
- HORVU.MOREX.r3.4HG0387520 · 对照 AAT80326.1 · 历史家族 SDR6E · 判为 SDR6E · SDR_domain_or_homology_corroboration
- HORVU.MOREX.r3.5HG0494810 · 对照 ABC67797.1 · 历史家族 NA · 判为 SDR1E · SDR_domain_or_homology_corroboration
- HORVU.MOREX.r3.7HG0703000 · 对照 ABC67799.1 · 历史家族 NA · 判为 SDR1E · SDR_domain_or_homology_corroboration

未达到序列门槛的锚点为 无。多座映射依据逐条 HSP 保留，候选中的相关蛋白不能代替唯一位点对照。差异分布为 {'multiple_locus_mapping': 2}。背景座没有人为赋予阴性标签。

[候选物种](../benchmark/external_grass_species.tsv) · [基因座结果](../benchmark/external_grass_validation.tsv) · [异构体](../benchmark/external_grass_isoforms.tsv) · [锚点与下载](../benchmark/external_grass_anchors.tsv)
